"""Run the planar/curved controls or the central-meridian patch of a frozen carrier."""
import argparse
from datetime import datetime, timezone
from math import pi, sqrt
from pathlib import Path
import tomllib
from uuid import uuid4

import numpy as np

from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT
from ..film_reference import mean_flux
from .transport import Grid, normal_edges, solve

HERE = Path(__file__).resolve().parent
CARRIERS = HERE.parent / "carrier_audit" / "reference"
RESULTS = ROOT / "results/mass_transfer/taylor_oxygen/bubble_patches/runs"
P = tomllib.loads((HERE / "protocol.toml").read_text())
D = P["oxygen_diffusivity_m2_s"]
H = P["width_m"]
U0 = P["reference_speed_m_s"]
UM = 1e-6


def linear_edges(length, desired_spacing):
    return np.linspace(0, length, max(1, round(length/desired_spacing))+1)


def radial_grid(dn_um, join_um, depth_m, outer_um):
    return normal_edges(dn_um*UM, join_um*UM, depth_m, outer_um*UM)


def profile(s, n, field, s_target, n_target):
    """Interpolate only within the supplied meridian and within the liquid."""
    if min(s_target)<s[0]-1e-13 or max(s_target)>s[-1]+1e-13:
        raise ValueError("Arclength outside carrier data")
    if min(n_target)<n[0]-1e-13 or max(n_target)>n[-1]+1e-13:
        raise ValueError("Normal distance outside carrier data")
    radial = np.array([np.interp(n_target, n, row) for row in field])
    values = np.stack([np.interp(s_target, s, col) for col in radial.T], axis=1)
    if not np.isfinite(values).all():
        raise ValueError("A normal sample lies outside the liquid")
    return values


def overlap(s, start, stop):
    return np.maximum(0, np.minimum(s[1:], stop)-np.maximum(s[:-1], start))


def weighted_mean(values, weights):
    if weights.sum() <= 0:
        raise ValueError("No cells in the requested surface region")
    return float(values @ weights/weights.sum())


def simulate(grid, dx_um, begin, end, regions, tag, output, step_factor, initial=0.):
    result = solve(grid, end, begin, step_factor*(dx_um*UM)**2/D, initial)
    c = result.pop("final")
    faces = result.pop("section_flux")
    np.savez_compressed(output / (tag+".npz"), s_m=grid.s, n_m=grid.n,
                        c=c, interval_surface_flux_m_s=faces)
    if "nose" in regions:
        np.savetxt(output/(tag+"_surface.csv"),
                   np.column_stack((.5*(grid.s[1:]+grid.s[:-1])/H, faces)), delimiter=",",
                   header="s_over_H,mean_flux_m_s", comments="")
        columns = [grid.nc/UM, *(regions[name]@c/regions[name].sum() for name in ("nose","wall_film"))]
        np.savetxt(output/(tag+"_profiles.csv"),np.column_stack(columns),delimiter=",",
                   header="normal_um,nose_mean_c,wall_film_mean_c",comments="")
    result["dx_normal_um"] = dx_um
    result["mean_ds_um"] = float(grid.ds.mean()/UM)
    result["fine_bulk_join_um"] = float(grid.n[grid.join_index]/UM)
    result["outer_depth_um"] = float(grid.n[-1]/UM)
    result["interval_s"] = [begin, end]
    result["concentration_scale"] = "Interfacial saturation minus the initially stripped liquid concentration"
    result["regions"] = {}
    for name, weights in regions.items():
        js = weighted_mean(faces, weights)
        result["regions"][name] = dict(area_m2_for_nominal_ribbon=float(
            weights.sum()*P["nominal_ribbon_width_m"]), mean_flux_m_s=js,
            supplied_m3_for_nominal_ribbon=float(js*weights.sum()*P["nominal_ribbon_width_m"]*(end-begin)))
    return result


def plug_control(dx_um, ds_um, output, tag):
    p = P["plug"]
    s = linear_edges(p["length_m"], ds_um*UM)
    n, join = radial_grid(dx_um, P["fine_bulk_join_um"], p["depth_m"], P["outer_spacing_um"])
    speed = np.full((len(s), len(n)-1), p["velocity_m_s"])
    grid = Grid(s,n,join,D,np.zeros(len(s)),np.zeros(len(s)-1),speed,np.zeros_like(speed[:-1]))
    weights = overlap(s, p["sample_start_m"], p["sample_end_m"])
    result = simulate(grid, dx_um, p["steady_sample_start_s"], p["steady_sample_end_s"],
                      {"downstream":weights}, tag, output, P["diffusive_step_factor"])
    exact = mean_flux(D, p["velocity_m_s"], p["depth_m"], p["length_m"],
                      p["sample_start_m"], p["sample_end_m"])
    flux = result["regions"]["downstream"]["mean_flux_m_s"]
    result.update(reference=exact, relative_flux_error=flux/exact["full_advection_diffusion_m_s"]-1)
    return result


def sphere_control(dx_um, output, tag):
    # For a uniform profile on a sphere, the out-of-plane diffusion term
    # supplies the second principal curvature in the radial diffusion equation.
    radius = P["sphere"]["radius_m"]
    s = np.array([0, 2*UM])
    n, join = radial_grid(dx_um,P["fine_bulk_join_um"],P["outer_depth_um"]*UM,P["outer_spacing_um"])
    grid = Grid(s,n,join,D,np.full(2,1/radius),np.full(1,1/radius),
                np.zeros((2,len(n)-1)), np.zeros((1,len(n)-1)))
    t1,t2 = P["flux_interval_s"]
    result = simulate(grid,dx_um,t1,t2,{"surface":np.diff(s)},tag,output,P["diffusive_step_factor"])
    exact = D/radius + 2*sqrt(D/pi)/(sqrt(t2)+sqrt(t1))
    flux = result["regions"]["surface"]["mean_flux_m_s"]
    result.update(exact_m_s=exact,relative_flux_error=flux/exact-1)
    return result


def bubble_grid(file, dx_um, ds_um, join_um, depth_um, outer_um, moving, use_normal_increment):
    with np.load(file) as carrier:
        s_data = carrier["s_H"]*H
        n_data = carrier["eta_H"]*H
        if np.nanmin(carrier["wall_distance_H"])*H < depth_um*UM:
            raise ValueError("Outer edge of the ribbon crosses the solid wall")
        s = linear_edges(s_data[-1], ds_um*UM)
        n, join = radial_grid(dx_um, join_um, depth_um*UM, outer_um)
        sc, nc = .5*(s[1:]+s[:-1]), .5*(n[1:]+n[:-1])
        ks = np.interp(s, s_data, carrier["curvature_s_H"])/H
        kz = np.interp(sc, s_data, carrier["curvature_z_H"])/H
        velocity = U0*profile(s_data,n_data,carrier["ut_U0"],s,nc)
        zdiv = U0/H*profile(s_data,n_data,carrier["duz_dz_H_U0"],sc,nc)
        raw_normal = U0*profile(s_data,n_data,carrier["un_U0"],sc,n)
        # At the strict forward tip, mirror symmetry leaves no meridional flux.
        velocity[0] = 0.
        if not moving:
            velocity.fill(0.)
            zdiv.fill(0.)
            raw_normal.fill(0.)
        lifted_raw = raw_normal-raw_normal[:, :1]
        grid = Grid(s,n,join,D,ks,kz,velocity,zdiv,lifted_raw if use_normal_increment else None)
        a,b = H*np.array(P["nose_arclength_over_H"])
        nose = overlap(s,a,b)
        x0,x1 = P["wall_film_axial_position_over_H"]
        film_limits = np.interp([x1,x0], carrier["x_H"][::-1], s_data[::-1])
        film = overlap(s,*film_limits)
    # The projection is anchored to exactly zero interfacial penetration.
    # Compare the resulting normal motion with the raw velocity increment
    # away from the reconstructed surface. Absolute surface leakage is separate.
    inner = n <= join_um*UM
    difference = grid.normal_velocity - lifted_raw
    normal_centre_speed = .5*(grid.normal_velocity[:,1:]+grid.normal_velocity[:,:-1])
    inner_cell_pe = np.abs(normal_centre_speed[:,:join])*grid.dn[:join]/D
    return grid, {"nose":nose, "wall_film":film, "whole_strip":np.diff(s)}, dict(
        raw_max_normal_speed_at_gas_m_s=float(np.abs(raw_normal[:, 0]).max()),
        reconstructed_vs_raw_increment_rms_m_s=float(np.sqrt(np.mean(difference**2))),
        fine_reconstructed_vs_raw_increment_rms_m_s=float(np.sqrt(np.mean(difference[:,inner]**2))),
        max_fine_cell_normal_peclet=float(inner_cell_pe.max()),
        lateral_divergence_adjustment_rms_s_inverse=float(np.sqrt(np.mean((grid.qz/grid.volume-zdiv)**2))),
        max_reconstructed_normal_speed_m_s=float(np.abs(grid.normal_velocity).max()),
        tangent_velocity_range_m_s=[float(velocity.min()),float(velocity.max())],
        nose_tangent_range_m_s=[float(velocity[:-1,0][nose>0].min()),float(velocity[:-1,0][nose>0].max())],
        film_tangent_range_m_s=[float(velocity[:-1,0][film>0].min()),float(velocity[:-1,0][film>0].max())])


def bubble_case(cells, dx_um, output, tag, *, ds_um=None, join_um=None,
                outer_um=None, depth_um=None, moving=True, uniform=False, step_factor=None,
                use_normal_increment=False, interface_width=4):
    suffix = "" if interface_width == 4 else f"_w{interface_width}"
    file = CARRIERS/f"meridian_n{cells}{suffix}.npz"
    grid, regions, velocity = bubble_grid(file,dx_um,ds_um or P["streamwise_spacing_um"],
            join_um or P["fine_bulk_join_um"],depth_um or P["outer_depth_um"],
            outer_um or P["outer_spacing_um"],moving,use_normal_increment)
    result = simulate(grid,dx_um,*P["flux_interval_s"],regions,tag,output,
                      step_factor or P["diffusive_step_factor"],initial=float(uniform))
    return {**result,"carrier_n":cells,"carrier_file":file.name,"carrier_width_cells":interface_width,
            "carrier_slice_sha256":sha(file),"flow":velocity,
            "moving":moving,"uses_supplied_normal_increment":use_normal_increment,
            "initial_uniform_saturation":uniform}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("controls","bubble"))
    parser.add_argument("--meshes", type=int, nargs="+", default=[16,24,32,40])
    args = parser.parse_args()
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-"+uuid4().hex[:8]
    output = RESULTS / tag
    output.mkdir(parents=True)
    print(output, flush=True)
    record = dict(run_id=tag, stage=args.stage,
                  sources={f.name:sha(f) for f in [HERE/"transport.py",HERE/"study.py",HERE/"protocol.toml",
                                                  HERE.parent/"film_reference.py"]}, cases={})

    def save(name, value):
        record["cases"][name] = value
        write_json(output/"summary.json",record)
        fluxes = {k:round(v["mean_flux_m_s"]*1e3,6) for k,v in value["regions"].items()}
        print(name,fluxes,flush=True)

    if args.stage == "controls":
        for dx in P["normal_spacings_um"]:
            tag = f"plug_{dx}"
            save(tag,plug_control(dx,1.,output,tag))
            tag = f"sphere_{dx}"
            save(tag,sphere_control(dx,output,tag))
        tag = "plug_half_ds"
        save(tag,plug_control(.1,.5,output,tag))
        return
    for cells in args.meshes:
        for dx in P["normal_spacings_um"]:
            tag = f"bubble_n{cells}_{dx}"
            save(tag,bubble_case(cells,dx,output,tag))
    tag = "finer_normal"
    save(tag,bubble_case(32,.05,output,tag))
    controls = {"halved_time":{"step_factor":.0625}, "halved_ds":{"ds_um":1.},
                "deeper_join":{"join_um":3.2}, "refined_bulk":{"outer_um":.2},
                "shorter_bulk":{"depth_um":8.}, "diffusion_only":{"moving":False},
                "saturated":{"uniform":True}, "measured_normal":{"use_normal_increment":True}}
    for name, kwargs in controls.items():
        save(name,bubble_case(32,.1,output,name,**kwargs))
    tag = "narrow_carrier_interface_n24"
    save(tag,bubble_case(24,.1,output,tag,interface_width=3))
    if 40 in args.meshes:
        tag = "measured_normal_n40"
        save(tag,bubble_case(40,.1,output,tag,use_normal_increment=True))
    if 32 in args.meshes:
        base_curve = np.genfromtxt(output/"bubble_n32_0.1_surface.csv",delimiter=",",names=True)
        alt_curve = np.genfromtxt(output/"measured_normal_surface.csv",delimiter=",",names=True)
        if not np.array_equal(base_curve["s_over_H"], alt_curve["s_over_H"]):
            raise ValueError("The two normal-velocity reconstructions use different arc stations")
        np.savetxt(output/"surface_n32.csv",
                   np.column_stack((base_curve["s_over_H"],base_curve["mean_flux_m_s"],alt_curve["mean_flux_m_s"])),
                   delimiter=",",header="s_over_H,mean_flux_m_s,alternate_mean_flux_m_s",comments="")


if __name__ == "__main__":
    main()
