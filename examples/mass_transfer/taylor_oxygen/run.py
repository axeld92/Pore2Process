"""Build or run the planar-oxygen and Taylor-bubble calculations."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import subprocess
import tomllib
from uuid import uuid4

import numpy as np
import pyvista as pv

from examples.adsorption.disordered_packing.mesh import shared_faces
from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT
from pore2process_demo.runtime.openlb import build_case

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / "protocol.toml"
P = tomllib.loads(PROTOCOL.read_text())
BUILD = ROOT / ".local/taylor_oxygen/projected/build"
OUT = ROOT / "results/mass_transfer/taylor_oxygen"
BUILD_RECORD = OUT / "projected_build/build.json"
BINARY = BUILD / "capillary3d"


def execute(folder, args):
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "native.log").open("w") as log:
        subprocess.run([str(BINARY), *map(str, args)], cwd=folder, stdout=log,
                       stderr=subprocess.STDOUT, check=True)


def csv(folder, name):
    table = np.genfromtxt(folder / name, delimiter=",", names=True, ndmin=1)
    if any(not np.isfinite(table[col]).all() for col in table.dtype.names):
        raise ValueError(f"Nonfinite values in {folder / name}")
    return table


def analytical_fraction(fo):
    """Film-average saturation for a fixed interfacial concentration and a reflecting wall."""
    eigenvalues = (np.arange(512) + 0.5) * np.pi
    return float(1 - np.sum(2 * np.exp(-eigenvalues**2 * fo) / eigenvalues**2))


def balance_error(rows):
    stored = rows["mass"] + rows["wall_in_flight"]
    return float(np.max(np.abs(stored - stored[0] - rows["gas_supply"])))


def films(base):
    f = P["film"]
    d, width = f["diffusivity_m2_s"], f["thickness_m"]
    runs = [(n, width, f["lattice_diffusivity"]) for n in f["resolutions"]]
    runs += [(64, w, f["lattice_diffusivity"]) for w in f["thickness_sensitivity_m"]]
    runs += [(64, width, f["time_step_control_lattice_diffusivity"])]
    times = [f["contact_length_m"]/u for u in f["bubble_speeds_m_s"]]
    summaries = []
    for n, thickness, d_lattice in runs:
        dx = thickness/n
        # Choose dt to hit both exposure times exactly.
        steps = round(times[0]*d/(d_lattice*dx**2))
        dt = times[0]/steps
        folder = base / f"film_n{n}_um{1e6*thickness:g}_D{d_lattice:g}"
        args = ["film", n, d*dt/dx**2, round(times[-1]/dt), steps, 0.]
        execute(folder, args)
        data = csv(folder, "oxygen.csv")
        if len(data)!=3 or list(data["step"])!=[0,steps,2*steps]:
            raise ValueError("Film output does not cover the two contact times")
        fractions = data["mass"]/data["liquid_cells"]
        analytical = [analytical_fraction(d*t/thickness**2) for t in times]
        # Two mirrored films with nine faces each, on the two sides of the bath.
        flux = (data["gas_supply"][2]-data["gas_supply"][1])*dx/(18*(times[1]-times[0]))
        exact_flux = thickness*(analytical[1]-analytical[0])/(times[1]-times[0])
        summaries.append(dict(n=n, thickness_m=thickness, dx_m=dx, dt_s=dt,
            native_args=args, initial_deficit_normalized_to=1,
            times_s=times, concentration_fraction=fractions[1:].tolist(),
            exact_fraction=analytical, flux_per_initial_driving_force_m_s=float(flux),
            exact_flux_per_initial_driving_force_m_s=exact_flux,
            flux_relative_error=float(abs(flux/exact_flux-1)),
            peak_balance_error_per_supplied=balance_error(data)/data["gas_supply"][-1]))
    return summaries


def surface_area(field):
    grid = pv.ImageData(dimensions=field.shape)
    grid.spacing = (1/field.shape[1],)*3
    grid.point_data["liquid"] = field.ravel(order="F")
    surface = grid.contour([0.5], scalars="liquid", method="flying_edges")
    return float(surface.area), int(surface.n_open_edges)


def project_faces(folder, field):
    n = field.shape[1]
    inside = field[...,0] > 0.5
    ijk = np.argwhere(inside).astype(np.int32)
    velocity = field[...,1:][inside]
    # The shared-face routine is periodic. Extra empty planes isolate y and z.
    ijk[:,1:] += 1
    faces = shared_faces(ijk,velocity,(4*n,n+2,n+2),1.)
    for name, data in faces.items():
        data.tofile(folder/name)
    ijk.tofile(folder/"coords.i32")
    config = ROOT / ".local/julia_runtime.json"
    julia = json.loads(config.read_text())["executable"] if config.is_file() else shutil.which("julia")
    if not julia:
        raise RuntimeError("Julia is needed for the conservative face projection")
    target = float(velocity[:,0].sum())
    with (folder/"projection.log").open("w") as log:
        subprocess.run([julia,"--startup-file=no","--compiled-modules=existing",str(HERE/"project.jl"),
                        str(folder),str(target)],stdout=log,stderr=subprocess.STDOUT,check=True)
    q = np.fromfile(folder/"balanced.f64", dtype="<f8")
    left, right = faces["left.i32"]-1, faces["right.i32"]-1
    axis, raw = faces["axis.u8"]-1, faces["unbalanced.f64"]
    volume = np.bincount(left,weights=q,minlength=len(ijk))-np.bincount(right,weights=q,minlength=len(ijk))
    max_div = float(np.max(np.abs(volume)))
    norm = float(np.linalg.norm(raw))
    correction = float(np.linalg.norm(q-raw)/norm)
    if max_div > 1e-10*np.max(np.abs(q)) or abs(q[axis==0].sum()-target)>1e-10*norm:
        raise ValueError("Projected velocities do not conserve cell volume or axial throughput")
    rates=np.zeros((len(ijk),3))
    rates[left,axis]=q
    return rates, dict(rms_relative_change=correction,max_cell_divergence=max_div)


def bubble_case(base, n, drive, width, reuse=None):
    b = P["bubble"]
    u = b["reference_reynolds"]*b["lattice_kinematic_viscosity"]/n
    tick = u/n
    steps = round(b["carrier_end_reference_advection_times"]/tick)
    folder = base / f"bubble_n{n}_g{drive:g}_w{width:g}"
    args = ["hydro", n, drive, steps, max(1, steps//80), width]
    hydro = folder if reuse is None else reuse/folder.name
    if reuse is None:
        execute(folder, args)
    else:
        old = json.loads((reuse/"summary.json").read_text())
        prior = next(x for x in old["bubble"] if (x["n"],x["drive"],x["width_cells"])==(n,drive,width))
        if old["source_sha256"]["carrier.h"]!=sha(HERE/"openlb/carrier.h") or prior["native_args"]!=args:
            raise ValueError("Saved hydrodynamics source or conditions differ")
        folder.mkdir(parents=True)
    history = csv(hydro, "hydro.csv")
    field = np.fromfile(hydro/"hydro.bin", dtype=np.float64).reshape(4*n,n,n,4)
    if history["step"][-1]!=steps or not np.isclose(np.sum(1-field[...,0]),history["gas_volume"][-1]):
        raise ValueError("Saved phase volume or end time differs from the carrier history")
    position = np.unwrap(history["centre_x"]*(2*np.pi/(4*n)))*(4*n/(2*np.pi))
    def speed(start, end):
        mask = (history["step"] >= start*steps) & (history["step"] <= end*steps)
        return float(np.polyfit(history["step"][mask], position[mask], 1)[0])
    prior, ub = speed(0.5,0.75), speed(0.75,1)
    field = np.roll(field, 2*n-round(position[-1]) % (4*n), axis=0)
    area, open_edges = surface_area(field[...,0])
    if open_edges or area<=0:
        raise ValueError("The recentered gas isosurface must be closed")
    field[...,1] -= ub
    rates, projection = project_faces(folder,field)
    baseline_ratio = P["advection"]["baseline_lattice_diffusivity"]*b["reference_peclet"]/(u*n)
    studies = [("absorption",0.,baseline_ratio,b["reference_peclet"]),
               ("uniform",1.,baseline_ratio,b["reference_peclet"])]
    if drive==1 and width==b["base_interface_width_cells"]:
        studies.append(("high_pe",0.,P["advection"]["high_pe_max_scalar_step_over_carrier_step"],
                        P["advection"]["high_peclet_control"]))
    if (n,drive,width)==(24,1.,4):
        studies += [("half_step",0.,baseline_ratio*P["advection"]["time_step_control_lattice_diffusivity"]/
                     P["advection"]["baseline_lattice_diffusivity"],b["reference_peclet"]),
                    ("unprojected_uniform",1.,1.,b["reference_peclet"])]
    outputs = {}
    for mode, initial, ratio, pe in studies:
        # Keep identical physical sample times across the time-step control.
        scalar_steps = 2*max(1,round(b["oxygen_end_reference_advection_times"]/(2*tick*ratio)))
        ratio = b["oxygen_end_reference_advection_times"]/(scalar_steps*tick)
        d_lattice = u*n/pe*ratio
        sub = folder / mode
        sub.mkdir()
        scalar_field=field.copy()
        scalar_field[...,1:] *= ratio
        scalar_field.tofile(sub/"carrier.bin")
        (rates*ratio).tofile(sub/"faces.bin")
        solver_mode="bubble" if mode=="unprojected_uniform" else "projected"
        scalar_args = [solver_mode, n, d_lattice, scalar_steps, max(1,scalar_steps//8), initial]
        execute(sub, scalar_args)
        rows = csv(sub, "oxygen.csv")
        if rows["step"][-1]!=scalar_steps:
            raise ValueError("Incomplete oxygen history")
        cells = rows["liquid_cells"][-1]
        mean = rows["mass"]/cells
        outputs[mode] = dict(native_args=scalar_args, peclet=pe, scalar_step_over_carrier=ratio, mean=mean.tolist(),
            min=float(min(rows["min_c"])), max=float(max(rows["max_c"])),
            peak_balance_error_per_liquid_capacity=balance_error(rows)/cells,
            supplied_per_liquid_capacity=(rows["gas_supply"]/cells).tolist(),
            wall_in_flight_change_per_liquid=float((rows["wall_in_flight"][-1]-rows["wall_in_flight"][0])/cells))
        liquid_fraction=cells/(4*n**3)
        mid, = np.flatnonzero(rows["step"]==scalar_steps//2)
        if initial==0. and 0<mean[mid]<mean[-1]<1:
            duration=(rows["step"][-1]-rows["step"][mid])*tick*ratio
            outputs[mode]["kla_times_width_over_reference"]=float(liquid_fraction*np.log((1-mean[mid])/(1-mean[-1]))/duration)
            outputs[mode]["transfer_interval_reference_times"]=[duration,2*duration]
    kla=outputs["absorption"]["kla_times_width_over_reference"]
    return dict(n=n, drive=drive, width_cells=width, native_args=args,
        hydrodynamics_sha256=sha(hydro/"hydro.bin"), hydro_history_sha256=sha(hydro/"hydro.csv"),
        carrier_run=hydro.parent.name, projection=projection,
        lattice_reference_speed=u, time_end=history["step"][-1]*tick,
        phase_gas_volume_relative_drift=float(np.max(np.abs(history["gas_volume"]/history["gas_volume"][0]-1))),
        min_phi=float(history["min_phi"].min()), max_phi=float(history["max_phi"].max()),
        peak_lattice_speed=float(history["max_speed"].max()),
        bubble_speed_over_reference=ub/u, previous_speed_over_reference=prior/u,
        late_speed_relative_change=abs(ub/prior-1),
        liquid_volume_fraction=liquid_fraction, area_times_width=area/4, open_edges=open_edges,
        transfer_interval_reference_times=outputs["absorption"]["transfer_interval_reference_times"],
        kla_times_width_over_reference=float(kla),
        sherwood_width=float(kla/(area/4)*b["reference_peclet"]), **outputs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["build","film","bubble","all"])
    parser.add_argument("--carrier-run",type=Path,help="Reuse equivalent completed native hydrodynamics from this run directory")
    args = parser.parse_args()
    if args.stage=="build":
        record=build_case(HERE/"openlb",BUILD,BUILD_RECORD.parent)
        record["binary_sha256"]=sha(BINARY)
        write_json(BUILD_RECORD,record)
        return
    record = json.loads(BUILD_RECORD.read_text())
    for name, digest in record["source_sha256"].items():
        if sha(HERE/"openlb"/name)!=digest:
            raise SystemExit(f"Source changed, rebuild before running: {name}")
    if not BINARY.exists() or sha(BINARY)!=record["binary_sha256"]:
        raise SystemExit("Rebuild the native binary before running")
    tag=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-"+uuid4().hex[:8]
    base=OUT/"runs"/tag
    base.mkdir(parents=True)
    summary=dict(run_id=tag, protocol_sha256=sha(PROTOCOL), source_sha256=record["source_sha256"],
                 vendor=record["vendor_integrity"], binary_sha256=sha(BINARY),
                 runner_sha256=sha(Path(__file__)), projection_sha256=sha(HERE/"project.jl"),
                 compiler=record["compiler"], film=[], bubble=[])
    print(base,flush=True)
    if args.stage in ("film","all"):
        summary["film"]=films(base)
        write_json(base/"summary.json",summary)
    if args.stage in ("bubble","all"):
        b=P["bubble"]
        cases=[(n,g,b["base_interface_width_cells"]) for g in b["acceleration_factors"]
               for n in b["resolutions"]]
        cases.append((24,1.,b["width_control_cells"]))
        for case in cases:
            result=bubble_case(base,*case,reuse=args.carrier_run)
            summary["bubble"].append(result)
            write_json(base/"summary.json",summary)
            print(f"N={case[0]} drive={case[1]} width={case[2]} kLa H/Uref={result['kla_times_width_over_reference']:.5f}",flush=True)


if __name__=="__main__":
    main()
