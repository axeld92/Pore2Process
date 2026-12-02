"""Verify and run oxygen uptake on time-dependent phase-field meridians."""
import argparse
from datetime import datetime, timezone
from math import pi, sqrt
from pathlib import Path
from uuid import uuid4

import numpy as np

from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT
from ..bubble_patches.study import bubble_grid, profile, linear_edges, UM, weighted_mean
from ..bubble_patches.transport import normal_edges, solve as fixed_solve
from . import oxygen_ale as ale

HERE = Path(__file__).resolve().parent
BASE = ROOT/"results/mass_transfer/taylor_oxygen/moving_film/oxygen"
H, U0, D = .0004, .5, 2e-9
T1, T2 = 1e-4, 2e-4


def normal_mesh(dx_um):
    return normal_edges(dx_um*UM,1.6*UM,12*UM,.4*UM)


def sheet(dx_um, expansion=1200., velocity=(.18,.07)):
    """Stretch tangentially and translate a saturated sheet in still relative normal flow."""
    edges, join = normal_mesh(dx_um)
    s0 = np.linspace(0,100*UM,21)
    nc = .5*(edges[1:]+edges[:-1])
    ns,nn = len(s0)-1,len(nc)
    normal = np.tile([0.,1.],(len(s0),1))
    frames = []
    times = np.linspace(0,T2,9)
    for t in times:
        length_factor = 1+expansion*t
        xy = np.column_stack((s0*length_factor+velocity[0]*t,np.full_like(s0,velocity[1]*t)))
        us = np.empty((ns+1,nn,2))
        us[:,:,0] = (velocity[0]+expansion*s0)[:,None]
        us[:,:,1] = velocity[1]
        un = np.empty((ns,nn+1,2))
        un[:,:,0] = .5*(us[1:,0,0]+us[:-1,0,0])[:,None]
        un[:,:,1] = velocity[1]
        lateral = np.full((ns,nn),-expansion/length_factor)
        frames.append(ale.Frame(xy,normal,us,un,lateral,np.zeros(ns),xy[:,0]))
    return ale.Trajectory(times,frames,edges,join,"translating and stretching analytical sheet",H,False)


def exact_sheet_flux(expansion, t1=T1, t2=T2):
    numerator = 2*(sqrt(t2)-sqrt(t1)) + 2*expansion/3*(t2**1.5-t1**1.5)
    denominator = t2-t1+expansion/2*(t2**2-t1**2)
    return sqrt(D/pi)*numerator/denominator


def streamwise_interpolate(s_src, values, s):
    return np.stack([np.interp(s,s_src,col) for col in values.T],axis=1)


def carrier_trajectory(path, dx_um, ds_um=2., all_donors=False, stride=1):
    n,join = normal_mesh(dx_um)
    nc = .5*(n[1:]+n[:-1])
    with np.load(path) as series:
        times = series["age_s"][::stride]
        if len(times)<3 or times[0]>1e-12 or times[-1]<T2-1e-12:
            raise ValueError("The carrier series does not bracket the oxygen interval")
        if not np.isclose(float(series["H_m"]),H) or not np.isclose(float(series["U0_m_s"]),U0):
            raise ValueError("OpenLB and oxygen use different carrier scaling")
        wall_rays = series["wall_distance_H"][::stride]*H
        if np.isnan(wall_rays).any() or np.min(wall_rays) <= n[-1]:
            raise ValueError("The oxygen strip reaches the native wall in a moving-interface frame")
        # Fixed fractional stations serve as grid labels, not physical tracers.
        xi = linear_edges(1.,ds_um*UM/(np.median(series["s_H"][:,-1])*H))
        xis = .5*(xi[1:]+xi[:-1])
        raw_fraction = series["station_fraction"]
        eta = series["eta_H"]*H
        utkey,unkey,zkey = ("ut_all_U0","un_all_U0","duz_all_dz_H_U0") if all_donors else ("ut_U0","un_U0","duz_dz_H_U0")
        frames=[]
        for j in range(0,len(series["age_s"]),stride):
            xy = H*streamwise_interpolate(raw_fraction,np.column_stack((series["x_H"][j],series["y_H"][j])),xi)
            N = streamwise_interpolate(raw_fraction,series["normal_xy"][j],xi)
            N /= np.linalg.norm(N,axis=1)[:,None]
            tang = streamwise_interpolate(raw_fraction,series["tangent_xy"][j],xi)
            tang /= np.linalg.norm(tang,axis=1)[:,None]
            Nmid = streamwise_interpolate(raw_fraction,series["normal_xy"][j],xis)
            Nmid /= np.linalg.norm(Nmid,axis=1)[:,None]
            tmid = streamwise_interpolate(raw_fraction,series["tangent_xy"][j],xis)
            tmid /= np.linalg.norm(tmid,axis=1)[:,None]
            def sample(key,s_coord,radii):
                return profile(raw_fraction,eta,series[key][j],s_coord,radii)
            ut,un = sample(utkey,xi,nc),sample(unkey,xi,nc)
            u_side = U0*(ut[:,:,None]*tang[:,None,:]+un[:,:,None]*N[:,None,:])
            ut,un = sample(utkey,xis,n),sample(unkey,xis,n)
            u_outer = U0*(ut[:,:,None]*tmid[:,None,:]+un[:,:,None]*Nmid[:,None,:])
            strain = U0/H*sample(zkey,xis,nc)
            kz = np.interp(xis,raw_fraction,series["curvature_z_H"][j])/H
            frames.append(ale.Frame(xy,N,u_side,u_outer,strain,kz,xy[:,0]))
    # The flow has already been expressed in the instantaneous centroid frame.
    # Coordinates here use that same translating frame; acceleration does not
    # enter passive scalar advection. Actual shape and station motion remain.
    return ale.Trajectory(times,frames,n,join,str(path.name),H,True)


def do_case(tr, **kwargs):
    return ale.run(tr,d=D,begin=T1,end=T2,**kwargs)


def historical_comparison(source, output):
    """Apply the unchanged published static solver to the exact middle-time carrier."""
    keys = ("s_H","x_H","wall_distance_H","curvature_s_H","curvature_z_H",
            "ut_U0","un_U0","duz_dz_H_U0")
    with np.load(source) as series:
        times=series["age_s"]
        i=np.clip(np.searchsorted(times,T1,side="right")-1,0,len(times)-2)
        fraction=(T1-times[i])/(times[i+1]-times[i])
        snapshot={k:(1-fraction)*series[k][i]+fraction*series[k][i+1] for k in keys}
        snapshot["eta_H"]=series["eta_H"]
    mid=output/"middle_frozen_meridian.npz"
    np.savez_compressed(mid,**snapshot)
    result={}
    for name,increment in (("continuity",False),("uniform_normal_increment",True)):
        grid,regions,_=bubble_grid(mid,.1,2.,1.6,12.,.4,True,increment)
        fixed=fixed_solve(grid,T2,T1,.125*(.1*UM)**2/D)
        result[name]=dict(region_flux_m_s={r:weighted_mean(fixed["section_flux"],w)
                                          for r,w in regions.items()},
                          concentration_bounds=[fixed["min_c"],fixed["max_c"]],
                          maximum_inventory_error=max(fixed["peak_balance_residual_per_scale"]))
    return result


def compare_curves(reference, alternate):
    with np.load(reference) as a,np.load(alternate) as b:
        candidate=np.interp(a["station_fraction"],b["station_fraction"],b["flux_m_s"])
        delta=candidate-a["flux_m_s"]
        s=a["mean_arclength_coordinate_over_H"]
        result={}
        for name,region in (("full",np.ones(s.shape,dtype=bool)),("shoulder",(s>=.20)&(s<=.65))):
            where=np.flatnonzero(region)
            peak=where[np.argmax(np.abs(delta[where]))]
            result[name]=dict(mean_abs_m_s=float(abs(delta[where]).mean()),
                              peak_abs_m_s=float(abs(delta[peak])),peak_location_s_H=float(s[peak]),
                              rms_relative_to_reference_flux=float(np.sqrt(np.mean(delta[where]**2))/np.mean(a["flux_m_s"][where])))
        return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=("controls","carrier"))
    parser.add_argument("--input",type=Path,help="Time-resolved meridian NPZ for a carrier run")
    parser.add_argument("--cells",type=int,help="Number of OpenLB carrier cells across the duct")
    parser.add_argument("--full",action="store_true",help="Include temporal, taper, donor and spatial controls")
    parser.add_argument("--level-test",action="store_true",help="Only paired moving and frozen liquid reconstructions at 0.1 µm")
    parser.add_argument("--compact",type=Path,help="Also write the complete JSON record to this path")
    args=parser.parse_args()
    if args.stage=="carrier" and (args.input is None or args.cells is None or args.cells<1):
        parser.error("carrier requires --input and --cells")
    tag=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-"+uuid4().hex[:6]
    out=BASE/"runs"/tag
    out.mkdir(parents=True)
    here=HERE.parent
    sources=[HERE/"oxygen_ale.py",HERE/"oxygen_study.py",here/"bubble_patches"/"transport.py",
             here/"bubble_patches"/"study.py"]
    rec=dict(run_id=tag,stage=args.stage,sources={str(f.relative_to(here)):sha(f) for f in sources},
             physical_scaling=dict(H_m=H,U0_m_s=U0,D_m2_s=D),oxygen_interval_s=[T1,T2],cases={})
    def save(name,value):
        if "surface" in value:
            np.savez_compressed(out/(name+"_surface.npz"),**value.pop("surface"))
        rec["cases"][name]=value
        write_json(out/"summary.json",rec)
        rates={k:round(v["mean_flux_m_s"]*1000,6) for k,v in value["regions"].items()}
        print(name,rates,flush=True)
    def finish():
        if args.compact:
            write_json(args.compact,rec)
    print(out,flush=True)
    if args.stage=="controls":
        for dx in (.2,.1,.05):
            tr=sheet(dx)
            result=do_case(tr)
            exact=exact_sheet_flux(1200.)
            result.update(exact_mean_flux_m_s=exact,signed_flux_relative_error=result["regions"]["sheet"]["mean_flux_m_s"]/exact-1)
            save(f"stretch_{dx}",result)
        tr=sheet(.1)
        save("uniform_zero_flux",do_case(tr,fresh=.37,gas_active=False))
        save("saturated",do_case(tr,fresh=1.))
        save("alternative_sheet",do_case(tr,closure="normal",taper=6*UM))
        save("tangential_mesh_stationary_translation",do_case(sheet(.1,velocity=(0.,0.))))
        return finish()
    rec.update(carrier_cells=args.cells,carrier_source=args.input.name,
               carrier_sha256=sha(args.input),nominal_taper_um=H/args.cells/UM)
    with np.load(args.input) as inputs:
        rec.update(native_series_sha256=str(inputs["series_sha256"]),
                   native_compact_input_sha256=str(inputs["compact_source_sha256"]),
                   iso_level=float(inputs["level"]),native_age_range_s=inputs["age_s"][[0,-1]].tolist(),
                   native_frame_count=len(inputs["age_s"]),
                   minimum_wall_clearance_um=float(np.min(inputs["wall_distance_H"])*H/UM),
                   sampled_liquid_depth_um=float(normal_mesh(.1)[0][-1]/UM))
    tr_cache={}
    def solve(dx=.1,ds=2.,donors=False,stride=1,frozen=False,closure="continuity",taper_factor=1.,**opts):
        key=(dx,ds,donors,stride)
        if key not in tr_cache:
            tr_cache[key]=carrier_trajectory(args.input,dx,ds,donors,stride)
        tr=tr_cache[key].freeze(T1) if frozen else tr_cache[key]
        result=do_case(tr,closure=closure,taper=taper_factor*H/args.cells,surface=True,**opts)
        result.update(dx_um=dx,requested_ds_um=ds,all_phase_donors=donors,native_series_stride=stride,
                      frozen_at_age_s=T1 if frozen else None,closure=closure,
                      taper_length_um=("uniform_offset" if np.isinf(taper_factor) else taper_factor*H/args.cells/UM))
        return result
    for dx in ((.1,) if args.level_test else (.2,.1)):
        for closure in ("continuity","normal"):
            save(f"moving_{closure}_{dx}",solve(dx=dx,closure=closure))
    for closure in ("continuity","normal"):
        save(f"frozen_{closure}_0.1",solve(frozen=True,closure=closure))
    if args.level_test:
        return finish()
    save("frozen_uniform_increment",solve(frozen=True,closure="normal",taper_factor=np.inf))
    save("frozen_first_order_uniform_increment",solve(frozen=True,closure="normal",taper_factor=np.inf,normal_order=1))
    rec["published_static_solver_at_middle_time"]=historical_comparison(args.input,out)
    for factor in (.5,2.):
        save(f"moving_taper_{factor}",solve(closure="normal",taper_factor=factor))
    save("moving_saturated",solve(fresh=1.))
    if args.full:
        for closure in ("continuity","normal"):
            save(f"moving_{closure}_0.05",solve(dx=.05,closure=closure))
            save(f"all_donors_{closure}",solve(donors=True,closure=closure))
            save(f"half_cadence_{closure}",solve(stride=2,closure=closure))
        save("half_ds",solve(ds=1.))
        save("half_dt",solve(step_factor=.0625))
        save("first_order_normal_advection",solve(normal_order=1))
        save("orthogonal_conductances",solve(cross_metric=False))
        save("frozen_taper_half",solve(frozen=True,closure="normal",taper_factor=.5))
        save("frozen_taper_double",solve(frozen=True,closure="normal",taper_factor=2.))
        comparisons=(("moving_continuity_0.1","half_cadence_continuity"),
                     ("moving_normal_0.1","half_cadence_normal"),
                     ("moving_continuity_0.1","moving_normal_0.1"),
                     ("moving_continuity_0.1","frozen_continuity_0.1"),
                     ("moving_normal_0.1","frozen_normal_0.1"))
        rec["surface_curve_comparisons"]={f"{a}_to_{b}":compare_curves(out/(a+"_surface.npz"),out/(b+"_surface.npz"))
                                            for a,b in comparisons}
        write_json(out/"summary.json",rec)
    finish()


if __name__=="__main__":
    main()
