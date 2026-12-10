"""Reproduce the two water predictions, numerical controls and held-out comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import tomllib

from pore2process_demo.paths import ROOT
from pore2process_demo.runtime.openlb import build_case

HERE = Path(__file__).resolve().parent
EVIDENCE = ROOT / "literature/sources/wild2023/evidence.toml"
PROTOCOL = HERE / "protocol.toml"
OUT = ROOT / "results/mass_transfer/wild_column"
BUILD = ROOT / ".local/wild_column/build"


def read(path):
    return tomllib.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def ordinate(fig, y):
    y0, y1 = fig["y_frame"]
    v0, v1 = fig["y_domain"]
    return v0 + (y-y0)*(v1-v0)/(y1-y0)


def physical(gas_cm_s, diameter, eps, speed_factor=1.):
    p = read(PROTOCOL)
    T = p["temperature_K"]
    D = 1e-4 * 10**(-4.410 + 773.8/T - (506.4/T)**2)
    U = gas_cm_s*.01/eps*speed_factor
    nu = p["water_kinematic_viscosity_m2_s"]
    if not (0 < eps < 1 and min(diameter, gas_cm_s, U, D) > 0):
        raise ValueError("Invalid water case")
    return dict(gas_velocity_cm_s=gas_cm_s, diameter_m=diameter, gas_fraction=eps,
                assumed_slip_m_s=U, area_per_liquid_volume_m_inv=6*eps/((1-eps)*diameter),
                D_m2_s=D, nu_m2_s=nu, re_d=U*diameter/nu, pe_d=U*diameter/D)


def conditions():
    # No reference kLa, Fig. 8, measured kL or transfer correlation enters the solver.
    e, p = read(EVIDENCE), read(PROTOCOL)
    return [physical(u, .001*ordinate(e["fig4"], d[1]), ordinate(e["fig7"], h[1]))
            for u, d, h in zip(p["gas_velocities_cm_s"], e["fig4"]["centres"], e["fig7"]["centres"], strict=True)]


def measured():
    fig = read(EVIDENCE)["fig8"]
    return [ordinate(fig, row[1]) for row in fig["centres"]]

def histogram_bins():
    fig = read(EVIDENCE)["fig5_high"]
    return [(f"size_{j+2:02d}",round(fig["diameter_start_mm"]+j*fig["bin_spacing_mm"],2)*.001,y)
            for j,y in enumerate(fig["top_rows_px"])]


def plan():
    cases = conditions()
    f7 = read(EVIDENCE)["fig7"]
    items = {}

    def sphere(name, case, grids, mode="clean", friction=0., outer=12.):
        items[name] = dict(case=case, mode=mode, friction=friction, outer=outer,
                           re=case["re_d"]/2, kappa=2/case["pe_d"], grids=list(grids))

    middle = (96, 96, 220, 164)
    for tag, c in zip(("low", "high"), cases, strict=True):
        sphere(tag+"_coarse", c, (64, 64, 145, 100))
        sphere(tag+"_middle", c, middle)
        sphere(tag+"_fine", c, (144, 144, 320, 240))
        sphere(tag+"_outer", c, middle, outer=18.)
        sphere(tag+"_partial", c, middle, mode="navier", friction=5.)
        for label, f in (("slower", .75), ("faster", 1.25)):
            alt = physical(c["gas_velocity_cm_s"], c["diameter_m"], c["gas_fraction"], f)
            sphere(tag+"_"+label, alt, middle)
    c = cases[0]
    for name, y in zip(("low_holdup_plus", "low_holdup_minus"),f7["low_bar_y"],strict=True):
        sphere(name, physical(c["gas_velocity_cm_s"], c["diameter_m"], ordinate(f7, y)), middle)
    c = cases[1]
    sphere("high_holdup_text", physical(c["gas_velocity_cm_s"], c["diameter_m"], f7["upper_text_value"]), middle)
    sphere("potential", cases[0], (96, 96, 220, 164), mode="potential")
    # Only the high rate has a matching published distribution. Use one slip for
    # all sizes: individual velocities and liquid recirculation were not measured.
    for key,diam,_ in histogram_bins():
        sphere(key,physical(c["gas_velocity_cm_s"],diam,c["gas_fraction"]),middle)
    for name, mode, k, outer, n in (("diffusion","diffusion",1.,3.,56),
                                     ("creeping_coarse","creeping",.01,12.,48),
                                     ("creeping_fine","creeping",.01,12.,96)):
        items[name] = dict(case=None, mode=mode, friction=0., outer=outer, re=0., kappa=k, grids=[n,n,128,96])
    return items


def julia():
    conf = ROOT / ".local/julia_runtime.json"
    return os.environ.get("JULIA") or (json.loads(conf.read_text())["executable"] if conf.exists()
                                       else shutil.which("julia") or "julia")


def fields(names, items):
    # A single Julia session per group amortizes compilation. Only complete,
    # source-matched cases can be reused when resuming an interrupted sweep.
    todo = []
    for name in names:
        d = items[name]
        folder = OUT / "cases" / name
        folder.mkdir(parents=True, exist_ok=True)
        stamp = folder/"field_inputs.json"
        identity = {"parameters":d, "flow_solver_sha256":sha(HERE/"sphere.jl")}
        if (stamp.exists() and json.loads(stamp.read_text())==identity and
            (folder/"steady.toml").exists() and (folder/"velocity.bin").exists()):
            continue
        args = [folder,d["mode"],d["re"],d["kappa"],d["friction"],d["outer"],*d["grids"]]
        todo.append((list(map(str,args)),stamp,identity))
    if not todo:
        return
    # Write the completion stamp immediately after each successful case, so other
    # independent cases and postprocessing survive a later failed stage.
    code = ('include(ARGS[1]); using TOML; for i=2:12:length(ARGS); '
            'WildSphere.main(ARGS[i:i+9]); write(ARGS[i+10],ARGS[i+11]); end')
    args = [v for row, stamp, ident in todo for v in [*row, str(stamp), json.dumps(ident)]]
    subprocess.run([julia(), "--startup-file=no", "-e", code, str(HERE/"sphere.jl"), *args],check=True)


def native(name, d, tag, gap, dt, paths, seed, threads):
    folder = OUT/"cases"/name
    key = folder/(tag+".counts")
    spec = dict(kappa=d["kappa"],gap_radii=gap,dt_radius_over_slip=dt,replicas=24,
                paths_per_replica=paths,seed=seed,velocity_sha256=sha(folder/"velocity.bin"),
                executable_sha256=sha(BUILD/"oxygen"))
    stamp = folder/(tag+".json")
    if not (stamp.exists() and json.loads(stamp.read_text())==spec and key.exists()):
        args = [BUILD/"oxygen",folder/"velocity.bin",d["kappa"],gap,dt,24,paths,seed,key]
        with (folder/(tag+".log")).open("w") as log:
            subprocess.run(list(map(str,args)),cwd=folder,env={**os.environ,"OMP_NUM_THREADS":str(threads)},
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        write(stamp,spec)
    rows = [list(map(int,line.split())) for line in key.read_text().splitlines()[1:]]
    if (len(rows)!=24 or [v[0] for v in rows]!=list(range(24))
        or not all(n==paths and 0<e<n and s>=m>0 for _,n,e,s,m in rows)):
        raise ValueError("Incomplete independent OpenLB replicas")
    factor = 2*(1+gap)/gap
    values = [factor*row[2]/paths for row in rows]
    se = statistics.stdev(values)/math.sqrt(len(values))
    return {**spec, "escaped_counts":[row[2] for row in rows],"maximum_steps":max(row[4] for row in rows),
            "sh_d":statistics.mean(values),"mc_95_halfwidth_sh":2.068657610*se}


def native_jobs(items, threads):
    seed = read(PROTOCOL)["native_seed"]
    jobs = [("diffusion","exact_shell",.025,.00012,16000), ("potential","potential_control",None,.00625,12000)]
    for name in ("low_fine","high_fine"):
        jobs += [(name,"primary",.14,.00625,24000), (name,"larger_gap",.24,.00625,14000),
                 (name,"smaller_step",.14,.003125,14000)]
    for name,_,_ in histogram_bins():
        jobs.append((name,"size_class",.14,.00625,3000))
    out = {}
    for k,(name,tag,shell,dt,n) in enumerate(jobs):
        d=items[name]
        g=shell if name=="diffusion" else (.14 if shell is None else shell)*math.sqrt(d["kappa"])
        out.setdefault(name,{})[tag]=native(name,d,tag,g,dt,n,seed+7919*k,threads)
    return out


def size_average(results,scalar,baseline):
    rows=histogram_bins()
    counts=[max(0,baseline-y) for _,_,y in rows]
    c=conditions()[1]
    surf=[n*d*d for n,(_,d,_) in zip(counts,rows,strict=True)]
    total=sum(surf)
    d32=sum(s*d for s,(_,d,_) in zip(surf,rows,strict=True))/total
    weights=[s/total for s in surf]
    kl=0.;fv=0.; se2=0.
    for w,(name,d,_) in zip(weights,rows,strict=True):
        z=results[name]["size_class"]
        scale=c["D_m2_s"]/d
        kl+=w*scale*z["sh_d"]
        fv+=w*scalar[name]["kL_m_s"]
        se2+=(w*scale*z["mc_95_halfwidth_sh"]/2.068657610)**2
    a=c["area_per_liquid_volume_m_inv"]
    ah=6*c["gas_fraction"]/((1-c["gas_fraction"])*d32)
    return dict(baseline_pixel=baseline, visible_number_frequency_percent=sum(counts)*30/(385-72),
                histogram_d32_mm=d32*1000, histogram_area_m_inv=ah, area_weights=weights,
                area_weighted_kL_m_s=kl, finite_volume_area_weighted_kL_m_s=fv,
                kLa_with_published_d32_area_per_s=kl*a, kLa_with_histogram_area_per_s=kl*ah,
                quadrature_mc_se_with_published_area_per_s=math.sqrt(se2)*a)


def summarize(items, results):
    scalar = {}
    for name,d in items.items():
        rec=read(OUT/"cases"/name/"steady.toml")
        c=d["case"]
        if c is not None:
            kl=rec["finite_volume_sherwood_d"]*c["D_m2_s"]/c["diameter_m"]
            rec.update(kL_m_s=kl,kLa_per_s=kl*c["area_per_liquid_volume_m_inv"])
        scalar[name]={"inputs":c,**rec}
    records=[]
    for tag,c,kobs in zip(("low","high"),conditions(),measured(),strict=True):
        v=results[tag+"_fine"]["primary"]
        sh_to_k=c["D_m2_s"]/c["diameter_m"]
        kl=v["sh_d"]*sh_to_k
        a=c["area_per_liquid_volume_m_inv"]
        records.append(dict(**c, predicted_kL_m_s=kl, measured_kLa_divided_by_area_m_s=kobs/a,
                            predicted_kLa_per_s=kl*a, measured_kLa_per_s=kobs,
                            percent_difference=100*(kl*a/kobs-1),
                            mc_95_halfwidth_per_s=v["mc_95_halfwidth_sh"]*sh_to_k*a))
    b=json.loads((OUT/"build/build.json").read_text())
    e=read(EVIDENCE)
    fig8interval=sorted(ordinate(e["fig8"],y) for y in e["fig8"]["low_bar_y"])
    hist=[size_average(results,scalar,base) for base in (384,385,386)]
    return dict(rows=records, measured_low_plotted_bar_per_s=fig8interval,measured_high_plotted_bar_per_s=None,
                high_histogram_sensitivity=hist,
                primary="OpenLB physical 3D stochastic characteristics on the finest finite-Re steady sphere flow",
                finite_volume=scalar,openlb=results,openlb_vendor=b["vendor_integrity"],compiler=b["compiler"],
                source_sha256={str(p.relative_to(ROOT)):sha(p) for p in
                               [EVIDENCE,PROTOCOL,HERE/"sphere.jl",HERE/"run.py",*sorted((HERE/"openlb").glob("*"))]})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",choices=("all","build","fields","native"),default="all")
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--threads",type=int,default=4)
    args=parser.parse_args()
    if min(args.workers,args.threads)<1:
        parser.error("workers and threads must be positive")
    items=plan()
    if args.stage in ("all","build"):
        # The common builder invalidates its legacy default object, so also
        # invalidate this application's object when its compiler flags change.
        if (BUILD/"config.mk").exists() and (BUILD/"config.mk").read_bytes()!=(HERE/"openlb/config.mk").read_bytes():
            (BUILD/"oxygen.o").unlink(missing_ok=True)
        build_case(HERE/"openlb",BUILD,OUT/"build")
    if args.stage in ("all","fields"):
        keys=list(items)
        with ThreadPoolExecutor(args.workers) as executor:
            list(executor.map(lambda ids: fields(ids,items),[keys[i::args.workers] for i in range(args.workers)]))
    if args.stage in ("all","native"):
        results=native_jobs(items,args.threads)
        data=summarize(items,results)
        write(OUT/"summary.json",data)
        print(json.dumps(data["rows"],indent=2))


if __name__=="__main__":
    main()
