"""Audit the archived predictions and test numerical accuracy separately from agreement with data."""
import argparse
import json
import math
from pathlib import Path
import statistics
from . import run


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


def near(x,y,tol):
    return math.isfinite(x) and math.isfinite(y) and abs(x/y-1) <= tol


def audit(s):
    for p,value in s["source_sha256"].items():
        ensure(run.sha(run.ROOT/p)==value,"Source changed since the run: "+p)
    ensure(s["openlb_vendor"]["original_files_checked"]==2070, "Unverified OpenLB source distribution")
    f,n=s["finite_volume"],s["openlb"]
    plan=run.plan()
    ensure(set(f)==set(plan), "Missing or unexpected finite-volume cases")
    for name,d in plan.items():
        x=f[name]
        ensure(x["inputs"]==d["case"] and x["mode"]==d["mode"] and x["re_radius"]==d["re"]
               and x["diffusivity_radius_units"]==d["kappa"] and x["outer_radius"]==d["outer"]
               and x["inverse_slip_length"]==d["friction"]
               and x["flow_cells"]+x["scalar_cells"]==d["grids"], "Case parameter mismatch: "+name)
        ensure(x["relative_oxygen_budget_error"]<1.e-8 and x["flow_residual"]<3.01e-8,
               "Failed conservation or steady flow: "+name)
        lo,hi=x["concentration_bounds"]
        ensure(-1.e-8<=lo<=hi<=1+1.e-8, "Unphysical oxygen field: "+name)
    for name,values in n.items():
        for tag,x in values.items():
            ensure(len(x["escaped_counts"])==x["replicas"]==24,"Missing independent replicas")
            g=x["gap_radii"]
            sh=[2*(1+g)/g*e/x["paths_per_replica"] for e in x["escaped_counts"]]
            ensure(all(0<e<x["paths_per_replica"] for e in x["escaped_counts"])
                   and near(statistics.mean(sh),x["sh_d"],1.e-12)
                   and near(2.068657610*statistics.stdev(sh)/math.sqrt(24),x["mc_95_halfwidth_sh"],1.e-12),
                   "Inconsistent particle counts: "+name+"/"+tag)
    errflow=f["creeping_fine"]["creeping_q_max_error"]
    ensure(errflow<.001 and errflow<f["creeping_coarse"]["creeping_q_max_error"]/3,
           "Stokes flow did not approach the exact solution")
    exact=2/(1-1/f["diffusion"]["outer_radius"])
    ctrl=n["diffusion"]["exact_shell"]
    ensure(near(f["diffusion"]["finite_volume_sherwood_d"],exact,1e-8)
           and abs(ctrl["sh_d"]-exact)<2*ctrl["mc_95_halfwidth_sh"],"Failed spherical diffusion control")
    potential=2*math.sqrt(f["potential"]["inputs"]["pe_d"]/math.pi)
    ensure(near(n["potential"]["potential_control"]["sh_d"],potential,.025) and
           near(f["potential"]["finite_volume_sherwood_d"],potential,.015),"Failed high-Péclet potential-flow limit")
    ensure(len(s["rows"])==2,"Missing column predictions")
    errors=[]
    for tag,row,obs in zip(("low","high"),s["rows"],run.measured(),strict=True):
        fine=f[tag+"_fine"]
        p=n[tag+"_fine"]["primary"]
        expected=p["sh_d"]*row["D_m2_s"]/row["diameter_m"]*row["area_per_liquid_volume_m_inv"]
        ensure(near(expected,row["predicted_kLa_per_s"],1.e-12) and near(obs,row["measured_kLa_per_s"],1.e-12),
               "Inconsistent prediction or comparison")
        ensure(near(p["sh_d"],fine["finite_volume_sherwood_d"],.025), "Transport discretizations disagree")
        ensure(all(near(x["sh_d"],p["sh_d"],.04) for x in n[tag+"_fine"].values()),"Step or surface recovery changed flux")
        c,m,ff=[f[tag+"_"+key]["kLa_per_s"] for key in ("coarse","middle","fine")]
        ensure(abs(ff-m)<abs(m-c) and near(m,ff,.02) and near(f[tag+"_outer"]["kLa_per_s"],m,.02),
               "Grid or domain sensitivity exceeds tolerance")
        errors.append(100*(expected/obs-1.))
    hist=s["high_histogram_sensitivity"]
    ensure([r["baseline_pixel"] for r in hist]==[384,385,386],"Missing histogram sensitivity")
    for r in hist:
        actual=run.size_average(n,f,r["baseline_pixel"])
        ensure(actual==r and near(sum(r["area_weights"]),1.,1.e-12) and
               near(r["area_weighted_kL_m_s"],r["finite_volume_area_weighted_kL_m_s"],.025),
               "Inconsistent size-distribution transport")
    return dict(prediction_errors_percent=errors, fine_stokes_streamfunction_error=errflow,
                exact_diffusion_sherwood=exact, potential_flow_limit_sherwood=potential)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary",nargs="?",type=Path,default=run.HERE/"reference/summary.json")
    print(json.dumps(audit(json.loads(parser.parse_args().summary.read_text())),indent=2))


if __name__=="__main__":
    main()
