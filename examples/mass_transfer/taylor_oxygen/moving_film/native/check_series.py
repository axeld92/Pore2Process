"""Audit time-resolved native carrier observations, with continuity against the N40 frozen field."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT
from ..carrier import AGES, ORIGINAL, WIDTH, REF_SPEED, sources
from ..wall import velocity_diagnostics

NATIVE = Path(__file__).resolve().parent
FROZEN = NATIVE.parents[1]/"carrier_audit/reference/audit.json"
OLD_RUNS = ROOT/"results/mass_transfer/taylor_oxygen/runs"


def check_run(folder):
    manifest = json.loads((folder/"series.json").read_text())
    n = manifest["n"]
    dt_star = .36/n**2
    steps = np.rint(AGES/dt_star).astype(int)
    frames = manifest["frames"]
    if list(steps) != [f["step"] for f in frames] or manifest["observed_steps"] != list(steps):
        raise ValueError("Unexpected native sampling schedule")
    if (manifest["carrier_header_sha256"] != sha(ORIGINAL) or manifest["H_m"] != WIDTH or
            manifest["U0_m_s"] != REF_SPEED or manifest["width_cells"] != 4):
        raise ValueError("Unmatched geometry, model source or physical scale")
    if sha(folder/"hydro.csv") != manifest["history_sha256"]:
        raise ValueError("Native history checksum differs")
    history = np.genfromtxt(folder/"hydro.csv",names=True,delimiter=",")
    if not np.all(np.diff(history["step"])>0) or history["step"][0]!=0 or history["step"][-1]!=steps[-1]:
        raise ValueError("Incomplete from-rest carrier history")
    time_star = history["step"]*dt_star
    unwrapped = np.unwrap(history["centre_x"] * (2*np.pi/(4*n)))*(4/(2*np.pi))
    symmetry_phi = []
    symmetry_u = []
    central = None
    for step, frame in zip(steps,frames):
        path = folder/frame["filename"]
        if sha(path) != frame["sha256"]:
            raise ValueError(f"Native slice changed at step {step}")
        slab = np.fromfile(path,dtype="<f8").reshape(4*n,n,4,4)
        if not np.isfinite(slab).all():
            raise ValueError("Nonfinite native centre-plane field")
        row, = history[history["step"]==step]
        if not (frame["centre_x_lattice"]==row["centre_x"] and frame["gas_volume"]==row["gas_volume"]):
            raise ValueError("Slice and carrier history use different frames")
        if not np.isclose(frame["t_s"], step*dt_star*WIDTH/REF_SPEED, rtol=1e-12,atol=0):
            raise ValueError("Inconsistent native physical time")
        reflected = slab[:,:,::-1].copy()
        reflected[...,3] *= -1
        delta = slab - reflected
        symmetry_phi.append(np.max(np.abs(delta[...,0])))
        symmetry_u.append(np.max(np.linalg.norm(delta[...,1:],axis=-1))/(.36/n))
        if step==round(2/dt_star):
            central = slab.copy()
    use = (time_star>=1.75) & (time_star<=2.15)
    if use.sum()<5:
        raise ValueError("Insufficient resolved late-time trajectory")
    speed = np.polyfit(time_star[use],unwrapped[use],1)[0]
    late_intervals = ((1.75,1.95),(1.95,2.15))
    late_speeds = []
    for lo,hi in late_intervals:
        inside = (time_star>=lo) & (time_star<=hi)
        late_speeds.append(float(np.polyfit(time_star[inside],unwrapped[inside],1)[0]))
    initial_gas = history["gas_volume"][0]
    drift = float(np.max(np.abs(history["gas_volume"]/initial_gas-1)))
    if drift > .01 or history["max_speed"].max() >= .25:
        raise ValueError("Gas-volume or lattice-speed criterion failed")
    out = dict(n=n, source_run=folder.name, binary_sha256=manifest["binary_sha256"],
               observed_header_sha256=manifest["observed_header_sha256"],manifest_sha256=sha(folder/"series.json"),
               history_sha256=manifest["history_sha256"],thread_count=manifest["thread_count"],
               final_step=int(steps[-1]),wall_seconds=manifest["wall_seconds"],n_frames=len(frames),
               frames=frames,late_ub_U0=float(speed),late_fit_intervals_t_star=late_intervals,
               late_interval_ub_U0=late_speeds,
               late_speed_relative_change=late_speeds[1]/late_speeds[0]-1.,
               max_gas_volume_relative_drift=drift,peak_lattice_speed=float(history["max_speed"].max()),
               max_reflection_asymmetry_phi=float(max(symmetry_phi)),
               max_reflection_asymmetry_velocity_U0=float(max(symmetry_u)))
    return out, central


def frozen_comparison(n, run, slab, original_directory=None):
    frozen = next(r for r in json.loads(FROZEN.read_text())["profiles"] if r["n"]==n)
    retained = json.loads((NATIVE/"reference/frozen_slice_n40.json").read_text())
    if (retained["source_hydro_sha256"] != frozen["hydrodynamics_sha256"] or
            retained["source_history_sha256"] != frozen["hydro_history_sha256"]):
        raise ValueError("Archived plane checksum differs from its frozen-flow source record")
    directory = original_directory or OLD_RUNS/frozen["source_run"]
    if (directory/f"bubble_n{n}_g1_w4").exists():
        directory = directory/f"bubble_n{n}_g1_w4"
    point = next(f for f in run["frames"] if f["step"]==frozen["final_step"])
    exact = sha256(slab.tobytes(order="C")).hexdigest() == retained["slice_sha256"]
    comparison = dict(frozen_raw_sha256=frozen["hydrodynamics_sha256"],
                      frozen_native_binary_sha256=frozen["binary_sha256"], step=point["step"],
                      archived_planes_sha256=retained["slice_sha256"],archived_planes_match=exact,
                      centroid_error_H=float(abs(point["centre_x_lattice"]-retained["centre_x_lattice"])/n),
                      relative_gas_volume_difference=float(abs(point["gas_volume"]/retained["gas_volume"]-1)))
    if not (directory/"hydro.bin").exists() and original_directory is None:
        # Equal SHA256 proves byte equality on source-only reproductions.
        # A difference can still be quantified against a freshly supplied run.
        comparison["basis"]="archived native-plane digest"
        if exact:
            comparison.update(max_abs_phi=0.,rms_phi=0.,max_velocity_error_U0=0.,rms_velocity_error_U0=0.)
        return comparison
    is_archived = sha(directory/"hydro.bin")==frozen["hydrodynamics_sha256"] and sha(directory/"hydro.csv")==frozen["hydro_history_sha256"]
    if not is_archived:
        if original_directory is None:
            raise ValueError("Original cached frozen reference changed")
        metadata=json.loads((directory/"command.json").read_text())
        if metadata["native_args"]!=["hydro",40,1,8889,111,4] or metadata["model_sources"]["carrier.h"]!=sha(ORIGINAL):
            raise ValueError("Requested new frozen carrier differs in discretization or source")
    original = np.fromfile(directory/"hydro.bin",dtype="<f8").reshape(4*n,n,n,4)
    original = original[:,:,n//2-2:n//2+2,:]
    diff = slab-original
    hist = np.genfromtxt(directory/"hydro.csv",names=True,delimiter=",")[-1]
    comparison.update(basis="original archived field" if is_archived else "locally regenerated matched frozen field",
                compared_field_sha256=sha(directory/"hydro.bin"),max_abs_phi=float(np.max(np.abs(diff[...,0]))),
                rms_phi=float(np.sqrt(np.mean(diff[...,0]**2))),
                max_velocity_error_U0=float(np.max(np.linalg.norm(diff[...,1:],axis=-1))/(.36/n)),
                rms_velocity_error_U0=float(np.sqrt(np.mean(np.sum(diff[...,1:]**2,axis=-1)))/(.36/n)),
                centroid_error_H=float(abs(point["centre_x_lattice"]-hist["centre_x"])/n),
                relative_gas_volume_difference=float(abs(point["gas_volume"]/hist["gas_volume"]-1)))
    return comparison


def check_saved_width(directory):
    """Repeat the mid-body measurements from the six archived native nodes."""
    result = json.loads((directory/"width_n40_w2p5.json").read_text())
    frozen = json.loads((directory/"frozen_slice_n40.json").read_text())
    n = result["n"]
    if (n != 40 or result["final_step"] != 8889 or result["width_cells"] != 2.5 or
            result["source_binary_sha256"] != frozen["source_binary_sha256"] or
            result["carrier_header_sha256"] != sha(ORIGINAL) or
            result["gas_volume_drift"] > .01 or result["late_speed_relative_change"] > .05):
        raise ValueError("Unmatched phase-width control")
    if not np.isclose(result["nominal_width_um"]*1e-6, 4*WIDTH/64, rtol=1e-12, atol=0):
        raise ValueError("Width control and N64 baseline have different physical widths")
    profile = result["mid_body_native_lower_six"]
    y = np.array(profile["y_m"])
    if y.shape != (6,) or not np.allclose(y, (np.arange(6)+.5)*WIDTH/n, rtol=1e-12, atol=0):
        raise ValueError("Retained lower-wall centres differ from N40 native coordinates")
    observed = velocity_diagnostics(y, np.array([profile["phi"]]), np.array([profile["ux_lab_m_s"]]))
    for key, measured in observed.items():
        saved = result["mid_body_wall_flow"][key]
        target = np.nan if saved is None else saved
        if not np.isclose(measured.item(), target, rtol=1e-12, atol=0, equal_nan=True):
            raise ValueError(f"Width-control wall measurement differs for {key}")
    return dict(n=n, width_cells=result["width_cells"], mid_body_gap_um=observed["gap_um"].item())


def check_tilted_cylinder():
    """Exercise both signed normal-slope stencils with an analytic three-dimensional field."""
    from .reflection import local_surface

    n = 32
    centre = 2*n
    x = ((np.arange(4*n)-centre)/n)[:,None,None]
    y = ((np.arange(n)+.5)/n-.5)[None,:,None]
    z = np.array([-1.5,-.5,.5,1.5])[None,None,:]/n
    manifest = dict(n=n,U0_m_s=.5,lattice_reference_speed=.36/n)
    raw = np.zeros((4*n,n,4,4))
    raw[...,0] = .5+x*x+y*y-.4**2+.031*z
    raw[...,3] = .127*manifest["lattice_reference_speed"]/manifest["U0_m_s"]
    result = local_surface(raw,dict(centre_x_lattice=centre),manifest)
    exact = .031/(2*np.hypot(result["x_H"],result["y_H"]))
    for key in ("beta","beta_four_planes"):
        if not np.allclose(result[key],exact,rtol=2e-12,atol=0):
            raise ValueError(f"Manufactured signed surface gradient failed for {key}")
    for key in ("uz_liquid_m_s","uz_all_donors_m_s"):
        if not np.allclose(result[key],.127,rtol=2e-13,atol=0):
            raise ValueError(f"Manufactured laboratory spanwise velocity failed for {key}")


def check_saved():
    check_tilted_cylinder()
    directory = NATIVE/"reference"
    build = json.loads((directory/"build.json").read_text())
    if build["source_sha256"] != sources():
        raise ValueError("The observed carrier source differs from the saved build")
    benchmark = json.loads((directory/"openmp_benchmark.json").read_text())
    tests = benchmark["runs"]
    if ([r["threads"] for r in tests]!=[1,4,8] or len({r["frame_sha256"] for r in tests})!=1 or
            len({r["history_sha256"] for r in tests})!=1 or benchmark["build_sha256"]!=build["binary_sha256"]):
        raise ValueError("OpenMP benchmark runs did not agree")
    summaries=[]
    for n in (40,64,88):
        result=json.loads((directory/f"series_n{n}.json").read_text())
        if (result["binary_sha256"]!=build["binary_sha256"] or
                result["observed_header_sha256"]!=build["observed_header_sha256"] or result["n"] != n):
            raise ValueError("Saved simulation build or resolution differs")
        frames = result["frames"]
        dt_star = .36/n**2
        if len(frames)!=len(AGES) or any(
                frame["step"]!=round(age/dt_star) or
                not np.isclose(frame["t_s"],frame["step"]*dt_star*WIDTH/REF_SPEED,rtol=1e-12,atol=0)
                for frame,age in zip(frames,AGES)):
            raise ValueError(f"Saved timing differs at N={n}")
        if (result["max_gas_volume_relative_drift"]>.01 or
                result["peak_lattice_speed"]>.25 or result["final_step"]!=frames[-1]["step"]):
            raise ValueError("Saved native run exceeds its basic flow checks")
        if n==40 and not result["frozen_t2_comparison"]["archived_planes_match"]:
            raise ValueError("Time-two carrier continuity check failed")
        reflection=json.loads((directory/f"reflection_n{n}.json").read_text())
        if (reflection["n"]!=n or reflection["native_series_sha256"]!=result["manifest_sha256"] or
                reflection["dose_window_t_star"]!=[1.875,2.125] or
                set(reflection["surface_dose_regions"])!={"nose","wall_film"}):
            raise ValueError("Reflection data do not belong to this native series and exposure")
        maximum=reflection["all_frame_global_maxima"]
        if not np.isclose(maximum["absolute_phase_difference"]["value"],result["max_reflection_asymmetry_phi"]):
            raise ValueError("Global phase reflection check differs from the series audit")
        if not np.isclose(maximum["velocity_difference_m_s"]["value"],result["max_reflection_asymmetry_velocity_U0"]*REF_SPEED):
            raise ValueError("Global velocity reflection check differs from the series audit")
        summaries.append({"n":n,"frames":len(frames),"volume_drift":result["max_gas_volume_relative_drift"]})
    return dict(moving_series=summaries, matched_width=check_saved_width(directory))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path,nargs="?",help="Raw run directory. Omit to check the published native evidence.")
    p.add_argument("--output",type=Path)
    p.add_argument("--frozen-path",type=Path,help="Optional original N40 flow run for time-two continuity")
    a=p.parse_args()
    if a.run is None:
        print(json.dumps(check_saved(),indent=2))
        return
    out, centre = check_run(a.run)
    if out["n"]==40:
        out["frozen_t2_comparison"] = frozen_comparison(40,out,centre,a.frozen_path)
    if a.output:
        write_json(a.output,out)
    print(json.dumps({k:v for k,v in out.items() if k!="frames"},indent=2))


if __name__=="__main__":
    main()
