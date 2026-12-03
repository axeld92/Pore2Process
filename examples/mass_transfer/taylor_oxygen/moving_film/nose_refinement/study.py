"""Publish or replay the local nose grid study from compact native velocity and phase data."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pore2process_demo.io import read_json, sha
from .. import carrier, kinematics, nose_strain, oxygen_ale, oxygen_study
from . import analysis, run, uniform

HERE = Path(__file__).resolve().parent
REFERENCE = HERE/"reference"


def source_hashes():
    root = HERE.parent.parent
    paths = [Path(module.__file__) for module in (run, analysis, uniform, kinematics, nose_strain, oxygen_ale, oxygen_study)]
    paths += [Path(__file__), HERE/"parent.cpp", HERE/"patch.cpp", carrier.ORIGINAL, Path(carrier.__file__),
              HERE.parent/"oxygen_check.py", root/"carrier_audit/extract.py",
              root/"bubble_patches/study.py", root/"bubble_patches/transport.py", HERE/"protocol.toml"]
    return {str(p.relative_to(root)): sha(p) for p in paths}


def patch_name(rec):
    bits = [f'n{rec["n"]}', f'r{rec["ratio"]}']
    if rec["width_cells"] != 4:
        bits.append(f'w{rec["width_cells"]}')
    if rec["wide"]:
        bits.append("wide")
    if rec["start_age"] < 1.6:
        bits.append("early")
    if rec["stride"] > 1:
        bits.append(f'stride{rec["stride"]}')
    return "_".join(bits)


def marker_check(source, scratch):
    cases = {}
    for marker in (.45, .55):
        cap = scratch/"marker.npz"
        analysis.export_cap(source, cap, level=marker)
        cases[str(marker)] = analysis.solve(cap)
    return cases


def cadence_check(source, scratch, subdivisions):
    cases = {}
    for count in (2, 4):
        if count <= subdivisions:
            cap = scratch/"cadence.npz"
            analysis.export_cap(source, cap, temporal_subdivision=count)
            cases[str(count)] = analysis.solve(cap)
    return cases


def inspect_native_planes(path, native, parent, source):
    nx, ny, _ = native["shape"]
    b, pb = np.asarray(native["bounds"]), np.asarray(parent["bounds"])
    i, j = np.indices((nx, ny))
    distance = np.minimum.reduce([i, j, nx-1-i, ny-1-j])
    u_scale = native["U0_m_s"]/native["actual_lattice_reference_speed"]
    maximum = 0.
    zones = {"outer_prescribed": distance == 0, "inner_prescribed": distance == 1, "evolved": distance >= 2}
    errors = {key: np.zeros(2) for key in zones}
    coarse_frames = {f["step"]: f for f in parent["frames"]}
    for frame in native["frames"]:
        fine = np.memmap(path/frame["file"], mode="r", dtype="<f8", shape=(nx, ny, 4, 4))
        interior = fine[2:-2, 2:-2, :, 1:]
        maximum = max(maximum, float(np.max(np.linalg.norm(interior, axis=-1)))*u_scale)
        if native["ratio"] != 1:
            continue
        old = coarse_frames[frame["parent_step"]]
        raw = np.memmap(source/old["file"], mode="r", dtype="<f8", shape=tuple(pb[1::2]-pb[::2]+1)+(43,))
        z = parent["n"]//2-1-pb[4]
        reference = raw[b[0]-pb[0]:b[1]-pb[0]+1, b[2]-pb[2]:b[3]-pb[2]+1, z:z+4, :5]
        phase_error = np.abs(fine[..., 0]-reference[..., 0])
        velocity_error = u_scale*np.linalg.norm(fine[..., 1:]-reference[..., 2:5], axis=-1)
        for key, mask in zones.items():
            errors[key] = np.maximum(errors[key], [phase_error[mask].max(), velocity_error[mask].max()])
    result = dict(max_evolved_speed_m_s=maximum)
    if native["ratio"] == 1:
        result["same_spacing_max_errors"] = {key: dict(phi=float(v[0]), speed_difference_m_s=float(v[1]))
                                             for key, v in errors.items()}
    return result


def measured_patch(path, destination, scratch, test_markers=False):
    native = read_json(path/"patch.json")
    n, r = native["n"], native["ratio"]
    substeps = native["substeps_per_parent_step"]
    if (substeps != r*r or native["native_source_sha256"] != sha(HERE/"patch.cpp")
            or not np.isclose(native["actual_lattice_reference_speed"], .36/(n*r))):
        raise ValueError("The native patch does not use the verified diffusive scaling")
    name = patch_name(native)
    source = path.parent/native["source"]
    parent = read_json(source/"parent.json")
    if sha(source/"parent.json") != native["parent_sha256"] or parent["n"] != n:
        raise ValueError("Native coarse and fine grid observations do not belong to the same run")
    snapshots = native["frames"]
    parent_frames = {f["step"]: f for f in parent["frames"]}
    for f in snapshots:
        old = parent_frames[f["parent_step"]]
        if (f["step"] != substeps*f["parent_step"] or f["t_star"] != old["t_star"]
                or f["centroid_lu"] != old["centroid_lu"]):
            raise ValueError("Refined and parent observations occur at different physical times")
    diagnostics = np.loadtxt(path/"observations.txt")
    if (diagnostics.shape != (len(snapshots), 4) or not np.isfinite(diagnostics).all()
            or not np.array_equal(diagnostics[:, 0], [s["step"] for s in snapshots])):
        raise ValueError("Incomplete native four-plane observations")
    compact = destination/f"{name}.npz"
    cap = scratch/"cap.npz"
    analysis.export_cap(path, cap, compact_native=compact)
    row = dict(name=name, parent_n=n, ratio=r, dx_um=1e6*parent["H_m"]/(n*r),
               width_cells=native["width_cells"], phase_width_um=native["native_phase_width_um"],
               input=compact.name, input_sha256=sha(compact), native_source=path.name,
               patch_manifest_sha256=sha(path/"patch.json"), parent_manifest_sha256=native["parent_sha256"],
               parent_original_series_sha256=parent["original_series"], patch_binary_sha256=native["binary_sha256"],
               lattice_shape=native["shape"], fraction_of_full_refined_fluid_grid=float(np.prod(native["shape"])/(4*(n*r)**3)),
               bounds_parent_lu=native["bounds"], start_t_star=native["start_age"],
               substeps=substeps, boundary_stride=native["stride"], wide=native["wide"],
               observation_steps=[f["step"] for f in snapshots],
               observation_times_s=[f["t_star"]*parent["H_m"]/parent["U0_m_s"] for f in snapshots],
               native_slice_sha256=[f["sha256"] for f in snapshots],
               phase_on_observed_planes=[float(diagnostics[:,1].min()),float(diagnostics[:,2].max())],
               max_speed_on_planes_lu=float(diagnostics[:,3].max()), oxygen=analysis.measure(cap),
               **inspect_native_planes(path, native, parent, source))
    if test_markers:
        row["nearby_contours"] = marker_check(compact, scratch)
    subdivisions = native.get("observation_subdivisions", 1)
    if subdivisions > 1:
        row["higher_cadence"] = cadence_check(compact, scratch, subdivisions)
    return row


def background(n, scratch):
    path = HERE.parent/"reference"/f"kinematic_input_n{n}.npz"
    cap = scratch/"cap.npz"
    analysis.export_cap(path, cap)
    return dict(name=f"parent{n}", parent_n=n, ratio=1, dx_um=analysis.H*1e6/n,
                width_cells=4, phase_width_um=4*analysis.H*1e6/n,
                input=path.name, input_sha256=sha(path), oxygen=analysis.measure(cap))


def parent_record(directory):
    data = read_json(directory/"parent.json")
    n = data["n"]
    historical = read_json(carrier.NATIVE/f"reference/series_n{n}.json")
    history = np.genfromtxt(directory/"hydro.csv", delimiter=",", names=True)
    maximum = np.zeros(2)
    for old in historical["frames"]:
        row, = history[history["step"] == old["step"]]
        maximum = np.maximum(maximum, np.abs([row["centre_x"]-old["centre_x_lattice"],
                                              row["gas_volume"]-old["gas_volume"]]))
    for frame in data["frames"]:
        if sha(directory/frame["file"]) != frame["sha256"]:
            raise ValueError("A parent kinetic volume differs from its native observation")
    bounds = np.asarray(data["bounds"])
    shape = tuple(bounds[1::2]-bounds[::2]+1)+(43,)
    by_step = {f["step"]: f for f in data["frames"]}
    old_input = HERE.parent/"reference"/f"kinematic_input_n{n}.npz"
    field_errors = np.zeros(5)
    stations = 0
    with np.load(old_input) as old:
        ix = np.rint((old["x_H"]+old["centroid_x_H"][:, None])*n).astype(int)-bounds[0]
        iy = np.rint((old["y_H"]+.5)*n+.5).astype(int)-bounds[2]
        inside_y = (iy >= 0) & (iy < shape[1])
        z = n//2-1-bounds[4]
        old_moments = old["moments"]
        for i, step in enumerate(old["steps"]):
            raw = np.memmap(directory/by_step[step]["file"], dtype="<f8", mode="r", shape=shape)
            inside_x = (ix[i] >= 0) & (ix[i] < shape[0])
            planes = raw[ix[i, inside_x, None], iy[None, inside_y], z:z+4, :5]
            mid = .5*(planes[:, :, 1]+planes[:, :, 2])
            u0 = .36/n
            moments = np.stack([mid[..., 0], .5*(planes[:, :, 0, 0]+planes[:, :, 3, 0]),
                                mid[..., 2]/u0, mid[..., 3]/u0, (planes[:, :, 2, 4]-planes[:, :, 1, 4])/u0],
                               axis=-1)
            difference = np.abs(moments-old_moments[i][inside_x][:, inside_y])
            field_errors = np.maximum(field_errors, difference.max(axis=(0, 1)))
            stations += int(np.prod(difference.shape[:2]))
    if max(field_errors) > 1e-10 or not stations:
        raise ValueError("Parent phase or velocity differs from the historical meridian")
    return dict(n=n, run=directory.name, manifest_sha256=sha(directory/"parent.json"),
                original_series_sha256=historical["manifest_sha256"], binary_sha256=data["binary_sha256"],
                bounds=data["bounds"], steps=[f["step"] for f in data["frames"]],
                kinetic_sha256=[f["sha256"] for f in data["frames"]],
                original_meridian_input_sha256=sha(old_input), common_meridian_stations=stations,
                maximum_native_moment_difference=field_errors.tolist(),
                maximum_centroid_difference_lu=float(maximum[0]),
                maximum_gas_volume_difference_lu3=float(maximum[1]))


def comparisons(cases):
    by_name = {row["name"]: row for row in cases}
    def rates(case):
        return np.array([case["methods"][method]["nose_flux_mm_s"] for method in ("continuity", "normal")])
    def percent(new, old):
        return (100*(rates(new)/rates(old)-1)).tolist()
    out = {}
    for row in cases:
        if "patch_manifest_sha256" not in row:
            continue
        value = row["oxygen"]["baseline"]
        name = row["name"]
        n, ratio = row["parent_n"], row["ratio"]
        delta = {key: percent(row["oxygen"][key], value) for key in
                 ("finer_oxygen", "fixed_parent_taper", "shorter_cap", "half_cadence")}
        if ratio == 1:
            parent = by_name[f"parent{n}"]["oxygen"]
            delta["same_spacing_vs_full_channel"] = percent(value, parent["baseline"])
            delta["max_tip_difference_from_full_channel_um"] = float(1e6*analysis.H*np.max(
                np.abs(np.asarray(row["oxygen"]["relative_tip_H"])-parent["relative_tip_H"])))
        nominal = f"n{n}_r{ratio}"
        if name != nominal and nominal in by_name:
            delta["vs_nominal_patch"] = percent(value, by_name[nominal]["oxygen"]["baseline"])
            delta["gap_change_percentage_points"] = value["gap_percent"]-by_name[nominal]["oxygen"]["baseline"]["gap_percent"]
        if name == nominal:
            previous = [p for p in cases if p["ratio"] < ratio and p["name"] == f'n{n}_r{p["ratio"]}']
            if previous:
                coarser = max(previous, key=lambda p: p["ratio"])
                delta["coarser_case"] = coarser["name"]
                delta["vs_previous_local_spacing"] = percent(value, coarser["oxygen"]["baseline"])
        out[name] = delta
    return out


def publish(directories, destination):
    destination.mkdir(parents=True, exist_ok=True)
    records = [read_json(p/"patch.json") for p in directories]
    names = [patch_name(r) for r in records]
    if len(names) != len(set(names)):
        raise ValueError("Choose one completed native run per case")
    nominal = [r for r in records if patch_name(r) == f'n{r["n"]}_r{r["ratio"]}']
    finest = {n: max(r["ratio"] for r in nominal if r["n"] == n) for n in {r["n"] for r in nominal}}
    with TemporaryDirectory() as tmp:
        cases = []
        for n in sorted({r["n"] for r in records}):
            cases.append(background(n, Path(tmp)))
        for path, native in zip(directories, records, strict=True):
            test_markers = patch_name(native) == f'n{native["n"]}_r{finest.get(native["n"])}'
            cases.append(measured_patch(path, destination, Path(tmp), test_markers))
            print("Measured", cases[-1]["name"], flush=True)
    parents = sorted({p.parent/r["source"] for p, r in zip(directories, records, strict=True)})
    record = dict(source_sha256=source_hashes(), openlb_release="1.9r0", vendor=run.verify_vendor(),
                  carrier_time_window=list(kinematics.WINDOW),
                  averaging_window_s=[oxygen_study.T1, oxygen_study.T2], meridian_length_um=80.,
                  diffusivity_m2_s=oxygen_study.D, native_uniform_acceleration=uniform.check(),
                  parents=[parent_record(p) for p in parents], cases=cases,
                  rate_changes_percent_continuity_then_normal=comparisons(cases))
    run.write_manifest(destination/"summary.json", record)


def check(directory, selected=None):
    record = read_json(directory/"summary.json")
    if record["source_sha256"] != source_hashes():
        raise ValueError("A published model or extraction source has changed")
    if record["vendor"] != read_json(carrier.NATIVE/"reference/build.json")["vendor"]:
        raise ValueError("The local solver and the original carrier use different OpenLB releases")
    if not nose_strain.matches_record(comparisons(record["cases"]), record["rate_changes_percent_continuity_then_normal"]):
        raise ValueError("Published refinement differences do not recover from the two rates")
    if selected and selected not in {row["name"] for row in record["cases"]}:
        raise ValueError(f"Unknown case {selected}")
    with TemporaryDirectory() as tmp:
        for row in record["cases"]:
            if selected and row["name"] != selected:
                continue
            original = "patch_manifest_sha256" not in row
            path = (HERE.parent/"reference" if original else directory)/row["input"]
            if sha(path) != row["input_sha256"]:
                raise ValueError(f'Native input differs for {row["name"]}')
            if not original:
                native = read_json(carrier.NATIVE/f'reference/series_n{row["parent_n"]}.json')
                if native["manifest_sha256"] != row["parent_original_series_sha256"]:
                    raise ValueError("Historical parent reference differs")
            cap = Path(tmp)/"cap.npz"
            analysis.export_cap(path, cap)
            values = analysis.measure(cap)
            if not nose_strain.matches_record(values, row["oxygen"]):
                raise ValueError(f'Local uptake replay differs for {row["name"]}')
            if "nearby_contours" in row and not nose_strain.matches_record(
                    marker_check(path, Path(tmp)), row["nearby_contours"]):
                raise ValueError(f'Contour sensitivity differs for {row["name"]}')
            if "higher_cadence" in row and not nose_strain.matches_record(
                    cadence_check(path, Path(tmp), max(map(int, row["higher_cadence"]))), row["higher_cadence"]):
                raise ValueError(f'Temporal sensitivity differs for {row["name"]}')
            print(f'{row["name"]}: {values["baseline"]["gap_percent"]:.3f}% gap', flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish", type=Path, nargs="+", metavar="PATCH", help="Measure these native run directories")
    parser.add_argument("--directory", type=Path, default=REFERENCE, help="Location of the compact result and native inputs")
    parser.add_argument("--case", help="Replay one published case")
    args = parser.parse_args()
    if args.publish:
        publish(args.publish, args.directory)
    else:
        check(args.directory, args.case)
