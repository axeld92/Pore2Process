"""Measure normal deformation at the Taylor-bubble nose directly from the native velocities."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..carrier_audit.extract import interpolate, load_carrier, quadrant_contour
from .kinematics import collect, mean_time, save_arrays

HERE = Path(__file__).resolve().parent
REF = HERE / "reference"
PROTOCOL = tomllib.loads((HERE / "protocol.toml").read_text())
S = np.linspace(*PROTOCOL["nose_arclength_over_width"], 65)
DEPTHS_UM = np.array([0., .8, 2.5, 5., 10., 15., 20., 25., 30., 40., 50.])
WIDTH_FILE = "nose_width_n40_w2p5.npz"
RECORD = REF / "nose_strain.json"


def cap_geometry(x, y, phi, n, marker, s):
    path, xc, yc = quadrant_contour(x, y, phi + (.5 - marker))
    if s[0] != 0 or s[-1] > path[-1]:
        raise ValueError("The nose stations must lie on the measured front arc")
    xy = np.column_stack([np.interp(s, path, v) for v in (xc, yc)])
    gradient = np.stack(np.gradient(phi, 1/n, edge_order=2), axis=-1)
    normal = interpolate(x, y, gradient, *xy.T)
    lengths = np.linalg.norm(normal, axis=1, keepdims=True)
    if np.any(lengths <= 1e-8):
        raise ValueError("Indeterminate surface normal")
    normal /= lengths
    normal[0] = (1., 0.)  # The axial line through the centre of the square channel.
    return xy, normal


def native_sample(x, y, moments, points):
    """Unmasked interpolation and a conservative lower bound on donor liquid fraction."""
    qx, qy = points[..., 0], points[..., 1]
    if qx.min() < x[0] or qx.max() > x[-1] or qy.min() < y[0] or qy.max() > y[-1]:
        raise ValueError("A strain stencil extends outside the retained native planes")
    i = np.clip(np.searchsorted(x, qx) - 1, 0, len(x)-2)
    j = np.clip(np.searchsorted(y, qy) - 1, 0, len(y)-2)
    support = np.minimum.reduce([moments[i+di, j+dj, 0] for di, dj in ((0, 0), (0, 1), (1, 0), (1, 1))])
    return interpolate(x, y, moments, qx, qy), support


def strain_field(x, y, moments, xy, normal, n, width, speed, depths_um, span_cells):
    """Centred directional differences of lab velocity, positive in normal compression."""
    if span_cells <= 0 or not np.allclose(np.linalg.norm(normal, axis=1), 1, atol=1e-12):
        raise ValueError("Positive stencil span and unit normals are required")
    offset = depths_um * 1e-6 / width
    points = xy[:, None, :] + offset[None, :, None]*normal[:, None, :]
    tangent = np.column_stack((normal[:, 1], -normal[:, 0]))
    centre, support = native_sample(x, y, moments, points)
    span = span_cells/n
    slopes = []
    for direction in (normal, tangent):
        vector = direction[:, None, :]
        plus, p_phi = native_sample(x, y, moments, points + .5*span*vector)
        minus, m_phi = native_sample(x, y, moments, points - .5*span*vector)
        slopes.append(np.sum((plus[..., 2:4]-minus[..., 2:4])*vector, axis=-1)*speed/(span*width))
        support = np.minimum(support, np.minimum(p_phi, m_phi))
    # Moment 4 is the difference in u_z/U0 across the two planes at z = ±h/2.
    transverse = slopes[1] + centre[..., 4]*speed*n/width
    return -slopes[0], transverse, support


def time_weights(times, window):
    # Integrating the nodal basis clips the trapezoidal rule to both physical endpoints.
    return np.array([mean_time(times, basis, window) for basis in np.eye(len(times))])


def profiles(x, y, moments, normal_positions, n, width, speed, s, span_cells, weights):
    observations = [strain_field(xx, y, frame, xy, normal, n, width, speed, DEPTHS_UM, span_cells)
                    for xx, frame, (xy, normal) in zip(x, moments, normal_positions)]
    direct, transverse, support = np.moveaxis(np.asarray(observations), 1, 0)

    def average(field):
        return weights @ (np.trapezoid(field, s, axis=1)/(s[-1]-s[0]))

    result = dict(normal_compression_s_inv=average(direct),
                  transverse_estimate_s_inv=average(transverse),
                  rms_divergence_residual_s_inv=np.sqrt(average((transverse - direct)**2)),
                  both_expand_fraction=average(((direct < 0) & (transverse < 0)).astype(float)),
                  minimum_midplane_donor_phi=support[weights > 0].min(axis=(0, 1)))
    return {key: values.tolist() for key, values in result.items()}


def axial_pair(x, y, frame, tip_x, width, speed, threshold):
    """Two adjacent native axial stations, each centred over four transverse nodes."""
    j = np.searchsorted(y, 0.)
    band = frame[:, j-1:j+1]
    h = x[1]-x[0]
    if not np.allclose(y[j-1:j+1], [-h/2, h/2]):
        raise ValueError("The four central native cells must straddle the duct axis")
    liquid = (x > tip_x) & (np.min(band[..., 0], axis=1) >= threshold)
    pairs = np.flatnonzero(liquid[:-1] & liquid[1:])
    if len(pairs) == 0:
        raise ValueError("Two adjacent native liquid stations are required ahead of the tip")
    i = pairs[0]
    pair = band[i:i+2]
    ux = pair[..., 2].mean(axis=1)*speed
    transverse = (pair[:, 1, 3] - pair[:, 0, 3] + pair[..., 4].mean(axis=1)).mean()*speed/(h*width)
    return dict(depths_um=((x[i:i+2]-tip_x)*width*1e6).tolist(), ux_lab_m_s=ux.tolist(),
                minimum_midplane_phi=float(pair[..., 0].min()),
                normal_compression_s_inv=float(-np.diff(ux)[0]/(h*width)), transverse_estimate_s_inv=float(transverse))


def native_case(n, raw_runs=None):
    source = REF / f"kinematic_input_n{n}.npz"
    native = read_json(HERE / f"native/reference/series_n{n}.json")
    identity = read_json(REF / f"kinematics_n{n}.json")
    digest = sha(source)
    with np.load(source) as data:
        x, y, m, t = (data[key] for key in ("x_H", "y_H", "moments", "t_star"))
        width, speed = float(data["H_m"]), float(data["U0_m_s"])
        if not (digest == identity["compact_source_sha256"]
                and str(data["series_sha256"]) == native["manifest_sha256"]
                and list(data["snapshot_sha256"]) == [f["sha256"] for f in native["frames"]]
                and n == int(data["n"]) == native["n"]
                and width == PROTOCOL["channel_width_m"] and speed == PROTOCOL["reference_velocity_m_s"]):
            raise ValueError(f"Native field provenance or scale differs at N={n}")
    if raw_runs is not None:
        with TemporaryDirectory() as scratch:
            if sha(collect(raw_runs / native["source_run"], Path(scratch))) != digest:
                raise ValueError(f"Raw OpenLB planes differ from the retained moments at N={n}")
    window = PROTOCOL["absorption_carrier_age_range"][0] + np.asarray(PROTOCOL["flux_oxygen_age_s"])*speed/width
    weights = time_weights(t, window)
    nominal = [cap_geometry(xx, y, frame[..., 0], n, .5, S) for xx, frame in zip(x, m)]
    comparisons = {"nominal": profiles(x, y, m, nominal, n, width, speed, S, 1., weights)}
    if n == max(PROTOCOL["flow_cells_across_channel"]):
        for marker in (.45, .55):
            geometry = [cap_geometry(xx, y, frame[..., 0], n, marker, S) for xx, frame in zip(x, m)]
            comparisons[f"marker_{marker}"] = profiles(x, y, m, geometry, n, width, speed, S, 1., weights)
        comparisons["two_cell_span"] = profiles(x, y, m, nominal, n, width, speed, S, 2., weights)
        comparisons["alternate_frames"] = profiles(x[::2], y, m[::2], nominal[::2], n, width, speed, S, 1.,
                                                    time_weights(t[::2], window))
    central = int(np.argmin(abs(t-2)))
    at_two = profiles(x[central:central+1], y, m[central:central+1], nominal[central:central+1],
                      n, width, speed, S, 1., np.ones(1))
    pairs = {}
    for threshold in (.9, .99):
        samples = [axial_pair(xx, y, frame, xy[0, 0], width, speed, threshold)
                   for xx, frame, (xy, _) in zip(x, m, nominal)]
        metrics = {}
        for key in ("normal_compression_s_inv", "transverse_estimate_s_inv"):
            rates = np.array([sample[key] for sample in samples])
            metrics[key] = dict(mean=float(weights@rates), minimum=float(rates[weights > 0].min()),
                                maximum=float(rates[weights > 0].max()))
        pairs[str(threshold)] = dict(nearest_age_two=samples[central], interval=metrics)
    return dict(n=n, dx_um=width*1e6/n, nominal_phase_width_um=PROTOCOL["phase_interface_width_cells"]*width*1e6/n,
                source_sha256=digest,
                native_series_sha256=native["manifest_sha256"], flux_window_t_star=window.tolist(),
                nearest_age_two=float(t[central]), profiles=comparisons, age_two_profile=at_two, axial_pairs=pairs)


def export_width_input(raw_runs, destination):
    """Retain the same five native moments for the existing terminal width control."""
    control = read_json(HERE / "native/reference/width_n40_w2p5.json")
    n = control["n"]
    field, x, y, info = load_carrier(raw_runs / control["source_run"], n, control)
    axial = slice(2*n-int(np.ceil(.25*n)), 2*n+int(np.ceil(1.5*n))+1)
    lateral = slice(0, n//2+max(4, int(np.ceil(.12*n))))
    planes = field[axial, lateral, n//2-2:n//2+2]
    mid = .5*(planes[:, :, 1] + planes[:, :, 2])
    moments = np.stack([mid[..., 0], .5*(planes[:, :, 0, 0]+planes[:, :, 3, 0]),
                        mid[..., 1]+info["ub_U0"], mid[..., 2], planes[:, :, 2, 3]-planes[:, :, 1, 3]], axis=-1)
    save_arrays(destination, x_H=x[axial], y_H=y[lateral], moments=moments, n=n, step=info["final_step"],
                width_cells=control["width_cells"], field_sha256=info["hydrodynamics_sha256"],
                history_sha256=info["hydro_history_sha256"])


def width_case(raw_runs):
    path = REF / WIDTH_FILE
    identity = read_json(HERE / "native/reference/width_n40_w2p5.json")
    if raw_runs is not None:
        with TemporaryDirectory() as scratch:
            fresh = Path(scratch) / WIDTH_FILE
            export_width_input(raw_runs, fresh)
            if sha(fresh) != sha(path):
                raise ValueError("The terminal width-control planes differ from the retained input")
    with np.load(path) as data:
        x, y, moments = (data[key] for key in ("x_H", "y_H", "moments"))
        n = int(data["n"])
        if not (n == identity["n"] and float(data["width_cells"]) == identity["width_cells"]
                and int(data["step"]) == identity["final_step"] and str(data["field_sha256"]) == identity["hydrodynamics_sha256"]
                and str(data["history_sha256"]) == identity["hydro_history_sha256"]):
            raise ValueError("The matched-width input belongs to a different native flow")
    geometry = cap_geometry(x, y, moments[..., 0], n, .5, S)
    result = profiles(x[None], y, moments[None], [geometry], n, PROTOCOL["channel_width_m"],
                      PROTOCOL["reference_velocity_m_s"], S, 1., np.ones(1))
    return dict(n=n, width_cells=identity["width_cells"], nominal_phase_width_um=identity["nominal_width_um"],
                step=identity["final_step"], input_sha256=sha(path), age_two_profile=result)


def study(raw_runs=None):
    dependencies = [HERE / "kinematics.py", HERE / "protocol.toml", HERE.parent / "carrier_audit/extract.py"]
    return dict(sign="Positive is compression along the outward gas-to-liquid normal. Values are in 1/s.",
                sampling="65 equally spaced arc positions on the central meridian; space-time averages over the flux window.",
                depths_um=DEPTHS_UM.tolist(), s_over_H=[float(S[0]), float(S[-1])],
                source_sha256=sha(Path(__file__)),
                dependency_sha256={str(path.relative_to(HERE.parent)): sha(path) for path in dependencies},
                cases=[native_case(n, raw_runs) for n in PROTOCOL["flow_cells_across_channel"]],
                matched_phase_width=width_case(raw_runs))


def matches_record(actual, saved):
    """Require identical samples and provenance while allowing numerical roundoff."""
    if isinstance(actual, dict):
        return isinstance(saved, dict) and actual.keys() == saved.keys() and all(
            matches_record(value, saved[key]) for key, value in actual.items())
    if isinstance(actual, list):
        return isinstance(saved, list) and len(actual) == len(saved) and all(
            matches_record(a, b) for a, b in zip(actual, saved))
    if isinstance(actual, float):
        return isinstance(saved, (int, float)) and np.isclose(actual, saved, rtol=1e-10, atol=1e-9)
    return actual == saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-runs", type=Path, help="Also verify compact inputs against the original native binary planes")
    parser.add_argument("--output", type=Path, help="Write a fresh record at this path; otherwise check the retained record")
    args = parser.parse_args()
    record = study(args.raw_runs)
    if args.output:
        write_json(args.output, record)
    elif not matches_record(record, read_json(RECORD)):
        raise SystemExit("Nose-strain measurements differ from the retained record")
    for case in record["cases"]:
        values = case["profiles"]["nominal"]
        for depth in (.8, 20., 40.):
            i = record["depths_um"].index(depth)
            print(f'N={case["n"]}, {depth:g} µm, direct {values["normal_compression_s_inv"][i]:.1f} s^-1, '
                  f'transverse {values["transverse_estimate_s_inv"][i]:.1f} s^-1')
