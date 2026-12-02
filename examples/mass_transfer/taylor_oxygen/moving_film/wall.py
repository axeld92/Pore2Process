"""Measure the wall film using the native channel grid and the stationary no-slip wall."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha, write_json


# x/H is measured forward from the instantaneous gas-volume centroid. The individual
# x=0 section is kept separate from the wall-film region used for the oxygen flux.
X_OVER_H = np.r_[0., np.linspace(.10, .30, 33)]
AGE_RANGE = (1.875, 2.125)


def sample_sections(x, moments, reference_speed):
    """Sample the native midplane moments at fixed x/H, retaining actual transverse centres."""
    if x[0] > X_OVER_H[0] or x[-1] < X_OVER_H[-1] or np.any(np.diff(x) <= 0):
        raise ValueError("Native axial coordinates must bracket the requested stations")
    right = np.searchsorted(x, X_OVER_H, side="right").clip(1, len(x)-1)
    fraction = ((X_OVER_H-x[right-1])/(x[right]-x[right-1]))[:, None]
    def section(component):
        return (1-fraction)*moments[right-1, :, component] + fraction*moments[right, :, component]

    return section(0), section(2)*reference_speed


def velocity_diagnostics(y, phi, ux):
    """Use wall distance in metres, lab-frame axial speed in m/s and unfiltered phi."""
    if phi.shape != ux.shape or phi.shape[-1] != len(y) or not np.isfinite(phi+ux).all():
        raise ValueError("Incompatible or nonfinite wall profiles")
    # Follow the connected liquid layer away from the wall. A missing phase
    # crossing leaves the gap undetermined by this sampling window.
    if not (np.all(phi[..., 0] > .5) and np.all(phi[..., -1] < .5)):
        raise ValueError("Profiles must extend from the connected wall liquid into the gas")
    upper = np.argmax(phi <= .5, axis=-1)
    lower = upper-1
    def pick(array, index):
        return np.take_along_axis(array, index[..., None], axis=-1)[..., 0]

    phi_lo, phi_hi = pick(phi, lower), pick(phi, upper)
    gap = y[lower] + (.5-phi_lo)/(phi_hi-phi_lo)*(y[upper]-y[lower])
    count90 = ((np.arange(len(y)) < upper[..., None]) & (phi >= .9)).sum(axis=-1)
    # The two approximations share the exact zero wall velocity. The quadratic
    # derivative is the derivative at the wall of the polynomial through those
    # three points. A fit with fewer than two liquid centres is undefined.
    first_slope = ux[..., 0]/y[0]
    quadratic_slope = (first_slope*y[1]-(ux[..., 1]/y[1])*y[0])/(y[1]-y[0])
    quadratic_slope = np.where(upper >= 2, quadratic_slope, np.nan)
    half_gap = gap/2
    index = np.searchsorted(y, half_gap)
    lo = np.maximum(index-1, 0)
    y_lo = np.where(index == 0, 0., y[lo])
    u_lo = np.where(index == 0, 0., pick(ux, lo))
    mid_speed = u_lo + (half_gap-y_lo)/(y[index]-y_lo)*(pick(ux, index)-u_lo)
    mid_speed = np.where(index < upper, mid_speed, np.nan)
    return dict(gap_um=gap*1e6, liquid_centres=upper, centres_above_phi90=count90,
                shear_linear_s_inverse=first_slope, shear_quadratic_s_inverse=quadratic_slope,
                half_gap_axial_speed_m_s=mid_speed)


def sections(data):
    # The lower 0.15 H contains the entire central film and extends inside the gas.
    # These double-precision moments precede the contour and velocity reconstruction.
    keep = data["y_H"] < -.35
    phase, speed = zip(*(sample_sections(x, frame[:, keep, :], float(data["U0_m_s"]))
                         for x, frame in zip(data["x_H"], data["moments"])))
    return (data["y_H"][keep]+.5)*float(data["H_m"]), np.asarray(phase), np.asarray(speed)


def time_mean(times, values):
    """Time average with linear interpolation to both common exposure endpoints."""
    lo, hi = AGE_RANGE
    if times[0] > lo or times[-1] < hi or np.any(np.diff(times) <= 0):
        raise ValueError("The native frames must bracket the same exposure on each mesh")
    knots = np.r_[lo, times[(times > lo) & (times < hi)], hi]
    return float(np.trapezoid(np.interp(knots, times, values), knots)/(hi-lo))


def summarize(profile):
    with np.load(profile) as data:
        times, positions = data["t_star"], X_OVER_H
        diag = velocity_diagnostics(*sections(data))
        bounds = ((times >= AGE_RANGE[0]) & (times <= AGE_RANGE[1]))
        wall = {}
        for name in ("gap_um", "half_gap_axial_speed_m_s", "shear_linear_s_inverse",
                     "shear_quadratic_s_inverse"):
            # Integrate over x/H in [0.1, 0.3], with x=0 reported separately.
            regional = np.trapezoid(diag[name][:, 1:], positions[1:], axis=1)/np.ptp(positions[1:])
            wall[name] = time_mean(times, regional) if np.isfinite(regional).all() else None
        centre = {}
        for name in wall:
            centre_value = float(np.interp(2., times, diag[name][:, 0]))
            centre[name] = centre_value if np.isfinite(centre_value) else None
        # Counts are discrete and apply to actual saved frames, never to an interpolated count.
        for name in ("liquid_centres", "centres_above_phi90"):
            sample = diag[name][bounds, 1:]
            wall[name+"_range"] = [int(sample.min()), int(sample.max())]
            centre[name+"_nearest_frame"] = int(diag[name][np.abs(times-2.).argmin(), 0])
        return dict(n=int(data["n"]), compact_file=profile.name, compact_sha256=sha(profile),
                    series_sha256=str(data["series_sha256"]), mid_body_at_age_2=centre,
                    wall_region_space_time_mean=wall)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="+", help="Retained native kinematic_input_n*.npz files")
    parser.add_argument("--output", type=Path, required=True, help="Destination JSON file")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    records = sorted((summarize(p) for p in args.input), key=lambda r:r["n"])
    if len({r["n"] for r in records}) != len(records):
        raise ValueError("Supply one native case for each flow resolution")
    write_json(args.output, dict(age_range=AGE_RANGE, region_x_over_H=[.1, .3],
               source_sha256=sha(Path(__file__)), cases=records))
    for record in records:
        print(f'N={record["n"]}:', record["wall_region_space_time_mean"])


if __name__ == "__main__":
    main()
