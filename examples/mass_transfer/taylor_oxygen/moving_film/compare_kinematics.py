"""Compare interface and liquid normal velocities at common physical positions and times."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha, write_json
from .kinematics import WINDOW


def project(data, values, region, positions, times):
    """Interpolate each frame onto common s/H (nose) or x/H (film), then in time."""
    axes = data["s_H"] if region == "nose" else data["x_H"][:, ::-1]
    if region == "wall_film":
        values = values[:, ::-1]
    t = data["t_star"]
    if len(t) != len(values) or t[0] > times[0] or t[-1] < times[-1]:
        raise ValueError("Use three-dimensional runs spanning the same physical time window")
    sampled = []
    for axis, row in zip(axes, values):
        in_region = np.flatnonzero((axis >= positions[0]) & (axis <= positions[-1]))
        if len(in_region)<2:
            raise ValueError("The two measurement stations do not enclose an observed meridian segment")
        local = slice(max(0,in_region[0]-1), in_region[-1]+2)
        axis, row = axis[local], row[local]
        if np.any(np.diff(axis) <= 0) or positions[0] < axis[0] or positions[-1] > axis[-1]:
            raise ValueError("A comparison station falls outside the measured meridian")
        sampled.append(np.interp(positions, axis, row))
    return np.array([np.interp(times, t, series) for series in np.array(sampled).T]).T


def velocity_fields(data):
    speed = data["normal_speed_frame_m_s"]
    return dict(interface_lab=data["normal_speed_lab_m_s"], interface_frame=speed,
                liquid_minus_interface=float(data["U0_m_s"])*data["un_U0"][:, :, 0]-speed,
                diffuse_minus_interface=float(data["U0_m_s"])*data["un_all_U0"][:, :, 0]-speed)


def compare_pair(first, second):
    times = np.linspace(*WINDOW, 9)
    with np.load(first) as a, np.load(second) as b:
        if np.any([float(a[key]) != float(b[key]) for key in ("H_m", "U0_m_s")]):
            raise ValueError("Different dimensional mappings in the comparison")
        result = dict(first_profile=first.name, second_profile=second.name,
                      first_sha256=sha(first), second_sha256=sha(second),
                      cells_across_width=[int(a["n"]),int(b["n"])],
                      phase_levels=[float(a["level"]),float(b["level"])], regions={})
        second_fields = velocity_fields(b)
        for region, start in (("nose", 0.),("wall_film", .1)):
            positions = np.linspace(start, start+.2, 101)
            def average(array):
                by_time = np.trapezoid(array, positions, axis=1)/(positions[-1]-positions[0])
                return float(np.trapezoid(by_time, times)/(times[-1]-times[0]))
            errors = {}
            for key, left in velocity_fields(a).items():
                difference = project(b, second_fields[key], region, positions, times)-project(a, left, region, positions, times)
                errors[key] = dict(mean_change_m_s=average(difference),
                                   rms_change_m_s=float(np.sqrt(average(difference*difference))))
            result["regions"][region] = errors
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles",type=Path,nargs="+",help="Ordered full kinematic profiles to compare pairwise")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if len(args.profiles)<2:
        parser.error("Provide two or more profiles")
    comparisons = [compare_pair(a,b) for a,b in zip(args.profiles, args.profiles[1:])]
    write_json(args.output, dict(time_star=WINDOW, number_of_times=9, number_of_positions=101,
                               comparison_sha256=sha(Path(__file__)), pairs=comparisons))
