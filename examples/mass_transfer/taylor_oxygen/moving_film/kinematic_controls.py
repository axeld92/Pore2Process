"""Manufactured normal velocities for translating and deforming sampled phase contours."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha, write_json
from . import kinematics
from .kinematics import on_surface, track

H = 400e-6
U0 = .5


def ellipse(tau, deform):
    """Centroid and semiaxes in H, with analytical derivatives per unit t*."""
    if not deform:
        return 2.013 + .6*tau, .6, .35, .35, 0., 0.
    p = 4*np.pi*tau
    q = 2*np.pi*tau
    return (2.013 + .55*tau + .01*np.sin(q), .55+.02*np.pi*np.cos(q),
            .36+.025*np.sin(p), .30+.018*np.cos(p),
            .10*np.pi*np.cos(p), -.072*np.pi*np.sin(p))


def run_control(n, dt_star, deform):
    """Sample the analytical field on a fixed lab grid at five successive times.

    The centroid is deliberately off the lattice. The grids in the cropped
    centroid frame slide with respect to the shape as it crosses the lab grid.
    """
    tau = np.arange(-2, 3)*dt_star
    y = (np.arange(n//2+int(np.ceil(.12*n)))+.5)/n-.5
    offsets = np.arange(-int(np.ceil(.25*n)), n+1)
    samples, normal, points, xvals, centroid = [], [], [], [], []
    for t in tau:
        c, _, a, b, _, _ = ellipse(t, deform)
        x = (offsets - (n*c-round(n*c)))/n
        # Fixed markers, with gas on the inside and liquid on the outside.
        radius = np.hypot(x[:, None]/a, y[None, :]/b)
        phase = .5*(1+np.tanh((radius-1)/.16))
        moments = np.zeros((*phase.shape, 5))
        moments[..., 0] = moments[..., 1] = phase
        frame = on_surface(x, y, moments, n, .5, np.linspace(0, 1, 97), np.array([0.]))
        samples.append(phase)
        normal.append(frame["normal_xy"])
        points.append(np.column_stack((frame["x_H"], frame["y_H"])))
        xvals.append(x)
        centroid.append(c)
    points, normal = np.array(points), np.array(normal)
    i = len(tau)//2
    speed = track(tau*H/U0, xvals, y, samples, np.array(centroid), points, normal, .5, H, [i])
    _, c_rate, a, b, a_rate, b_rate = ellipse(tau[i], deform)
    # For F=(x_rel/a)^2+(y/b)^2-1 the analytical outward normal speed is
    # -partial_t F / |grad F|. Compute it at the measured contour location.
    x, y = points[i].T
    gx, gy = x/a**2, y/b**2
    magnitude = np.hypot(gx, gy)
    exact_frame = U0*(x**2*a_rate/a**3+y**2*b_rate/b**3)/magnitude
    exact_lab = exact_frame + U0*c_rate*gx/magnitude
    def rms(error):
        return float(np.sqrt(np.mean(error**2)))
    return dict(n=n, dt_star=dt_star, case="accelerating_deforming_ellipse" if deform else "translating_circle",
                centroid_error_m_s=float(speed["centroid_velocity_m_s"][0]-U0*c_rate),
                rms_lab_error_m_s=rms(speed["normal_speed_lab_m_s"][0]-exact_lab),
                rms_frame_error_m_s=rms(speed["normal_speed_frame_m_s"][0]-exact_frame),
                rms_direct_frame_rays_error_m_s=rms(speed["normal_speed_frame_rays_m_s"][0]-exact_frame),
                rms_matched_station_error_m_s=rms(speed["matched_station_normal_lab_m_s"][0]-exact_lab),
                max_lab_error_m_s=float(np.max(abs(speed["normal_speed_lab_m_s"][0]-exact_lab))))


def controls():
    cases = [run_control(n, 1/32, shape) for shape in (False, True) for n in (32, 64, 128)]
    cases.extend(run_control(128, dt, True) for dt in (1/16, 1/64))
    table = {(r["case"], r["n"], r["dt_star"]):r for r in cases}
    for shape in ("translating_circle", "accelerating_deforming_ellipse"):
        coarse = table[shape, 32, 1/32]
        fine = table[shape, 128, 1/32]
        for metric in ("rms_lab_error_m_s", "rms_frame_error_m_s"):
            if fine[metric] >= coarse[metric] or fine[metric] > .01:
                raise ValueError("Manufactured spatial refinement failed for "+shape+" "+metric)
    coarse_time = table["accelerating_deforming_ellipse", 128, 1/16]
    fine_time = table["accelerating_deforming_ellipse", 128, 1/64]
    for metric in ("rms_lab_error_m_s", "rms_frame_error_m_s", "rms_direct_frame_rays_error_m_s"):
        if fine_time[metric] >= coarse_time[metric] or fine_time[metric] > .002:
            raise ValueError("Manufactured time refinement failed for "+metric)
    return dict(width_m=H, reference_speed_m_s=U0, source_sha256=sha(Path(__file__)),
                extraction_sha256=sha(Path(kinematics.__file__)), cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_json(args.output, controls())
