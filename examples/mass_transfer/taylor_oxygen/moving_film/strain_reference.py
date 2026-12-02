"""Analytical and moving-grid oxygen flux at a translating plane with normal strain."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha, write_json
from ..bubble_patches.study import D, P, radial_grid
from . import oxygen_ale


def flux(diffusivity, strain, times):
    """Liquid velocity relative to the interface is -strain*n, with n into the liquid."""
    t = np.asarray(times, dtype=float)
    if diffusivity <= 0 or np.any(t <= 0):
        raise ValueError("Diffusivity and time since exposure must be positive")
    inverse_time = 1/t if strain == 0 else 2*strain/(-np.expm1(-2*strain*t))
    return np.sqrt(diffusivity*inverse_time/np.pi)


def interval_flux(diffusivity, strain, start, end):
    """Mean diffusive flux per initial concentration difference over a finite interval."""
    if not 0 < start < end:
        raise ValueError("The flux interval must start after the initial concentration step")
    points, weights = np.polynomial.legendre.leggauss(32)
    times = .5*(end+start) + .5*(end-start)*points
    return float(weights @ flux(diffusivity, strain, times)/2)


def translating_sheet(strain, spacing_um):
    n, join = radial_grid(spacing_um, P["fine_bulk_join_um"], P["outer_depth_um"]*1e-6,
                          P["outer_spacing_um"])
    nc = .5*(n[1:] + n[:-1])
    speed = .02  # m/s, a 4 µm normal displacement in the 0.20 ms experiment
    times = np.linspace(0., P["flux_interval_s"][1], 5)
    x = np.linspace(0., 20e-6, 5)
    normal = np.broadcast_to([0., 1.], (len(x), 2))
    side_velocity = np.zeros((len(x), len(nc), 2))
    side_velocity[..., 1] = speed-strain*nc
    outer_velocity = np.zeros((len(x)-1, len(n), 2))
    outer_velocity[..., 1] = speed-strain*n
    span_div = np.full((len(x)-1, len(nc)), strain)
    frames = [oxygen_ale.Frame(np.column_stack((x, np.full_like(x, speed*t))), normal,
                               side_velocity, outer_velocity, span_div, np.zeros(len(x)-1), x)
              for t in times]
    return oxygen_ale.Trajectory(times, frames, n, join, "planar_strain", has_bubble=False)


def study():
    start, end = P["flux_interval_s"]
    cases = []
    for strain in (-4000., 0., 4000.):
        exact = interval_flux(D, strain, start, end)
        for spacing in (.2, .1, .05):
            mesh = translating_sheet(strain, spacing)
            rates = {}
            for closure in ("continuity", "normal"):
                run = oxygen_ale.run(mesh, d=D, begin=start, end=end, closure=closure, taper=5e-6)
                region = run["regions"]["sheet"]
                rates[closure] = dict(flux_m_s=region["mean_flux_m_s"],
                           error_percent=100*(region["mean_flux_m_s"]/exact-1),
                           concentration_bounds=run["concentration_bounds"],
                           peak_budget_error=max(run["peak_inventory_error_scaled"]),
                           raw_normal_mismatch_rms_m_s=region["raw_residual_rms_m_s"])
            cases.append(dict(strain_s_inverse=strain, spacing_um=spacing, exact_flux_m_s=exact,
                              closures=rates))
    return dict(source_sha256=sha(Path(__file__)), ale_sha256=sha(Path(oxygen_ale.__file__)),
                diffusivity_m2_s=D, exposure_s=[start, end], plane_speed_m_s=.02, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Output JSON file")
    args = parser.parse_args()
    result = study()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_json(args.output, result)
    for row in result["cases"]:
        print(row["strain_s_inverse"], row["spacing_um"], row["closures"]["continuity"]["error_percent"])
