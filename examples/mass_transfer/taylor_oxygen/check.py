"""Verify the saved film and bubble calculations. Report the oxygen-scale stress test separately."""
import argparse
import json
from math import isclose, isfinite, log
from pathlib import Path
import tomllib

from pore2process_demo.io import sha

HERE = Path(__file__).resolve().parent
P = tomllib.loads((HERE / "protocol.toml").read_text())
RATE = "kla_times_width_over_reference"


def relative_change(value, reference):
    return abs(value - reference) / abs(reference)


def check_film(films):
    film = P["film"]
    width = film["thickness_m"]
    lattice_d = film["lattice_diffusivity"]
    expected = [(n, width, lattice_d) for n in film["resolutions"]]
    expected.extend((64, w, lattice_d) for w in film["thickness_sensitivity_m"])
    expected.append((64, width, film["time_step_control_lattice_diffusivity"]))
    if len(films) != len(expected):
        raise ValueError("Unexpected number of film calculations")
    # The runner rounds the step count to sample both exposure times exactly.
    for n, w, d in expected:
        if sum(x["n"] == n and x["thickness_m"] == w and isclose(x["native_args"][2], d, rel_tol=.01)
               for x in films) != 1:
            raise ValueError("Missing or duplicate film resolution, thickness or time-step control")
    for row in films:
        flux_error = relative_change(row["flux_per_initial_driving_force_m_s"],
                                     row["exact_flux_per_initial_driving_force_m_s"])
        if not isclose(flux_error, row["flux_relative_error"], rel_tol=1e-10):
            raise ValueError("Inconsistent analytical film flux error")
    balance = max(x["peak_balance_error_per_supplied"] for x in films)
    if balance > film["balance_relative_tolerance"]:
        raise ValueError("Film flux and inventory disagree")
    main = sorted((x for x in films if x["thickness_m"] == width and
                   isclose(x["native_args"][2], lattice_d)), key=lambda x: x["n"])
    errors = [x["flux_relative_error"] for x in main]
    if not all(a > b for a, b in zip(errors, errors[1:])) or errors[-1] > film["fine_flux_relative_tolerance"]:
        raise ValueError("Film flux failed the analytical refinement check")
    return {"film_finest_flux_relative_error": errors[-1], "maximum_film_balance_error": balance}


def check_rate(case, run):
    _, _, _, steps, interval, _ = run["native_args"]
    samples = sorted({0, steps // 2, steps, *range(0, steps + 1, interval)})
    means = run["mean"]
    if len(means) != len(samples):
        raise ValueError("Incomplete concentration history")
    start, end = means[samples.index(steps // 2)], means[-1]
    t1, t2 = run["transfer_interval_reference_times"]
    if not 0 < start < end < 1 or not 0 < t1 < t2:
        raise ValueError("Invalid oxygen uptake interval")
    expected = case["liquid_volume_fraction"] * log((1 - start) / (1 - end)) / (t2 - t1)
    if not isclose(run[RATE], expected, rel_tol=1e-12):
        raise ValueError("Inconsistent total-volume transfer coefficient")


def bounds(rows):
    if any(not isfinite(x[key]) for x in rows for key in ("min", "max")):
        raise ValueError("Nonfinite concentration bounds")
    return [min(x["min"] for x in rows), max(x["max"] for x in rows)]


def audit(data):
    if data["protocol_sha256"] != sha(HERE / "protocol.toml") or data["runner_sha256"] != sha(HERE / "run.py"):
        raise ValueError("Run definitions differ from the archived calculation")
    sources = {p.name: sha(p) for p in (HERE / "openlb").iterdir() if p.is_file()}
    if data["source_sha256"] != sources or data["projection_sha256"] != sha(HERE / "project.jl"):
        raise ValueError("Native model or flow projection differs from the archived calculation")
    results = check_film(data["film"])
    bubble = P["bubble"]
    standard = bubble["base_interface_width_cells"]
    cases = {(c["n"], c["drive"], c["width_cells"]): c for c in data["bubble"]}
    required = {(n, g, standard) for n in bubble["resolutions"] for g in bubble["acceleration_factors"]}
    required.add((24, 1., bubble["width_control_cells"]))
    if set(cases) != required or len(data["bubble"]) != len(required):
        raise ValueError("Incomplete or duplicate 3D matrix")
    for case in cases.values():
        if case["open_edges"] or case["area_times_width"] <= 0 or not 0 < case["liquid_volume_fraction"] < 1:
            raise ValueError("Invalid bubble surface or liquid volume")
        run = case["absorption"]
        check_rate(case, run)
        if not isclose(case[RATE], run[RATE]) or not isclose(
                case["sherwood_width"], run["peclet"] * run[RATE] / case["area_times_width"]):
            raise ValueError("Inconsistent unit-cell rate or Sherwood number")
    central = cases[24, 1., standard]
    half_step = central["half_step"]
    check_rate(central, half_step)
    reduced = [c["absorption"] for c in cases.values()]
    equilibrium = [c["uniform"] for c in cases.values()]
    eq_error = max(max(abs(run["min"] - 1), abs(run["max"] - 1)) for run in equilibrium)
    balance = max(run["peak_balance_error_per_liquid_capacity"] for run in reduced + equilibrium + [half_step])
    speed_change = max(c["late_speed_relative_change"] for c in cases.values())
    if eq_error > bubble["equilibrium_max_absolute_tolerance"] or balance > bubble["balance_relative_tolerance"]:
        raise ValueError("3D equilibrium or inventory test failed")
    if speed_change > bubble["speed_stationarity_relative_tolerance"]:
        raise ValueError("Bubble speed exceeds the specified stationarity tolerance")
    lower, upper = bounds(reduced)
    if lower < -1e-10 or upper > 1 + 1e-10:
        raise ValueError("Reduced-Péclet uptake left the physical concentration interval")
    n1, n2 = bubble["resolutions"][-2:]
    grid = {str(g): relative_change(cases[n1, g, standard][RATE], cases[n2, g, standard][RATE])
            for g in bubble["acceleration_factors"]}
    width_change = relative_change(cases[24, 1., bubble["width_control_cells"]][RATE], central[RATE])
    time_change = relative_change(half_step[RATE], central[RATE])
    if max(*grid.values(), width_change, time_change) > bubble["refinement_relative_tolerance"]:
        raise ValueError("Reduced-Péclet rate exceeds refinement tolerance")
    high_pe = [cases[n, 1., standard]["high_pe"] for n in bubble["resolutions"]]
    if any(r["peclet"] != P["advection"]["high_peclet_control"] for r in high_pe):
        raise ValueError("Unexpected high-Péclet control condition")
    lo, hi = bounds(high_pe)
    half_lo, half_hi = bounds([half_step])
    results.update(maximum_bubble_balance_error=balance, maximum_saturated_control_error=eq_error,
                   maximum_late_speed_change=speed_change, mesh_relative_change=grid,
                   interface_width_relative_change=width_change, scalar_step_relative_change=time_change,
                   reduced_pe_concentration_range=[lower, upper], reduced_pe_rate_convergence_passed=True,
                   half_step_concentration_range=[half_lo, half_hi],
                   half_step_bounds_passed=half_lo >= -1e-10 and half_hi <= 1 + 1e-10,
                   high_pe_concentration_range=[lo, hi], high_pe_bounds_passed=lo >= -1e-10 and hi <= 1 + 1e-10,
                   matched_experimental_kla="not_assessed")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path, nargs="?", default=HERE / "reference/summary.json")
    args = parser.parse_args()
    print(json.dumps(audit(json.loads(args.summary.read_text())), indent=2))
