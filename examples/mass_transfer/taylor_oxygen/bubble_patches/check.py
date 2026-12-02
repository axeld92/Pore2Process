"""Verify the retained patch evidence, controls, material balance and sources."""
import argparse
import json
from math import isclose
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha
from .study import CARRIERS, D, HERE, P
from ..film_reference import mean_flux


def validate_budget(case):
    if not 0-1e-12 <= case["min_c"] <= case["max_c"] <= 1+1e-12:
        raise ValueError("Unphysical liquid concentration")
    norm = case["balance_scale_m2"]
    fine_residual = (case["fine_gain_m2"] - case["gas_supply_m2"] +
                     case["join_net_m2"] + sum(case["fine_boundary_out_m2"]))
    bulk_residual = (case["bulk_gain_m2"] - case["join_net_m2"] + sum(case["bulk_boundary_out_m2"]))
    join_residual = case["join_net_m2"] - case["join_advective_m2"] - case["join_diffusive_m2"]
    tolerance = P["balance_tolerance"]
    if max(abs(fine_residual),abs(bulk_residual),abs(join_residual))/norm > tolerance:
        raise ValueError("Oxygen flux disagrees with independent layer inventories")
    if max(case["peak_balance_residual_per_scale"]) > tolerance:
        raise ValueError("Time-resolved oxygen balance exceeds tolerance")
    duration = np.diff(case["interval_s"])[0]
    for region in case["regions"].values():
        uptake = region["mean_flux_m_s"]*duration*region["area_m2_for_nominal_ribbon"]
        if not isclose(uptake,region["supplied_m3_for_nominal_ribbon"],rel_tol=2e-13,abs_tol=1e-30):
            raise ValueError("Region mean flux disagrees with region uptake")


def audit(controls, patches):
    for summary, stage in ((controls,"controls"),(patches,"bubble")):
        files = [HERE/"study.py",HERE/"transport.py",HERE/"protocol.toml",HERE.parent/"film_reference.py"]
        if summary["stage"] != stage or summary["sources"] != {p.name:sha(p) for p in files}:
            raise ValueError("Evidence stage or model-source fingerprints differ")
        for case in summary["cases"].values():
            validate_budget(case)
    p = P["plug"]
    expected_controls = {"plug_0.2","plug_0.1","plug_half_ds","sphere_0.2","sphere_0.1"}
    if set(controls["cases"]) != expected_controls:
        raise ValueError("Incomplete or unexpected analytical control matrix")
    expected_flux = mean_flux(D,p["velocity_m_s"],p["depth_m"],p["length_m"],
                              p["sample_start_m"],p["sample_end_m"])["full_advection_diffusion_m_s"]
    exact_sphere = D/P["sphere"]["radius_m"] + 2*np.sqrt(D/np.pi)/np.sqrt(P["flux_interval_s"]).sum()
    for name, case in controls["cases"].items():
        region, expected = ("downstream",expected_flux) if name.startswith("plug_") else ("surface",exact_sphere)
        measured = case["regions"][region]["mean_flux_m_s"]
        if abs(measured/expected-1) > P["analytical_flux_tolerance"]:
            raise ValueError("Analytical local-flux check failed: "+name)
        if case["join_gross_m2"] < .01*case["gas_supply_m2"]:
            raise ValueError("The fine-to-bulk face was insufficiently exercised")
    cases = patches["cases"]
    primary = {f"bubble_n{n}_{dn}" for n in (16,24,32,40) for dn in ("0.2","0.1")}
    variations = {"halved_time","halved_ds","deeper_join","refined_bulk","shorter_bulk","diffusion_only",
                  "saturated","measured_normal","measured_normal_n40","narrow_carrier_interface_n24","finer_normal"}
    if set(cases) != primary | variations:
        raise ValueError("Incomplete or unexpected moving-bubble check matrix")
    for case in cases.values():
        path = CARRIERS/case["carrier_file"]
        if case["carrier_slice_sha256"] != sha(path):
            raise ValueError("Oxygen evidence differs from the archived OpenLB meridian")
    region_names = ("nose","wall_film","whole_strip")
    max_change = 0.
    for n in (16,24,32,40):
        coarse, fine = cases[f"bubble_n{n}_0.2"], cases[f"bubble_n{n}_0.1"]
        for reg in region_names:
            ratio = coarse["regions"][reg]["mean_flux_m_s"]/fine["regions"][reg]["mean_flux_m_s"]
            max_change = max(max_change,abs(ratio-1))
        if fine["join_gross_m2"] < .01*fine["gas_supply_m2"]:
            raise ValueError("The moving bubble did not exercise oxygen exchange between grids")
    saturated = cases["saturated"]
    if max(abs(saturated["min_c"]-1),abs(saturated["max_c"]-1)) > 1e-10:
        raise ValueError("Uniform saturation was not preserved")
    return {"maximum_coarse_to_fine_flux_change":max_change,
            "two_grid_rate_screen_passed":max_change <= P["patch_flux_refinement_tolerance"],
            "maximum_peak_relative_oxygen_residual":max(max(c["peak_balance_residual_per_scale"])
                                                          for c in cases.values()),
            "experimental_transfer_status":"not_assessed"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls",type=Path,default=HERE/"reference/controls.json")
    parser.add_argument("--patches",type=Path,default=HERE/"reference/patches.json")
    args = parser.parse_args()
    result = audit(json.loads(args.controls.read_text()), json.loads(args.patches.read_text()))
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["two_grid_rate_screen_passed"] else 1)
