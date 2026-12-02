"""The uptake-rate check and local concentration bounds test different properties."""
import json
import tomllib

import pytest

from examples.mass_transfer.taylor_oxygen.check import audit, HERE


def test_retained_concentration_controls_agree_with_published_status():
    data = json.loads((HERE / "reference/summary.json").read_text())
    validation = tomllib.loads((HERE / "example.toml").read_text())["validation"]
    result = audit(data)
    for outcome, label in (("half_step_bounds_passed", "half_step_concentration_bounds"),
                           ("high_pe_bounds_passed", "oxygen_peclet_concentration_bounds"),
                           ("reduced_pe_rate_convergence_passed", "reduced_peclet_refinement")):
        assert validation[label] == ("passed" if result[outcome] else "failed")


def test_conservative_bulk_uptake_cannot_hide_a_negative_baseline_concentration():
    data = json.loads((HERE / "reference/summary.json").read_text())
    data["bubble"][0]["absorption"]["min"] = -0.01
    with pytest.raises(ValueError, match="physical concentration interval"):
        audit(data)
