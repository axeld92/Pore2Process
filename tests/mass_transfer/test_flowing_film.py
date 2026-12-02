"""A conservative mean flux alone cannot qualify the local transport solution."""
import json
from math import isclose

import pytest

from examples.mass_transfer.taylor_oxygen.flowing_film.check import HERE, audit


def reference():
    return json.loads((HERE / "reference/summary.json").read_text())


def test_conservation_and_flux_agreement_do_not_mask_the_short_step_undershoot():
    results = audit(reference())["cases"]
    assert results["fine"]["bounds_passed"]
    assert results["time_step_long"]["bounds_passed"]
    assert not results["time_step"]["bounds_passed"]
    assert abs(results["time_step"]["full_pde_flux_relative_error"]) < .02


def test_a_good_band_average_cannot_hide_bad_local_flux():
    data = reference()
    next(c for c in data["cases"] if c["id"] == "fine")["local_flux"][0]["flux_m_s"] *= 1.1
    with pytest.raises(ValueError, match="Local flux"):
        audit(data)


def test_advective_export_and_velocity_response():
    cases = {c["id"]: c for c in reference()["cases"]}
    fine = cases["fine"]
    assert fine["cumulative_advective_out_per_liquid_capacity"] > 0
    assert fine["cumulative_advective_in_per_liquid_capacity"] == 0
    flux = "numerical_flux_per_concentration_m_s"
    ratio = cases["velocity"][flux] / cases["coarse"][flux]
    assert isclose(ratio, 2**-.5, rel_tol=.01)
