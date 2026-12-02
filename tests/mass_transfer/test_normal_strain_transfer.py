"""Exact signed-strain absorption and convergence of both moving-grid reconstructions."""
import json
from pathlib import Path

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film import oxygen_ale, strain_reference
from pore2process_demo.io import sha


@pytest.mark.parametrize("strain", [-4000., 0., 4000.])
def test_interval_flux_matches_exact_integrated_flux(strain):
    d, start, end = 2e-9, 1e-4, 2e-4
    t = np.array([start, end])
    if strain > 0:
        cumulative = np.sqrt(2*d/(np.pi*strain))*np.arctanh(np.sqrt(-np.expm1(-2*strain*t)))
    elif strain < 0:
        cumulative = np.sqrt(2*d/(np.pi*-strain))*np.arccos(np.exp(strain*t))
    else:
        cumulative = 2*np.sqrt(d*t/np.pi)
    assert strain_reference.interval_flux(d, strain, start, end) == pytest.approx(
        np.diff(cumulative)[0]/(end-start), rel=1e-13)


def test_stored_strain_refinement_and_closures():
    root = Path(strain_reference.__file__).parent
    result = json.loads((root/"reference/strain.json").read_text())
    assert result["source_sha256"] == sha(root/"strain_reference.py")
    assert result["ale_sha256"] == sha(Path(oxygen_ale.__file__))
    for strain in (-4000., 0., 4000.):
        group = [row for row in result["cases"] if row["strain_s_inverse"] == strain]
        assert [row["spacing_um"] for row in group] == [.2, .1, .05]
        errors = []
        for row in group:
            exact = strain_reference.interval_flux(result["diffusivity_m2_s"],strain,*result["exposure_s"])
            assert row["exact_flux_m_s"] == pytest.approx(exact, rel=1e-13)
            continuity, normal = [row["closures"][key] for key in ("continuity", "normal")]
            assert continuity["flux_m_s"] == pytest.approx(normal["flux_m_s"], rel=1e-11)
            for calc in (continuity, normal):
                assert calc["raw_normal_mismatch_rms_m_s"] < 1e-11
                assert calc["peak_budget_error"] < 1e-11
                assert -1e-12 <= calc["concentration_bounds"][0] <= calc["concentration_bounds"][1] <= 1+1e-12
            errors.append(abs(continuity["flux_m_s"]/exact-1))
        assert errors[0] > errors[1] > errors[2]
        assert errors[2] < .02
