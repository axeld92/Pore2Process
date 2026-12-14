"""Regression checks on the archived OpenLB stationary-bubble benchmark."""

import csv
import gzip
import hashlib
import json

import numpy as np
import pytest

from pore2process_demo.paths import ROOT


REFERENCE = ROOT / "examples/mass_transfer/wild_column/phaseFieldBubble3d/reference"


def read_cases(name, selected=None):
    cases = {}
    with gzip.open(REFERENCE / name, "rt") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        for case, *values in reader:
            if selected is None or case == selected:
                cases.setdefault(case, []).append(values)
    return header[1:], {k: np.asarray(v, dtype=float) for k, v in cases.items()}


def test_dtu_observables_reproduce_refinement():
    columns, cases = read_cases("dtu_benchmark.csv.gz")
    original_columns, original = read_cases("refinement.csv.gz", "press_n48_w6_dt4")
    benchmark = json.loads((REFERENCE / "dtu_benchmark.json").read_text())
    digest = hashlib.sha256((REFERENCE / "dtu_benchmark.csv.gz").read_bytes()).hexdigest()
    assert digest == benchmark["diagnostics_sha256"]
    runs = benchmark["runs"]
    assert cases.keys() == runs.keys()
    assert {name for name, run in runs.items() if run["steps"] == 1441} == {
        "mac_omp4", "mac_omp4_repeat", "dtu_omp16", "dtu_mpi16",
    }
    assert columns[:11] == original_columns
    mac = cases["mac_omp4"]
    assert mac.shape == (122, 14)
    np.testing.assert_array_equal(mac[:, :11], original["press_n48_w6_dt4"])
    for name, values in cases.items():
        run = runs[name]
        assert run["openlb_elapsed_s"] > 0
        if name != "mac_omp4_fields":
            assert run["process_elapsed_s"] >= run["openlb_elapsed_s"]
        assert np.isfinite(values).all()
        assert len(values) == run["samples"] == {36: 4, 144: 13, 1441: 122}[run["steps"]]
        assert values[-1, 0] == run["steps"]
        expected = mac[:len(values)]
        np.testing.assert_array_equal(values[:, [0, 1, 2, 3, 10]], expected[:, [0, 1, 2, 3, 10]])
        # Absolute regression limits in the units of each observable. The
        # maximum chemical potential starts near zero and spans over 1 Pa.
        for indices, limit in (
            ([4, 5], 1e-13),     # phase fraction
            ([6, 9], 1e-10),     # density in kg/m³
            ([7, 8], 1e-12),     # speed in m/s
            ([11, 12], 1e-10),   # chemical potential in Pa
            ([13], 1e-22),       # kinetic energy in J
        ):
            np.testing.assert_allclose(values[:, indices], expected[:, indices], rtol=0, atol=limit)
        if run["steps"] == 1441:
            peaks = values[1:121, columns.index("max_liquid_speed_m_s")].reshape(5, 24).max(axis=1)
            assert run["peak_liquid_mm_s"] == pytest.approx(1000 * peaks)
            drift = 100 * np.max(np.abs(values[:, 3] / values[0, 3] - 1))
            assert run["gas_drift_peak_pct"] == pytest.approx(drift)


def test_dtu_field_comparison_includes_partition_faces():
    fields = json.loads((REFERENCE / "dtu_benchmark.json").read_text())["field_check"]
    assert fields["cells"] == 144**3 and fields["step"] == 36
    assert 0 < fields["interface_cells_next_to_internal_faces"] < fields["cells_next_to_internal_faces"]
    for other in ("one_vs_sixteen", "mac_vs_sixteen"):
        errors = fields[other]
        assert 0 <= errors["phase_max_error_internal_faces"] <= errors["phase_max_error"] < 1e-6
        face_error = errors["velocity_vector_max_error_internal_faces_m_s"]
        assert 0 <= face_error <= errors["velocity_vector_max_error_m_s"] < 1e-8
