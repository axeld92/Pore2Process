"""Check the conservative Allen–Cahn comparison against native OpenLB output."""

import csv
import gzip
import hashlib
import json

import numpy as np
import pytest

from pore2process_demo.paths import ROOT

REFERENCE = ROOT / "examples/mass_transfer/wild_column/phaseFieldBubble3d/reference"


def diagnostics(file):
    with gzip.open(REFERENCE / file, "rt") as stream:
        reader = csv.reader(stream)
        keys = next(reader)[1:]
        records = {}
        for case, *row in reader:
            assert len(row) == len(keys)
            records.setdefault(case, []).append([float(v) if v else np.nan for v in row])
    return {case: np.array(rows) for case, rows in records.items()}


@pytest.fixture(scope="module")
def study():
    report = json.loads((REFERENCE / "allen_cahn.json").read_text())
    files = {"allen_cahn.csv.gz": report["diagnostics_sha256"], **report["reference_sha256"]}
    for file, digest in files.items():
        assert hashlib.sha256((REFERENCE / file).read_bytes()).hexdigest() == digest
    return report, diagnostics("allen_cahn.csv.gz")


def test_original_cases_and_controls(study):
    _, ac = study
    ch = diagnostics("phase_only.csv.gz")
    np.testing.assert_array_equal(ac["regression"][:, :14], ch["coupled"])
    np.testing.assert_array_equal(ac["regression_rest"][:, :14], ch["sphere"][:4])
    np.testing.assert_array_equal(ac["initial"], ac["flow"][:1])
    np.testing.assert_array_equal(ac["no_sigma"][:, :7], ac["rest"][:4, :7])
    np.testing.assert_array_equal(ac["startup"][::12], ac["flow"][:3])
    assert np.all(ac["startup"][:, 6] > 0)
    assert ac["startup"][:, 6].min() < ac["flow"][:3, 6].min()
    assert np.all(ac["no_sigma"][:, [7, 8, 13, 15]] < 1e-14)
    assert ac["no_sigma"][-1, 0] == 36
    assert ac["flow"][:4, 8].max() > 0.001


@pytest.mark.parametrize("name", ["single", "rest", "flow", "slab_single", "slab", "slab_flow"])
def test_density_and_volume(study, name):
    report, cases = study
    common, run, values = report["common"], report["runs"][name], cases[name]
    opts = dict(zip(run["arguments"][::2], run["arguments"][1::2]))
    slab = name.startswith("slab")
    moving = name.endswith("flow")
    assert opts["--USE_ALLEN_CAHN"] == "1" and opts["--descriptors::ADDEND"] == "0"
    assert int(opts["--PHASE_ONLY"]) == int(not moving)
    assert int(opts["--USE_LIANG_SINGLE"]) == int(name.endswith("single"))
    assert float(opts["--RELAXATION_TIME_PF"]) == 0.59
    assert int(opts["--RESOLUTION"]) == 48 and int(opts["--INTERFACE_WIDTH"]) == 6
    assert values[-1, 0] == run["requested_steps"] == 4322 and run["exit_code"] == 0
    assert np.all(values[:, 2] == (4 * 144 * 4 if slab else 144**3))
    assert len(values) == run["samples"]
    assert np.isfinite(values[:, :15]).all()
    np.testing.assert_allclose(values[:, 1], values[:, 0] * common["dt_s"], rtol=1e-10)
    air, water = common["rho_air_kg_m3"], common["rho_water_kg_m3"]
    np.testing.assert_allclose(values[:, 6], air + (water - air) * values[:, 4], atol=1e-10, rtol=0)
    assert values[:, 6].min() == run["min_density_kg_m3"] > 0.98 * air
    assert np.max(np.abs(values[:, 3] / values[0, 3] - 1)) < 1e-8
    assert np.max(np.abs(values[:, 9] / air - 1)) < 0.02
    if moving:
        assert np.isfinite(values[:, 15]).all()
    else:
        assert np.isnan(values[:, 15]).all()
        assert np.all(values[:, [7, 8, 13]] == 0)
    if not slab:
        np.testing.assert_array_equal(values[:-1, 0], np.arange(0, 4321, 12))
        assert values[0, 3] == pytest.approx(np.pi / 6 * 48**3, rel=1e-7)
        assert [item["step"] for item in run["field_checks"]] == [2292, 4322]
        for field in run["field_checks"]:
            row = values[values[:, 0] == field["step"]][0]
            assert field["cells"] == 144**3 and field["below_90pct_air_density"] == 0
            assert field["gas_voxels"] == row[14]
            assert field["gas_volume_cells"] == pytest.approx(row[3], rel=1e-6)
            assert field["min_density_kg_m3"] == pytest.approx(row[6])
            assert field["peak_water_m_s"] == pytest.approx(row[8], rel=1e-6)
            assert (field["nonzero_velocity_components"] > 0) == moving


def test_matched_times_and_mechanical_pressure(study):
    report, cases = study
    for archive, old, new, stop in [
        ("phase_only.csv.gz", "sphere", "rest", 2316),
        ("relaxation_50ms.csv.gz", "bubble", "flow", 2304),
    ]:
        ref = diagnostics(archive)
        before, failure = ref[old], ref[old + "_rejected"]
        assert before[-1, 6] > 0 > failure[0, 6]
        assert failure[0, 0] == stop
        np.testing.assert_array_equal(before[:, :3], cases[new][:len(before), :3])
        np.testing.assert_array_equal(before[0, :7], cases[new][0, :7])
        assert cases[new][len(before), 0] == stop
        assert cases[new][len(before), 6] > 1.13
    common = report["common"]
    laplace = 2 * common["surface_tension_N_m"] / common["half_height_radius_m"]
    assert cases["flow"][0, 15] == pytest.approx(laplace)
    assert cases["slab_flow"][0, 15] == pytest.approx(0)
    for name in ("flow", "slab_flow"):
        windows = report["runs"][name]["windows"]
        assert len(windows) == 15
        for window in windows:
            end = window["end_step"]
            vals = cases[name]
            block = vals[(vals[:, 0] > end - 288) & (vals[:, 0] <= end) & (vals[:, 0] % 12 == 0)]
            assert len(block) == 24
            assert block[:, 8].max() * 1e3 == pytest.approx(window["peak_water_mm_s"])
            assert block[:, 15].mean() == pytest.approx(window["mean_jump_Pa"])
            assert block[:, 13].mean() == pytest.approx(window["mean_kinetic_J"], abs=1e-24)
    flow = report["runs"]["flow"]["windows"]
    assert np.mean([w["mean_jump_Pa"] for w in flow]) == pytest.approx(165.01, abs=0.01)
    assert flow[-1]["peak_water_mm_s"] == pytest.approx(1.213, abs=0.001)
    assert flow[-1]["mean_kinetic_J"] / flow[0]["mean_kinetic_J"] == pytest.approx(0.15, abs=0.001)


def test_independent_bubble_size_measurement(study):
    report, cases = study
    runs = report["runs"]
    initial = runs["initial"]["field_checks"][0]
    assert initial["step"] == 0
    v0 = initial["contour"]["volume_cells"]
    assert 0 < v0 < cases["initial"][0, 3]
    for name in ("initial", "single", "rest", "flow"):
        for field in runs[name]["field_checks"]:
            surface = field["contour"]
            assert surface["components"] == 1 and surface["boundary_or_nonmanifold_edges"] == 0
            assert abs(surface["volume_cells"] / v0 - 1) < 0.01
            assert field["below_zero_phi"] == 0
            if name != "flow":
                assert field["overshoot_pct_initial_gas"] == 0
    near_stop = runs["flow"]["field_checks"][0]
    assert near_stop["step"] == 2292
    assert near_stop["overshoot_pct_initial_gas"] == pytest.approx(0.48005, abs=0.00001)
    assert near_stop["contour"]["volume_cells"] / v0 == pytest.approx(1.00497, abs=0.00001)
    final = runs["flow"]["field_checks"][-1]
    assert final["contour"]["volume_cells"] / v0 == pytest.approx(1.00176, abs=0.00001)
    assert final["overshoot_pct_initial_gas"] == pytest.approx(0.17856, abs=0.00001)


@pytest.fixture(scope="module")
def extended():
    report = json.loads((REFERENCE / "allen_cahn_50ms.json").read_text())
    files = {"allen_cahn_50ms.csv.gz": report["diagnostics_sha256"], **report["reference_sha256"]}
    for filename, digest in files.items():
        assert hashlib.sha256((REFERENCE / filename).read_bytes()).hexdigest() == digest
    return report, diagnostics("allen_cahn_50ms.csv.gz")


def test_extended_trajectory_and_parallel_controls(study, extended):
    original, first = study
    report, data = extended
    assert report["source_sha256"] == original["source_sha256"]["openlb/phaseFieldBubble3d.cpp"]
    assert report["vendor_sha256"] == original["vendor_sha256"]
    # Each run has one extra output at the rounded final step.
    np.testing.assert_array_equal(data["n48"][:361], first["flow"][:-1])
    np.testing.assert_array_equal(data["n72"][:1], data["initial72"])
    np.testing.assert_array_equal(data["n48"][:-1, 1], data["n72"][:-1, 1])
    mpi = data["check48_mpi"]
    assert len(mpi) == 13 and mpi[-1, 0] == 144
    np.testing.assert_allclose(mpi, data["n48"][:len(mpi)], rtol=1e-10, atol=1e-15)


@pytest.mark.parametrize("name,n,stride,steps", [("n48", 48, 12, 14407), ("n72", 72, 27, 32416)])
def test_extended_discretization_and_density(extended, name, n, stride, steps):
    report, cases = extended
    run = report["runs"][name]
    opts = dict(zip(run["arguments"][::2], run["arguments"][1::2]))
    x = cases[name]
    assert run["exit_code"] == 0 and run["requested_steps"] == steps
    assert x.shape == (1202, 16) and np.isfinite(x).all()
    assert int(opts["--RESOLUTION"]) == n and int(opts["--LATTICE_STAT_ITER_T"]) == stride
    assert opts["--USE_ALLEN_CAHN"] == "1" and opts["--PHASE_ONLY"] == "0"
    assert opts["--USE_LIANG_SINGLE"] == "0" and opts["--descriptors::ADDEND"] == "0"
    assert opts["--MATCH_INITIAL_VOLUME"] == opts["--INITIALIZE_CAPILLARY_PRESSURE"] == "1"
    dx, dt = run["dx_m"], run["dt_s"]
    assert dx * n == pytest.approx(report["diameter_m"])
    assert dx * int(opts["--INTERFACE_WIDTH"]) == pytest.approx(report["diameter_m"] / 8)
    tau = float(opts["--RELAXATION_TIME_PF"])
    assert tau == 0.59 and float(opts["--LATTICE_RELAXATION_TIME"]) == 0.506
    mobility = (tau - 0.5) * dx**2 / (3 * dt)
    assert run["phase_mobility_m2_s"] == pytest.approx(mobility)
    assert mobility == pytest.approx(1.044e-5)
    np.testing.assert_array_equal(x[:-1, 0], np.arange(1201) * stride)
    np.testing.assert_allclose(x[:, 1], x[:, 0] * dt, rtol=1e-10)
    assert x[-1, 0] == steps and abs(x[-1, 1] - 0.05) < dt / 2
    assert np.all(x[:, 2] == (3 * n)**3)
    assert np.all(x[:, 10] == (912 if n == 48 else 3112))
    air, water = report["air_kg_m3"], report["water_kg_m3"]
    np.testing.assert_allclose(x[:, 6], air + (water - air) * x[:, 4], rtol=0, atol=1e-10)
    assert x[:, 6].min() == run["min_density_kg_m3"] > 0.98 * air
    assert np.max(abs(x[24:, 9] / air - 1)) < 0.0031
    assert x[0, 3] == pytest.approx(np.pi * n**3 / 6, rel=1e-7)
    assert np.max(abs(x[:, 3] / x[0, 3] - 1)) < 1e-9


def test_extended_velocity_pressure_and_energy(extended):
    report, cases = extended
    for name in ("n48", "n72"):
        run = report["runs"][name]
        x = cases[name]
        reference = 2 * report["sigma_N_m"] / run["radius_m"]
        assert x[0, 15] == pytest.approx(reference)
        windows = run["five_ms_windows"]
        assert len(windows) == 10
        for block, window in zip(x[1:-1].reshape(10, 120, 16), windows):
            assert block[-1, 0] == window["end_step"]
            assert block[:, 8].max() * 1000 == pytest.approx(window["peak_water_mm_s"])
            assert np.sqrt(np.mean(block[:, 8]**2)) * 1000 == pytest.approx(window["rms_water_maxima_mm_s"])
            assert block[:, 13].mean() * 1e12 == pytest.approx(window["mean_energy_pJ"])
            assert block[:, 15].mean() == pytest.approx(window["avg_jump_Pa"])
            assert block[:, 15].min() == window["min_jump_Pa"]
            assert block[:, 15].max() == window["max_jump_Pa"]
        assert np.all(np.diff([w["mean_energy_pJ"] for w in windows]) < 0)
        assert windows[-1]["peak_water_mm_s"] > windows[-2]["peak_water_mm_s"] > 0
        assert windows[-1]["peak_water_mm_s"] == pytest.approx(0.41428 if name == "n48" else 0.18645, abs=1e-5)
        assert windows[-1]["avg_jump_Pa"] == pytest.approx(165.25 if name == "n48" else 168.36, abs=0.005)


@pytest.mark.parametrize("name", ["n48", "n72"])
def test_extended_bubble_surfaces(extended, study, name):
    report, cases = extended
    run = report["runs"][name]
    start = (study[0]["runs"]["initial"]["field_checks"][0] if name == "n48"
             else report["runs"]["initial72"]["fields"][0])
    assert run["initial_contour"] == start["contour"]
    assert len(run["fields"]) == 11
    assert [f["step"] for f in run["fields"]] == [
        *[w["end_step"] for w in run["five_ms_windows"]], run["last_step"],
    ]
    for snap in run["fields"]:
        surface = snap["contour"]
        row = cases[name][cases[name][:, 0] == snap["step"]][0]
        assert snap["cells"] == row[2] and snap["blocks"] == run["ranks"]
        assert snap["below_90pct_air"] == 0 and snap["gas_voxels"] == row[14]
        assert snap["peak_water_mm_s"] == pytest.approx(row[8] * 1000, rel=1e-6)
        assert snap["gas_cells"] == pytest.approx(row[3], rel=2e-6)
        assert surface["components"] == 1 and surface["boundary_or_nonmanifold_edges"] == 0
        drift = 100 * (surface["volume_cells"] / start["contour"]["volume_cells"] - 1)
        assert drift == pytest.approx(snap["volume_change_pct"])
    peak = max(abs(f["volume_change_pct"]) for f in run["fields"])
    assert peak == pytest.approx(0.50266 if name == "n48" else 0.10965, abs=1e-5)
    final = run["fields"][-1]
    assert final["volume_change_pct"] == pytest.approx(0.09379 if name == "n48" else 0.00224, abs=1e-5)
    assert final["contour"]["volume_cells"] / cases[name][0, 3] == pytest.approx(0.962, abs=0.001)
