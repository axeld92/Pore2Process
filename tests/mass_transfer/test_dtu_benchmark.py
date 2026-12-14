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


def test_long_bubble_run_preserves_the_stop_and_the_control():
    report = json.loads((REFERENCE / "relaxation_50ms.json").read_text())
    digest = hashlib.sha256((REFERENCE / "relaxation_50ms.csv.gz").read_bytes()).hexdigest()
    assert digest == report["diagnostics_sha256"]
    columns, cases = read_cases("relaxation_50ms.csv.gz")
    assert set(cases) == {"bubble", "bubble_rejected", "flat"}
    sphere, failed, slab = cases["bubble"], cases["bubble_rejected"], cases["flat"]
    assert sphere.shape == (192, 14) and failed.shape == (1, 14)
    np.testing.assert_array_equal(sphere[:, 0], np.arange(0, 2293, 12))
    assert failed[0, 0] == report["stop"]["step"] == 2304
    assert report["bubble"]["exit_status"] == 1
    assert report["flat"]["exit_status"] == 0
    assert slab[-1, 0] == report["bubble"]["requested_steps"] == 14407
    assert slab[-1, 1] == pytest.approx(0.05, abs=2e-6)
    for case, source, reference, shared in (
        ("bubble", "dtu_benchmark.csv.gz", "dtu_mpi16", 121),
        ("flat", "flat_interface.csv.gz", "flat_press_n48_w6_dt4", 132),
    ):
        other_columns, old = read_cases(source, reference)
        assert columns == other_columns
        values = cases[case]
        assert np.isfinite(values).all() and np.all(values[:, 6] > 0)
        steps, i, j = np.intersect1d(values[:, 0], old[reference][:, 0], return_indices=True)
        assert len(steps) == report[case]["shared_with_5ms"] == shared
        np.testing.assert_array_equal(values[i], old[reference][j])
        # Compare only complete windows on the regular cadence.
        regular = values[(values[:, 0] > 0) & (values[:, 0] % 12 == 0)]
        windows = regular[:len(regular) // 24 * 24, 8].reshape(-1, 24)
        assert report[case]["peak_liquid_mm_s"] == pytest.approx(1000 * windows.max(axis=1))
        drift = 100 * np.max(np.abs(values[:, 3] / values[0, 3] - 1))
        assert report[case]["max_abs_volume_change_pct"] == pytest.approx(drift)
        assert report[case]["mu_range_final_Pa"] == pytest.approx(values[-1, 12] - values[-1, 11])

    threshold = report["stop"]["zero_density_phi"]
    assert failed[0, 4] < threshold < sphere[-1, 4]
    assert failed[0, 6] == report["stop"]["min_density_kg_m3"] < 0
    conversion = report["common"]["dt_s"] / report["common"]["dx_m"]
    limit = report["stop"]["speed_limit_lattice"]
    assert sphere[:, 7].max() * conversion < limit < failed[0, 7] * conversion
    assert report["verification"]["identical_samples"] == len(sphere)
    snapshot = report["verification"]["final_vtk_check"]
    assert snapshot["cells"] == 144**3 and snapshot["step"] == sphere[-1, 0]
    assert snapshot["min_phi"] == pytest.approx(sphere[-1, 4], rel=1e-6)
    assert snapshot["peak_liquid_speed_m_s"] == pytest.approx(sphere[-1, 8], rel=1e-6)
    assert snapshot["volume_relative_difference"] < 1e-6
    shell = snapshot["phi_below_minus_0_001"]
    assert shell["cells"] == 3528 and shell["core_cells"] == 0
    assert 13 < shell["min_radius_in_cells"] < shell["max_radius_in_cells"] < 15
    assert shell["beside_internal_face"] < shell["cells"]


def test_native_penalty_matches_initial_state_and_sampling():
    report = json.loads((REFERENCE / "penalty_005.json").read_text())
    columns, cases = read_cases("penalty_005.csv.gz")
    original_columns, old = read_cases(report["comparison_file"])
    assert original_columns == columns
    for filename, key in (("penalty_005.csv.gz", "sha256_diagnostics"),
                          (report["comparison_file"], "sha256_comparison")):
        assert hashlib.sha256((REFERENCE / filename).read_bytes()).hexdigest() == report[key]
    baseline = json.loads((REFERENCE / "relaxation_50ms.json").read_text())
    assert report["sha256_inputs"] == baseline["source_sha256"]
    for name in ("bubble", "flat"):
        values = cases[name]
        run = report[name]
        original_args = baseline[name]["arguments"]
        args = dict(zip(run["arguments"][::2], run["arguments"][1::2]))
        assert args.pop("--descriptors::ADDEND") == "0.05"
        expected = dict(zip(original_args[::2], original_args[1::2]))
        expected["--MAX_PHYS_T"] = str(run["requested_seconds"])
        assert args == expected
        assert np.isfinite(values).all() and np.all(values[:, 6] > 0)
        np.testing.assert_array_equal(values[0], old[name][0])
        n = report["comparison"][name]["shared_samples"]
        assert n == len(old[name])
        np.testing.assert_array_equal(values[:n, :3], old[name][:, :3])
        assert len(values) == run["samples"]
        assert values[-1, 0] == run["step"]
        assert values[:, 6].min() == pytest.approx(run["minimum_density_kg_m3"])
        drift = 100 * np.max(np.abs(values[:, 3] / values[0, 3] - 1))
        assert drift == pytest.approx(run["peak_abs_volume_change_pct"])
        regular = values[(values[:, 0] > 0) & (values[:, 0] % 12 == 0)]
        windows = regular[:len(regular) // 24 * 24, 8].reshape(-1, 24)
        assert run["window_peak_water_mm_s"] == pytest.approx(1000 * windows.max(axis=1))

    assert report["flat"]["exit_code"] == 0
    assert cases["flat"][-1, 0] == 14407
    field = report["verification"]
    assert field["identical_samples"] == len(old["bubble"]) == 192
    for tag, rows in (("baseline", old["bubble"]), ("penalty", cases["bubble"])):
        snapshot = field[tag]
        row = rows[rows[:, 0] == 2292][0]
        assert snapshot["step"] == 2292 and snapshot["cells"] == 144**3
        assert snapshot["min_phi"] == pytest.approx(row[4], rel=1e-6)
        assert snapshot["peak_liquid_m_s"] == pytest.approx(row[8], rel=1e-6)
        assert snapshot["volume_relative_difference"] < 1e-6
    assert field["baseline"]["phi_below_minus_0_001"]["cells"] == 3528
    assert 0 < field["penalty"]["below_half_air_density"]["cells"] < 7888
    assert field["overlap"]["below_half_density_only_penalty"] == 0
    assert report["bubble"]["exit_code"] == 1
    rejected = cases["bubble_rejected"]
    assert rejected.shape == (1, len(columns))
    assert rejected[0, 0] == report["rejected"]["step"] == 2376
    assert rejected[0, 0] - baseline["stop"]["step"] == 72
    assert rejected[0, 6] < 0 < cases["bubble"][-1, 6]
    assert rejected[0, 7] * report["common"]["dt_s"] / report["common"]["dx_m"] > 0.1


def test_phase_only_controls_and_coupled_regression():
    report = json.loads((REFERENCE / "phase_only.json").read_text())
    digest = hashlib.sha256((REFERENCE / "phase_only.csv.gz").read_bytes()).hexdigest()
    assert digest == report["diagnostics_sha256"]
    for name, expected in report["reference_sha256"].items():
        assert hashlib.sha256((REFERENCE / name).read_bytes()).hexdigest() == expected

    columns, cases = read_cases("phase_only.csv.gz")
    benchmark_columns, benchmark = read_cases("dtu_benchmark.csv.gz", "mac_omp4_fields")
    assert columns == benchmark_columns
    np.testing.assert_array_equal(cases["coupled"], benchmark["mac_omp4_fields"])
    slab = cases["slab"]
    assert report["runs"]["slab"]["exit_code"] == 0
    assert slab[-1, 0] == report["runs"]["slab"]["requested_steps"] == 4322
    assert slab[:, 6].min() == pytest.approx(1.12610386)
    assert np.isfinite(slab).all() and np.all(slab[:, [7, 8, 13]] == 0)
    assert np.ptp(slab[:, 3]) == 0


@pytest.mark.parametrize("name, penalty", [("sphere", "0"), ("sphere_005", "0.05")])
def test_motionless_sphere_reproduces_the_low_density_shell(name, penalty):
    report = json.loads((REFERENCE / "phase_only.json").read_text())
    run = report["runs"][name]
    comparison = report["comparison"][name]
    args = dict(zip(run["arguments"][::2], run["arguments"][1::2]))
    assert args["--PHASE_ONLY"] == "1" and args["--descriptors::ADDEND"] == penalty
    columns, cases = read_cases("phase_only.csv.gz")
    original_columns, original = read_cases(comparison["reference"])
    assert columns == original_columns
    sphere, stop = cases[name], cases[f"{name}_rejected"]
    assert stop.shape == (1, len(columns)) and run["exit_code"] == 1
    assert len(sphere) == run["samples"]
    values = np.vstack((sphere, stop))
    assert np.isfinite(values).all() and np.all(values[:, [7, 8, 13]] == 0)
    assert np.all(values[:, 2] == 144**3) and np.all(values[:, 10] == 912)
    np.testing.assert_array_equal(values[:, 0], np.arange(len(values)) * 12)
    assert np.max(np.abs(values[:, 3] / values[0, 3] - 1)) < 1e-9
    gas = report["common"]["rho_air_kg_m3"]
    water = report["common"]["rho_water_kg_m3"]
    np.testing.assert_allclose(values[:, 6], gas + (water - gas) * values[:, 4], rtol=0, atol=1e-10)
    assert np.all(sphere[:, 6] > 0) and stop[0, 6] < 0
    assert stop[0, 4] < report["zero_density_phi"] < sphere[-1, 4]
    assert stop[0, 0] == run["rejected"]["step"] == comparison["phase_only_first_rejected_step"]
    assert original["bubble_rejected"][0, 0] == comparison["coupled_first_rejected_step"]
    assert stop[0, 0] - original["bubble_rejected"][0, 0] == report["common"]["sample_stride"]
    delay_ms = 1000 * (stop[0, 1] - original["bubble_rejected"][0, 1])
    assert delay_ms == pytest.approx(comparison["delay_ms"])
    coupled = original["bubble"]
    unchanged = [0, 1, 2, 3, 4, 5, 6, 9, 10, 11, 12]
    np.testing.assert_array_equal(sphere[0, unchanged], coupled[0, unchanged])
    np.testing.assert_array_equal(sphere[:len(coupled), :3], coupled[:, :3])
    row = sphere[sphere[:, 0] == comparison["snapshot_step"]][0]
    field = comparison["phase_only_field"]
    assert field["step"] == row[0] == 2292 and field["cells"] == 144**3
    assert field["peak_anywhere_m_s"] == 0 and field["volume_relative_difference"] < 1e-6
    assert field["min_phi"] == pytest.approx(row[4], rel=1e-6)
    assert field["mean_core_kg_m3"] == pytest.approx(row[9])
    shell = field["below_half_air_density"]
    assert shell["in_core"] == 0 and 11 < shell["r_min_cells"] < shell["r_max_cells"] < 16
    overlap = comparison["overlap"]
    assert shell["cells"] == overlap["below_half_in_both"] + overlap["below_half_only_phase"]
    assert overlap["below_half_in_both"] == shell["cells"] > 0


def test_refined_phase_only_grid_matches_mobility_and_observation_times():
    report = json.loads((REFERENCE / "phase_refinement.json").read_text())
    previous = json.loads((REFERENCE / "phase_only.json").read_text())
    assert report["source_sha256"] == previous["source_sha256"]
    for name, key in (("phase_refinement.csv.gz", "diagnostics_sha256"),
                      (report["reference_file"], "reference_sha256")):
        assert hashlib.sha256((REFERENCE / name).read_bytes()).hexdigest() == report[key]

    columns, cases = read_cases("phase_refinement.csv.gz")
    old_columns, old = read_cases(report["reference_file"], report["reference_case"])
    assert columns == old_columns
    original = old[report["reference_case"]]
    common = report["common"]
    dt = common["dt_s"]
    old_dt = previous["common"]["dt_s"]
    assert common["dx_m"] * 72 == pytest.approx(previous["common"]["dx_m"] * 48)
    assert dt * 27 == pytest.approx(old_dt * 12)
    assert (common["phase_relaxation_time"] - 0.5) * dt == pytest.approx((0.59 - 0.5) * old_dt)
    for name, run in report["runs"].items():
        vals = cases[name]
        args = dict(zip(run["arguments"][::2], run["arguments"][1::2]))
        assert args["--PHASE_ONLY"] == "1" and args["--descriptors::ADDEND"] == "0"
        assert int(args["--RESOLUTION"]) == 72 and int(args["--LATTICE_STAT_ITER_T"]) == 27
        assert float(args["--RELAXATION_TIME_PF"]) == common["phase_relaxation_time"]
        assert float(args["--INTERFACE_WIDTH"]) == run["width_cells"] == int(name[-1])
        assert run["width_um"] == pytest.approx(run["width_cells"] * common["dx_m"] * 1e6)
        assert len(vals) == run["samples"] and np.all(vals[:, 6] > 0)
        assert np.isfinite(vals).all() and np.all(vals[:, [7, 8, 13]] == 0)
        np.testing.assert_allclose(vals[:, 1], vals[:, 0] * dt, rtol=1e-10)
        assert np.max(np.abs(vals[:, 3] / vals[0, 3] - 1)) < 1e-9
        if name.startswith("slab"):
            assert run["exit_code"] == 0 and vals[-1, 0] == run["requested_steps"] == 9725
            assert np.all(vals[:, 2] == 4 * 216 * 4)
            assert vals[:, 6].min() > 0.98 * common["rho_air_kg_m3"]
        else:
            assert np.all(vals[:, 2] == 216**3) and np.all(vals[:, 10] == 3112)
            np.testing.assert_array_equal(vals[:, 0], np.arange(len(vals)) * 27)
            n = min(len(vals), len(original))
            np.testing.assert_allclose(vals[:n, 1], original[:n, 1], rtol=0, atol=2e-13)
            assert vals[0, 3] == pytest.approx(np.pi / 6 * 72**3, rel=1e-7)


@pytest.mark.parametrize("name", ["w6", "w9"])
def test_refined_motionless_sphere_density_and_field_checks(name):
    report = json.loads((REFERENCE / "phase_refinement.json").read_text())
    cols, cases = read_cases("phase_refinement.csv.gz")
    run, common = report["runs"][name], report["common"]
    rows, rejected = cases[name], cases[name + "_rejected"]
    assert run["exit_code"] == 1 and rejected.shape == (1, len(cols))
    assert rejected[0, 0] == {"w6": 2565, "w9": 5103}[name]
    assert rejected[0, 1] == pytest.approx(rejected[0, 0] * common["dt_s"])
    assert rejected[0, 0] == run["rejected"]["step"] == rows[-1, 0] + common["sample_stride"]
    assert rejected[0, 4] <= common["zero_density_phi"] < rows[-1, 4]
    assert rejected[0, 6] < 0 < rows[-1, 6] and np.all(rejected[:, [7, 8, 13]] == 0)
    gas, water = common["rho_air_kg_m3"], common["rho_water_kg_m3"]
    vals = np.vstack((rows, rejected))
    np.testing.assert_allclose(vals[:, 6], gas + (water - gas) * vals[:, 4], rtol=0, atol=1e-10)
    assert np.all(rows[:, 9] > 0.95 * gas)
    for pct in (90, 50):
        first = rows[rows[:, 6] < pct * gas / 100][0]
        assert first[1] * 1000 == pytest.approx(run[f"first_below_{pct}pct_ms"])

    checks = run["field_checks"]
    assert [f["step"] for f in checks] == list(range(648, int(rows[-1, 0]) + 1, 648))
    for field in checks:
        row = rows[rows[:, 0] == field["step"]][0]
        assert field["cells"] == 216**3 and field["nonzero_velocity_components"] == 0
        assert field["volume_relative_error"] < 1e-6
        assert field["min_phi"] == pytest.approx(row[4], rel=1e-6, abs=1e-14)
        assert field["core_density_kg_m3"] == pytest.approx(row[9])
    shell = checks[-1]["below_90pct_air_density"]
    assert shell["cells"] > 0 and shell["inside_core"] == 0
    assert 9 < shell["r_min_cells"] < shell["r_max_cells"] < 36
