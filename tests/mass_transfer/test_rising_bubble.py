"""Verify the saved DTU rise diagnostics. These tests never launch a solver."""

import csv
import gzip
import hashlib
import json

import numpy as np
import pytest

from pore2process_demo.paths import ROOT

CASE = ROOT / "examples/mass_transfer/wild_column/phaseFieldBubble3d"
REF = CASE / "reference"
CASES = ("startup", "n48", "n72", "long48", "long72")


def trajectories(name, include=CASES):
    groups = {}
    with gzip.open(REF / name, "rt") as handle:
        reader = csv.reader(handle)
        labels = next(reader)
        for case, *values in reader:
            assert len(values) == len(labels) - 1
            if case in include:
                groups.setdefault(case, []).append(values)
    return {case: np.asarray(rows, float) for case, rows in groups.items()}


@pytest.fixture(scope="module")
def study():
    report = json.loads((REF / "rise.json").read_text())
    files = {"rise.csv.gz": report["diagnostics_sha256"], **report["reference_sha256"]}
    for name, digest in files.items():
        assert hashlib.sha256((REF / name).read_bytes()).hexdigest() == digest
    previous = json.loads((REF / "allen_cahn_50ms.json").read_text())
    assert report["vendor_sha256"] == previous["vendor_sha256"]
    return report, trajectories("rise.csv.gz"), previous


def test_startup(study):
    report, series, _ = study
    old = trajectories("allen_cahn.csv.gz", include=("flow",))["flow"][:4]
    for name in ("startup", "n48", "long48"):
        stationary = np.array(report["runs"][name]["rest_rows"], float)
        np.testing.assert_allclose(stationary, old, atol=1e-10, rtol=1e-9)
    first = series["startup"]
    assert first[-1, 0] == 144 and report["runs"]["startup"]["ranks"] == 4
    np.testing.assert_allclose(first, series["n48"][:len(first)], rtol=1e-8, atol=1e-12)


@pytest.mark.parametrize("name", CASES)
def test_gravity_volume_and_speed(study, name):
    report, series, prev = study
    run = report["runs"][name]
    x = series[name]
    n = run["resolution"]
    dx = report["diameter_m"] / n
    dt = prev["runs"][f"n{n}"]["dt_s"]
    opts = dict(zip(run["arguments"][::2], run["arguments"][1::2], strict=True))
    assert opts["--USE_ALLEN_CAHN"] == "1" and opts["--PHASE_ONLY"] == "0"
    assert opts["--GRAVITY"] == "[0 0 -9.81]" and opts["--descriptors::ADDEND"] == "0"
    assert n == int(opts["--RESOLUTION"]) == 8 * int(opts["--INTERFACE_WIDTH"])
    assert np.isfinite(x).all() and np.all(x[:, 3] == (3*n)**3)
    assert run["exit_code"] == 0 and x[-1, 0] == round(float(opts["--MAX_PHYS_T"]) / dt)
    np.testing.assert_allclose(x[:, 0] * dt, x[:, 1], atol=1e-12)
    assert np.all(np.diff(x[:-1, 0]) == int(opts["--LATTICE_STAT_ITER_T"]))
    end_ramp = round(float(opts["--PHYS_START_T"]) / dt)
    assert x[0, 2] == 0 and np.all(np.diff(x[:, 2]) <= 0)
    assert np.all(x[x[:, 0] >= end_ramp, 2] == -report["gravity_m_s2"])
    assert np.max(abs(x[:, 14])) < report["periodic_driving_force_N"] * 1e-9
    rho_g, rho_l = report["density_gas_kg_m3"], report["density_liquid_kg_m3"]
    np.testing.assert_allclose(rho_g + (rho_l - rho_g)*x[:, 6], x[:, 8], atol=1e-8)
    assert x[:, 8].min() > 0 and x[:, 9].max() * dt/dx < 0.1
    assert np.all(x[:, 5] > 0)
    np.testing.assert_allclose(x[:, 4] * dx**3, report["gas_volume_m3"], rtol=1e-7, atol=0)
    np.testing.assert_allclose(x[:, 10] - x[:, 11], x[:, 12], atol=1e-11)
    mean = rho_l - (rho_l - rho_g) * x[0, 4]/x[0, 3]
    assert mean == pytest.approx(run["mean_density_kg_m3"], abs=1e-6)
    assert (mean - rho_g)*report["gas_volume_m3"]*9.81 == pytest.approx(report["periodic_driving_force_N"])


@pytest.mark.parametrize("name", CASES)
def test_vtk_shapes_and_centroid_speed(study, name):
    report, series, prev = study
    x = series[name]
    run = report["runs"][name]
    n = run["resolution"]
    dx = run["dx_m"]
    fields = run["fields"]
    baseline = prev["runs"][f"n{n}"]["initial_contour"]["volume_cells"]
    positions = [(3*n - 1)/2]
    step = 576 if n == 48 else 1296
    assert [s["step"] for s in fields] == [*range(step, run["last_step"], step), run["last_step"]]
    for s in fields:
        row = x[np.searchsorted(x[:, 0], s["step"])]
        assert s["step"] == row[0] and s["blocks"] == run["ranks"]
        assert s["closed"] and s["components"] == 1 and s["area_cells2"] > 0
        assert len(s["joint_vti_sha256"]) == 64 and s["cells"] == row[3]
        assert s["gas_cells"] == pytest.approx(row[4], rel=3e-6)
        assert s["inside_z_m_s"] == pytest.approx(row[13], abs=5e-6)
        assert s["max_speed_m_s"] == pytest.approx(row[9], abs=3e-7)
        assert s["change_pct"] == pytest.approx((s["volume_cells"]/baseline - 1)*100)
        w, d, h = s["spans_xyz_cells"]
        assert (w+d)/(2*h) == pytest.approx(s["aspect"])
        assert (s["top_z_cells"] - s["bottom_z_cells"]) % (3*n) == pytest.approx(h)
        positions.append(s["centroid_xyz_cells"][2])

    z = np.unwrap(positions, period=3*n)*dx
    np.testing.assert_allclose(z[1:] - z[0], [s["centroid_shift_m"] for s in fields], atol=1e-11)
    assert len(run["windows"]) == (len(fields) - 1)//5
    for j, window in enumerate(run["windows"]):
        a, b = 240*j, 240*(j+1)
        block = x[a:b+1]
        t = block[:, 1]
        elapsed = t[-1] - t[0]
        assert [block[0, 0], block[-1, 0]] == [step*5*j, step*5*(j+1)]
        u = np.trapezoid(block[:, 12], t)/elapsed
        track = (z[5*(j+1)] - z[5*j] - np.trapezoid(block[:, 11], t))/elapsed
        assert window["slip_m_s"] == pytest.approx(u)
        assert window["centroid_slip_m_s"] == pytest.approx(track)
        assert window["diff_tracking_pct"] == pytest.approx(100*(track/u - 1))
        assert window["aspect"] == pytest.approx(np.mean([s["aspect"] for s in fields[j*5:j*5+5]]))


@pytest.mark.parametrize("n", [48, 72])
def test_repeated_first_50_ms(study, n):
    report, series, _ = study
    short, long = f"n{n}", f"long{n}"
    # Each run writes an extra final sample off the regular export cadence.
    a, b = series[short][:-1], series[long][:1201]
    np.testing.assert_array_equal(a[:, 0:4], b[:, 0:4])
    np.testing.assert_allclose(a[:, 12], b[:, 12], atol=1.2e-6, rtol=0)
    first = report["runs"][short]["fields"][:-1]
    second = report["runs"][long]["fields"][:25]
    assert len(first) == len(second) == 25
    for x, y in zip(first, second, strict=True):
        assert x["step"] == y["step"]
        assert abs(x["centroid_shift_m"] - y["centroid_shift_m"]) < 2e-8
        assert abs(x["aspect"] - y["aspect"]) < 3e-6


def test_previous_snapshot_retained(study):
    _, series, _ = study
    earlier = trajectories("rise_initial.csv.gz")
    for name, values in earlier.items():
        np.testing.assert_array_equal(values, series[name][:len(values)])


def test_rise_has_not_reached_terminal_speed(study):
    report, _, _ = study
    coarse, fine = [report["runs"][name] for name in ("long48", "long72")]
    for run in (coarse, fine):
        before, last = run["windows"][-2:]
        assert len(run["windows"]) == 10
        for k in ("slip_m_s", "centroid_slip_m_s"):
            assert 0.04 < last[k] / before[k] - 1 < 0.05
        assert abs(last["aspect"] / before["aspect"] - 1) < 0.02
        assert last["diff_tracking_pct"] > 5
        for pole in ("top", "bottom"):
            assert abs(last[pole + "_slip_m_s"] - last["centroid_slip_m_s"]) < 0.0003
        assert 1.03 < run["fields"][-1]["aspect"] < 1.04
        assert run["max_integral_drift_pct"] < 1e-8
        assert 1 < run["fields"][-1]["change_pct"] < 2
        assert run["fields"][-1]["centroid_shift_m"] > 6 * report["diameter_m"]
    a, b = coarse["windows"][-1], fine["windows"][-1]
    assert abs(a["centroid_slip_m_s"] / b["centroid_slip_m_s"] - 1) < 0.005
    assert abs(a["slip_m_s"] / b["slip_m_s"] - 1) > 0.05
    assert 5 < b["diff_tracking_pct"] < a["diff_tracking_pct"]
    assert fine["max_contour_drift_pct"] < coarse["max_contour_drift_pct"]
    assert report["periodic_driving_force_N"] * 1e6 == pytest.approx(23.19674, rel=1e-5)


@pytest.mark.parametrize("name", ["long48", "long72"])
def test_periodic_water_motion(study, name):
    report, _, _ = study
    run = report["runs"][name]
    n = run["resolution"]
    fields = run["fields"]
    for f in fields:
        m = f["midplane"]
        assert m["min_phi"] > 0.99
        assert m["plane"] == round(f["centroid_xyz_cells"][2] + 1.5*n) % (3*n)
    early, middle, late = [fields[i]["midplane"] for i in (4, 24, 50)]
    assert 0 < early["disk_radius_D_2_m_s"] < 0.01
    assert 0.05 < middle["disk_radius_D_2_m_s"] < 0.07
    assert 0.13 < late["disk_radius_D_2_m_s"] < 0.16
    assert late["disk_radius_D_4_m_s"] > late["disk_radius_D_2_m_s"]
    assert late["outer_m_s"] < -0.01 and abs(late["plane_m_s"]) < 0.005
