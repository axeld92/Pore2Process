"""Physical-time and geometric controls for the tracked phase-field meridian."""
from pathlib import Path

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film import kinematics as kin
from examples.mass_transfer.taylor_oxygen.moving_film import compare_kinematics, kinematic_controls
from examples.mass_transfer.taylor_oxygen.moving_film.compare_kinematics import project
from examples.mass_transfer.taylor_oxygen.moving_film.kinematic_controls import controls
from pore2process_demo.io import read_json, sha

HERE = Path(kin.__file__).parent


def test_unequal_time_derivative_and_shortest_possible_wide_series():
    times = np.array([1.50, 1.51, 1.63, 1.68, 1.73])*1e-3
    signal = 12+2.4*times+345*times**2
    for stride in (1, 2):
        for i, time in enumerate(times):
            index, weights = kin.derivative(times, i, stride)
            assert len(set(index)) == 3 and min(index) >= 0 and max(index) < len(times)
            assert weights@signal[index] == pytest.approx(2.4+690*time, abs=2e-8)


def test_ray_distances_follow_signed_normal_translation_on_tilted_planar_marker():
    coords = np.linspace(-.25, .25, 41)
    normal = np.array([.6, -.8])
    tangent = np.array([.8, .6])
    points = np.linspace(-.1,.1,11)[:,None]*tangent
    xx, yy = np.meshgrid(coords, coords, indexing="ij")
    for delta in (-.03, .012, .045):
        phi = .5 + xx*normal[0] + yy*normal[1] - delta
        distance = kin.normal_distances(coords,coords,phi,points,np.broadcast_to(normal,points.shape),.5)
        np.testing.assert_allclose(distance, delta, rtol=0., atol=3.e-12)


def test_explicit_velocity_of_translated_and_deforming_manufactured_surfaces():
    results = controls()
    saved = read_json(HERE/"reference/kinematic_controls.json")
    assert results["source_sha256"] == saved["source_sha256"] == sha(Path(kinematic_controls.__file__))
    assert results["extraction_sha256"] == saved["extraction_sha256"] == sha(Path(kin.__file__))
    for current, archived in zip(results["cases"], saved["cases"],strict=True):
        assert current["case"] == archived["case"]
        for key in current.keys()-{"case"}:
            assert current[key] == pytest.approx(archived[key], rel=1e-8, abs=1e-12)
    cases = results["cases"]
    fixed = next(r for r in cases if r["case"] == "translating_circle" and r["n"] == 128)
    deform = sorted([r for r in cases if r["case"] == "accelerating_deforming_ellipse" and r["n"] == 128],
                    key=lambda r: -r["dt_star"])
    assert abs(fixed["centroid_error_m_s"]) < 1e-10
    assert fixed["rms_lab_error_m_s"] < .0001
    assert fixed["rms_frame_error_m_s"] < .0003
    for first, second in zip(deform, deform[1:]):
        assert second["rms_lab_error_m_s"] < .30*first["rms_lab_error_m_s"]
        assert second["rms_frame_error_m_s"] < .30*first["rms_frame_error_m_s"]


@pytest.mark.parametrize("region", ["nose", "wall_film"])
def test_comparison_samples_physical_coordinates_before_matching_times(region):
    times = np.array([1.84,1.92,2.03,2.16])
    ends = 1+.06*(times-2)
    arc = ends[:,None]*np.linspace(0.,1.,41)
    x = .9*(ends[:,None]-arc)
    coordinate = arc if region == "nose" else x
    signal = .12*coordinate + .45*times[:,None]
    at = np.linspace(.0 if region == "nose" else .1, .2 if region == "nose" else .3, 21)
    t = np.array([1.875,2.,2.125])
    values = project(dict(t_star=times,s_H=arc,x_H=x), signal, region, at, t)
    np.testing.assert_allclose(values, .12*at+.45*t[:,None], rtol=1e-12)


def test_source_moments_match_native_manifests_and_rebuild_n40(tmp_path):
    ref = HERE/"reference"
    inputs = list(ref.glob("kinematic_input_n*.npz"))
    assert any(s.name == "kinematic_input_n40.npz" for s in inputs)
    for source in inputs:
        with np.load(source) as raw:
            n = int(raw["n"])
            native = read_json(HERE/f"native/reference/series_n{n}.json")
            record = read_json(ref/f"kinematics_n{n}.json")
            assert raw["series_sha256"] == native["manifest_sha256"] == record["series_sha256"]
            assert raw["history_sha256"] == native["history_sha256"]
            assert list(raw["snapshot_sha256"]) == [f["sha256"] for f in native["frames"]]
            assert record["compact_source_sha256"] == sha(source)
            assert record["extraction_sha256"] == sha(Path(kin.__file__))
            assert record["native_contour_helper_sha256"] == sha(HERE.parent/"carrier_audit/extract.py")
            assert raw["moments"].shape == (len(native["frames"]),raw["x_H"].shape[1],len(raw["y_H"]),5)
            np.testing.assert_allclose(raw["time_s"],raw["t_star"]*raw["H_m"]/raw["U0_m_s"],rtol=1e-12)
    result = kin.kinematics(ref/"kinematic_input_n40.npz",.5,tmp_path)
    stats = kin.summarize(result)
    expected = read_json(ref/"kinematics_n40.json")
    for region, measures in expected["regions"].items():
        for measure, values in measures.items():
            for key, value in values.items():
                assert stats["regions"][region][measure][key] == pytest.approx(value,rel=1e-8,abs=1e-10)
    with np.load(result) as profile:
        speed = profile["normal_speed_lab_m_s"]-profile["centroid_velocity_m_s"][:,None]*profile["normal_xy"][...,0]
        np.testing.assert_allclose(profile["normal_speed_frame_m_s"],speed,rtol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(profile["normal_xy"],axis=2),1.,rtol=1e-12)
        assert np.all(profile["age_s"][[0,-1]]*np.array([-1,1]) > [0.,.0002])
        assert np.isfinite(profile["ut_U0"][:,:,0]).all()
        # The native t*=2 frame is bitwise identical to the prior frozen case.
        # Match the arc stations and add back each case's own centroid velocity.
        with np.load(HERE.parent/"carrier_audit/reference/meridian_n40.npz") as frozen:
            i = np.argmin(abs(profile["t_star"]-2))
            s = profile["s_H"][i]
            for key in ("x_H", "y_H"):
                np.testing.assert_allclose(np.interp(s,frozen["s_H"],frozen[key]),profile[key][i],atol=2e-12)
            reference_speed = float(profile["U0_m_s"])
            old_ub = float(frozen["ub_U0"])*reference_speed
            for delta, tolerance in [(0, .001), (10, .0001), (30, .00002)]:
                for key, direction in (("ut_U0", "tangent_xy"), ("un_U0", "normal_xy")):
                    a = reference_speed*frozen[key][:,delta]+old_ub*frozen[direction][:,0]
                    b = reference_speed*profile[key][i,:,delta]+profile["centroid_velocity_m_s"][i]*profile[direction][i,:,0]
                    error = np.interp(s, frozen["s_H"], a)-b
                    assert np.sqrt(np.nanmean(error**2)) < tolerance


def test_shifted_marker_repair_uses_only_liquid_donors():
    ref = HERE/"reference"
    record = read_json(ref/"kinematics_n88_phi45.json")
    event, = record["liquid_donor_recovery_events"]
    assert event["normal_offset_um"] == 0.
    assert event["query_adjustment_um"] == pytest.approx(.009656364786,rel=1e-8)
    assert event["corrected_liquid_fraction"] == pytest.approx(.45,abs=1.e-12)
    assert event["corrected_liquid_donor_weight"] > 0.
    with np.load(ref/"kinematic_input_n88.npz") as raw:
        i = event["frame"]
        x, y, fields = raw["x_H"][i], raw["y_H"], raw["moments"][i]
        recovered = []
        base = kin.on_surface(x,y,fields,88,.45,recoveries=recovered)
        altered = fields.copy()
        altered[...,2:][fields[...,0]<=.45] = 1e6
        perturbed = kin.on_surface(x,y,altered,88,.45)
        assert len(recovered) == 1
        assert recovered[0][0] == event["station"]
        for key in ("ut_U0","un_U0","duz_dz_H_U0"):
            np.testing.assert_array_equal(base[key],perturbed[key])
        assert not np.array_equal(base["un_all_U0"],perturbed["un_all_U0"],equal_nan=True)
    for path in ref.glob("kinematics_n*.json"):
        level_record = read_json(path)
        assert level_record["extraction_sha256"] == sha(Path(kin.__file__))
        if path.name != "kinematics_n88_phi45.json":
            assert level_record["liquid_donor_recovery_events"] == []
    for path in [ref/"kinematic_grids.json",*ref.glob("kinematic_levels_n*.json")]:
        comparison = read_json(path)
        assert comparison["comparison_sha256"] == sha(Path(compare_kinematics.__file__))
        for pair in comparison["pairs"]:
            for key in ("first","second"):
                profile_record = read_json(ref/Path(pair[key+"_profile"]).with_suffix(".json"))
                assert profile_record["sha256"] == pair[key+"_sha256"]
