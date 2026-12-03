"""Native cap extraction, physical velocity units, and moving-surface oxygen uptake."""
import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film.nose_refinement import analysis as cap, study
from pore2process_demo.io import read_json, sha


def planar_flow():
    n = 80
    x = np.arange(36, 92)/n
    y = (np.arange(54)+.5)/n-.46
    xx, yy = np.meshgrid(x, y, indexing="ij")
    phase = .5+.45*np.tanh((xx-.837)*10)
    moments = np.stack([phase, phase, np.full_like(yy, .42), np.zeros_like(yy), np.zeros_like(yy)], axis=-1)
    return n, x, y, moments


def test_two_dimensional_native_donors_keep_the_normal_and_arclength_axes():
    n, x, y, moments = planar_flow()
    xx, yy = np.meshgrid(x, y, indexing="ij")
    moments[..., 2] += .7*(xx-.837)
    moments[..., 3] = -.7*yy
    frame, buffered_clearance, nose_clearance, _, _ = cap.cap_frame(x, y, moments, n)
    assert frame["ut_U0"].shape == frame["un_U0"].shape == (len(cap.S), len(cap.ETA))
    np.testing.assert_allclose(frame["y_H"], -cap.S, atol=1e-13)
    np.testing.assert_allclose(frame["ut_U0"][:, 0], -.7*cap.S, atol=1e-13)
    for k in ("raw_normal_compression_s_inv", "raw_transverse_s_inv"):
        np.testing.assert_allclose(frame[k], -.7*cap.U/cap.H, atol=1e-8)
    assert nose_clearance >= buffered_clearance > 2
    with pytest.raises(ValueError, match="prescribed patch shell"):
        cap.cap_frame(x, y, moments, n, box=(x[0], .85, y[0], y[-1]))


def test_translating_planar_nose_recovers_diffusion_after_native_cropping(tmp_path):
    n, x, y, moments = planar_flow()
    stars = np.arange(59, 70)/32
    centre = 2+.42*(stars-stars[0])
    box = np.tile([x[0], x[-1], y[0], y[-1]], (len(stars), 1))
    source, compact = tmp_path/"synthetic.npz", tmp_path/"native.npz"
    cap.kin.save_arrays(source, parent_n=n//2, ratio=2, x_H=np.tile(x, (len(stars), 1)), y_H=y,
                        moments=np.tile(moments[None], (len(stars), 1, 1, 1)), t_star=stars,
                        centroid_x_H=centre, box_H=box, min_z_clearance_cells=10.,
                        native_identity="manufactured translation", source_run="manufactured translation")
    first, replay = tmp_path/"first.npz", tmp_path/"replay.npz"
    cap.export_cap(source, first, compact_native=compact)
    cap.export_cap(compact, replay)
    assert sha(first) == sha(replay)
    # Saving more native frames must preserve the comparison on the
    # original physical clock, including differentiation of the centroid.
    with np.load(source) as original:
        dense = {k: original[k] for k in original.files}
    dense_t = np.arange(236, 277)/128
    for k in ("x_H", "moments", "box_H"):
        dense[k] = np.repeat(dense[k][:1], len(dense_t), axis=0)
    dense.update(observation_subdivisions=4, t_star=dense_t, centroid_x_H=2+.42*(dense_t-dense_t[0]))
    dense_source = tmp_path/"dense.npz"
    cap.kin.save_arrays(dense_source, **dense)
    cap.export_cap(dense_source, replay)
    assert sha(first) == sha(replay)
    cap.export_cap(dense_source, tmp_path/"extra.npz", temporal_subdivision=2)
    with np.load(tmp_path/"extra.npz") as extra:
        assert len(extra["age_s"]) == 21
    with np.load(replay) as data:
        assert int(data["n"]) == n
        assert abs(data["un_U0"]).max() < 2e-13
    result = cap.solve(replay)
    exact = 2*np.sqrt(cap.oxygen.D/np.pi)/(np.sqrt(cap.oxygen.T2)+np.sqrt(cap.oxygen.T1))*1000
    assert result["methods"]["normal"]["nose_flux_mm_s"] == pytest.approx(exact, rel=.0025)
    assert result["methods"]["continuity"]["nose_flux_mm_s"] == pytest.approx(
        result["methods"]["normal"]["nose_flux_mm_s"], rel=1e-10)


def test_published_refinements_preserve_native_forcing_and_the_physical_observation_window():
    record = read_json(study.REFERENCE/"summary.json")
    assert record["source_sha256"] == study.source_hashes()
    for native in record["native_uniform_acceleration"]:
        expected = native["prescribed_parent_lu"]*(1+.5*(1/1.6-1/.635))
        assert native["observed_increment_lu"] == pytest.approx(expected, rel=1e-9, abs=1e-16)
    for row in record["cases"]:
        if "patch_manifest_sha256" not in row:
            continue
        r = row["ratio"]
        assert row["substeps"] == r*r
        steps = np.array(row["observation_steps"])
        scaled_time = steps*(.36/row["parent_n"]**2)*cap.H/(cap.U*r*r)
        np.testing.assert_allclose(scaled_time, row["observation_times_s"], rtol=1e-13)
        value = row["oxygen"]["baseline"]
        assert 79.9 < value["mean_nose_arclength_um"] <= 80.01
        assert value["gap_percent"] == pytest.approx(100*(value["methods"]["normal"]["nose_flux_mm_s"]/
                                                         value["methods"]["continuity"]["nose_flux_mm_s"]-1))
