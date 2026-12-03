"""Signed native velocity gradients at a tilted interface and at the axial tip."""
import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film import nose_strain as nose


def affine_moments(n, width, speed, gradient, spanwise):
    x = (np.arange(n)-n//2)/n
    y = (np.arange(n)+.5)/n-.5
    X, Y = np.meshgrid(x, y, indexing="ij")
    uv = (np.stack([X, Y], -1)*width) @ gradient.T + [.31, -.07]
    phi = np.full_like(X, .96)
    moments = np.stack([phi, phi, uv[..., 0]/speed, uv[..., 1]/speed,
                        np.full_like(X, spanwise*width/(n*speed))], -1)
    return x, y, moments


@pytest.mark.parametrize("a,dilatation", [(900., 0.), (-1200., 0.), (0., 0.), (230., 170.)])
def test_rotated_affine_deformation_with_translation_and_spin(a, dilatation):
    normal = np.array([.6, .8])
    tangent = np.array([.8, -.6])
    gradient = -a*np.outer(normal, normal) + .35*a*np.outer(tangent, tangent) + np.array([[0., -400.], [400., 0.]])
    n, width, speed = 40, 400e-6, .5
    x, y, m = affine_moments(n, width, speed, gradient, .65*a+dilatation)
    positions = np.array([[-.07, .035], [.04, -.011]])
    for span in (1., 2.):
        direct, transverse, support = nose.strain_field(
            x, y, m, positions, np.tile(normal, (2, 1)), n, width, speed, np.array([.8, 20.]), span)
        np.testing.assert_allclose(direct, a, atol=8e-11)
        np.testing.assert_allclose(transverse, a+dilatation, atol=8e-11)
        np.testing.assert_allclose(support, .96)


def test_native_tip_needs_two_consecutive_liquid_axial_stations():
    n, width, speed = 40, 400e-6, .5
    x, y, m = affine_moments(n, width, speed, np.diag([1600., -900.]), -700.)
    m[:, :, 0] = .6
    m[[20, 22, 23], :, 0] = .97
    pair = nose.axial_pair(x, y, m, x[19], width, speed, .9)
    np.testing.assert_allclose(pair["depths_um"], [30., 40.])
    np.testing.assert_allclose([pair["normal_compression_s_inv"], pair["transverse_estimate_s_inv"]], -1600.)
    assert pair["ux_lab_m_s"][1] > pair["ux_lab_m_s"][0]


def test_clipped_native_time_weights_integrate_linear_drift():
    t = np.array([1.96, 2.001, 2.029, 2.067, 2.089, 2.123, 2.161])
    w = nose.time_weights(t, [2., 2.125])
    assert np.all(w >= 0)
    assert w.sum() == pytest.approx(1)
    assert w @ (3*t-2) == pytest.approx(3*2.0625-2)


def test_native_nose_record_and_resolved_liquid_sign():
    record = nose.study()
    saved = nose.read_json(nose.RECORD)
    assert record["source_sha256"] == saved["source_sha256"]
    near = record["depths_um"].index(.8)
    far = record["depths_um"].index(40.)
    for case, archived in zip(record["cases"], saved["cases"], strict=True):
        assert case["source_sha256"] == archived["source_sha256"]
        for key, values in case["profiles"]["nominal"].items():
            np.testing.assert_allclose(values, archived["profiles"]["nominal"][key], rtol=1e-10, atol=1e-8)
        for estimates in case["axial_pairs"]["0.9"]["interval"].values():
            assert estimates["maximum"] < 0
    fine = record["cases"][-1]["profiles"]["nominal"]
    assert fine["transverse_estimate_s_inv"][near] < 0 < fine["normal_compression_s_inv"][near]
    assert fine["minimum_midplane_donor_phi"][far] > .99
    assert fine["both_expand_fraction"][far] == pytest.approx(1)
