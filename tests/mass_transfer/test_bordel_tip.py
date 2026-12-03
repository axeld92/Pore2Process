"""Independent analytical and sampling checks for the literature cap benchmark."""
from pathlib import Path

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film import bordel_tip as tip


def test_velocity_matches_derivatives_of_published_streamfunction():
    # In axial/cylindrical coordinates the author's convention is u_x=-psi_q/q, u_q=psi_x/q.
    def psi(x, q):
        r = np.sqrt(x**2+q**2)
        return ((2*tip.US-tip.UB)/2*(tip.RF/r-1)*q**2
                + tip.US/(2*tip.RC**2)*(1-(tip.RF/r)**5)*q**4)

    theta = np.array([.003, .15, .51, 1.08])
    radius = tip.RF + np.array([.2, .8, 20., 40.])*tip.UM
    x, q = radius*np.cos(theta), radius*np.sin(theta)
    step = 1e-23
    axial = -np.imag(psi(x, q+1j*step))/(step*q)
    crossflow = np.imag(psi(x+1j*step, q))/(step*q)
    full = tip.velocity(x, .6*q, .8*q)
    np.testing.assert_allclose(full, np.column_stack((axial, .6*crossflow, .8*crossflow)), atol=6e-15)
    np.testing.assert_allclose(tip.velocity(tip.RF, 0., 0.), 0., atol=5e-15)
    np.testing.assert_allclose(tip.velocity(radius, 0., 0.)[:, 0], (2*tip.US-tip.UB)*(1-tip.RF/radius), atol=5e-15)


def test_strain_reference_and_exact_face_reconstruction():
    # Eq. 31 for surface velocity and Eq. 35 for continuity give normal stretching at the pole.
    assert tip.exact_stretch(0, 0, secant=False) == pytest.approx((2*tip.US-tip.UB)/tip.RF)
    s = np.array([0., 1., 40., 80.])*tip.UM
    theta = s/tip.RF
    direction = np.column_stack((np.cos(theta), -np.sin(theta), np.zeros_like(theta)))
    for d in (.8*tip.UM, 20.*tip.UM):
        points = (tip.RF+d)*direction
        np.testing.assert_allclose(np.sum(tip.velocity(*points.T)*direction, axis=1)/d,
                                   tip.exact_stretch(s, d, secant=True), rtol=1e-10)
    truth = tip.read_json(tip.RECORD)['reference']
    for rate in truth['exact_face_control_s_inv'].values():
        np.testing.assert_allclose(rate, truth['layer_s_inv'], rtol=5e-6)


def test_liquid_reconstructions_do_not_use_invented_gas_velocities():
    x, y, moments = tip.native_moments(176, .3)
    base = tip.cap.cap_frame(x, y, moments, 176)[0]
    pair = tip.nose_strain.axial_pair(x, y, moments, tip.RF/tip.cap.H, tip.cap.H, tip.cap.U, .9)
    moments[moments[..., 0] <= .5, 2:] = 42.
    changed = tip.cap.cap_frame(x, y, moments, 176)[0]
    for key in ('ut_U0', 'un_U0', 'duz_dz_H_U0'):
        np.testing.assert_array_equal(base[key], changed[key])
    exact = tip.exact_stretch(0., np.array([0., tip.LAYER]), secant=False)
    for estimate in tip.liquid_side_tip(x, y, moments, 176, pair).values():
        np.testing.assert_allclose(estimate, exact, rtol=.00035)


def test_moving_tip_replays_individual_alignments_from_the_record():
    record = tip.read_json(tip.RECORD)
    assert record['source_sha256'] == tip.sha(Path(tip.__file__))
    finest = record['grids'][-1]
    check = tip.moving(finest['n'], tip.PHASES[::8])
    for method in ('normal', 'continuity'):
        np.testing.assert_allclose(check['tip_by_initial_offset_s_inv'][method],
                                   finest['moving']['tip_by_initial_offset_s_inv'][method][::8], atol=1e-7)
    assert all(row['moving']['tip_compression_count']['continuity'] == 0 for row in record['grids'])
    assert finest['moving']['normal']['min'][0] < 0 < finest['moving']['known_motion']['normal']['min'][0]
    truth = record['reference']['layer_s_inv'][0]
    assert finest['stationary']['smooth_extension']['normal']['mean'][0] == pytest.approx(truth, rel=.001)
