"""Check one-sided velocity differences independently of gas velocities and the two original closures."""
from pathlib import Path

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film.nose_refinement import liquid_side as liquid


@pytest.mark.parametrize('slope', [-1.2, 1.2])
def test_oblique_liquid_stencils_recover_signed_strain_and_ignore_excluded_cells(slope):
    cells = 176
    x = (np.arange(-23, 33)+.37)/cells
    y = (np.arange(-23, 33)+.19)/cells
    normal, tangent = np.array([.8, .6]), np.array([.6, -.8])
    xy = np.arange(-4, 5)[:, None]*tangent/cells
    field = dict(x_H=xy[:, 0], y_H=xy[:, 1],
                 normal_xy=np.tile(normal, (len(xy), 1)), tangent_xy=np.tile(tangent, (len(xy), 1)))
    distance = x[:, None]*normal[0]+y*normal[1]
    phase = .5*(1+np.tanh(cells*distance/2))
    quality = np.searchsorted(liquid.FRACTIONS, phase, side='right')
    moments = np.zeros((*phase.shape, 5))
    translation = np.array([.31, -.18])
    moments[..., 2:4] = translation+distance[..., None]*(slope*normal+.4*tangent)
    moments[..., 4] = -.2/cells
    fraction = .99
    clean = liquid.sample_liquid(x, y, moments, quality, field, cells, fraction)
    moments[quality < 3, 2:] = 1e9
    changed = liquid.sample_liquid(x, y, moments, quality, field, cells, fraction)
    for actual, expected in zip(changed, clean, strict=True):
        np.testing.assert_array_equal(actual, expected)
    for degree in (1, 2):
        for anchored in (False, True):
            frame_speed = .25
            wn = np.full(len(xy), (translation-[frame_speed, 0.])@normal)
            fitted, diag = liquid.fit_profile(clean, field, cells, frame_speed, wn, degree, anchored)
            np.testing.assert_allclose(fitted['un_U0'], wn[:, None]+slope*liquid.cap.ETA, atol=1e-13)
            np.testing.assert_allclose(diag['measured_s_inv'], slope*liquid.cap.U/liquid.cap.H, atol=1e-8)
            np.testing.assert_allclose(diag['fitted_s_inv'], diag['measured_s_inv'], atol=1e-8)
    quality[:] = 0
    with pytest.raises(ValueError, match='Incomplete liquid-only coverage'):
        liquid.sample_liquid(x, y, moments, quality, field, cells, fraction)


def test_square_duct_liquid_measurements_replay_with_a_fixed_phase_width():
    record = liquid.read_json(liquid.RECORD)
    assert record['source_sha256'] == liquid.sha(Path(liquid.__file__))
    assert record['phase_masks_sha256'] == liquid.sha(liquid.MASKS)
    previous = liquid.read_json(liquid.local.REFERENCE/'summary.json')
    case = 'n88_r2_w8'
    target = next(row for row in record['square_cases'] if row['case'] == case)
    with np.load(liquid.MASKS) as masks:
        result = liquid.square_case(case, masks, next(row for row in previous['cases'] if row['name'] == case))
    assert liquid.nose_strain.matches_record(result, target)
    for row in record['square_cases']:
        low, high = [row['original'][method]['nose_mm_s'] for method in ('continuity', 'normal')]
        for fit in row['liquid_only']:
            assert fit['measured_stretch_range_s_inv'][0] > 0
            assert fit['measured_stretching_fraction'] == pytest.approx(1.)
            assert abs(fit['nose_mm_s']-low) < abs(fit['nose_mm_s']-high)


def test_one_sided_reconstruction_recovers_bordel_nose_flux_at_matched_scalar_spacing():
    record = liquid.read_json(liquid.RECORD)
    reference = liquid.read_json(liquid.bordel_oxygen.RECORD)
    expected = reference['analytical_velocity_runs'][0]['methods']['normal']['first_80um']
    assert reference['analytical_velocity_runs'][0]['dr_um'] == .1
    np.testing.assert_array_equal([run['offset'] for run in record['bordel_controls']], liquid.tip.PHASES[::4])
    for run in record['bordel_controls']:
        for row in run['liquid_only']:
            assert row['oxygen_dr_um'] == .1
            assert row['nose_mm_s'] == pytest.approx(expected, rel=.001)
            assert row['fitted_layer_stretch_s_inv'] > 0
