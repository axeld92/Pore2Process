"""Independent checks on the native wall diagnostics used in the moving-film study."""
import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film.assessment import REFERENCE, paired
from examples.mass_transfer.taylor_oxygen.moving_film.wall import (
    X_OVER_H, sample_sections, time_mean, velocity_diagnostics,
)
from pore2process_demo.io import read_json


def test_shear_and_film_thickness_for_known_wall_profiles():
    y = (np.arange(10) + .5)*2e-6
    thickness = 10.6e-6
    phase = np.clip(.5 + (thickness-y)/5e-6, 0., 1.)[None, :]
    slope = 3500.
    for curvature in (0., -6.0e7):
        ux = (slope*y + curvature*y*y)[None, :]
        diag = velocity_diagnostics(y, phase, ux)
        assert diag["gap_um"][0] == pytest.approx(thickness*1e6)
        assert diag["shear_quadratic_s_inverse"][0] == pytest.approx(slope)
        assert diag["shear_linear_s_inverse"][0] == pytest.approx(slope + curvature*y[0])
        assert diag["liquid_centres"][0] == 5
        assert diag["centres_above_phi90"][0] == 4
        if curvature == 0.:
            assert diag["half_gap_axial_speed_m_s"][0] == pytest.approx(slope*thickness/2)


def test_underresolved_liquid_does_not_borrow_the_gas_velocity():
    y = np.array([1., 3., 5.])*1e-6
    diag = velocity_diagnostics(y, np.array([[.95, .45, .03]]), np.array([[.02, 3., 3.]]))
    assert diag["liquid_centres"][0] == 1
    assert np.isnan(diag["shear_quadratic_s_inverse"][0])
    assert np.isnan(diag["half_gap_axial_speed_m_s"][0])


def test_wall_columns_follow_displaced_centroid_without_y_averaging():
    x = (np.arange(45)-5.25)/40
    data = np.zeros((len(x), 12, 5))
    data[..., 0] = 1.
    data[..., 2] = 5*x[:, None] + np.arange(12)
    phase, ux = sample_sections(x, data, .5)
    assert np.all(phase == 1.)
    np.testing.assert_allclose(ux, .5*(5*X_OVER_H[:, None] + np.arange(12)), atol=1e-13)
    with pytest.raises(ValueError, match="bracket"):
        sample_sections(x[10:], data[10:], .5)


def test_unequal_time_steps_average_over_the_same_exposure():
    t = np.array([1.84, 1.90, 1.99, 2.12, 2.16])
    assert time_mean(t, 5*t-3) == pytest.approx(7.)
    with pytest.raises(ValueError, match="bracket"):
        time_mean(t[1:], t[1:])


def test_flux_comparison_weights_each_moving_region_by_its_own_area():
    oxygen = read_json(REFERENCE/"oxygen_n40.json")
    for state in ("moving", "frozen"):
        calculated = paired(oxygen, state)
        for method in ("continuity", "normal"):
            regions = oxygen["cases"][f"{state}_{method}_0.1"]["regions"]
            nose, film = (regions[name] for name in ("nose","wall_film"))
            ratio = (film["integrated_uptake_m2"]*nose["mean_arclength_m"] /
                     (nose["integrated_uptake_m2"]*film["mean_arclength_m"]))
            assert calculated[method]["film_excess_percent"] == pytest.approx(100*(ratio-1), abs=1e-10)
    oxygen["cases"]["frozen_normal_0.1"]["frozen_at_age_s"] = None
    with pytest.raises(ValueError, match="frozen oxygen control"):
        paired(oxygen, "frozen")
