import numpy as np
import pyvista as pv
import pytest

from pore2process_demo.io import read_json, sha
from examples.mass_transfer.taylor_oxygen.whole_bubble import study, surface, transport


def test_normal_layer_matches_five_independent_solutions():
    for case in study.exact_controls().values():
        errors = [row['relative_error'] for row in case['refinement']]
        assert errors[0] > errors[1] > errors[2]
        assert errors[1] < .0012
        assert errors[2] < .0005
        assert max(row['column_budget'] for row in case['refinement']) < 1e-12


def test_material_surface_has_spherical_volume_and_both_curvatures():
    sphere = pv.Icosphere(radius=1., nsub=3)
    normals = surface.unit(sphere.points.astype(float))
    radius = .33
    tri = sphere.faces.reshape(-1, 4)[:, 1:]
    areas, k, g, gap, volume = surface.geometry(tri, radius*normals, normals)
    assert areas.sum() == pytest.approx(4*np.pi*(radius*surface.H)**2, rel=.006)
    assert volume == pytest.approx(4*np.pi*radius**3/3, rel=.01)
    np.testing.assert_allclose(k, 2/(radius*surface.H))
    np.testing.assert_allclose(g, 1/(radius*surface.H)**2)
    assert gap.min() >= (.5-radius)*surface.H-1e-12
    with pytest.raises(ValueError, match='turned over'):
        surface.geometry(tri[:, ::-1], radius*normals, normals)


def test_all_four_faces_and_corners_have_exclusive_uptake_weights():
    positions = [[.73, .03, .01], [.49, .21, .1], [-.6, .15, .12]]
    expected = [0, 1, 4]
    for i in range(8):
        azimuth = i*np.pi/4
        positions.append([0., .3*np.cos(azimuth), .3*np.sin(azimuth)])
        expected.append(2+i%2)
    vertices = np.repeat(positions, 3, axis=0)
    faces = np.arange(len(vertices)).reshape(-1, 3)
    cover = transport.weights(vertices, faces, np.full(len(surface.THETA), .6), [-.4, .4], 22.5, 4)
    np.testing.assert_array_equal(cover[:-1], np.eye(5)[expected].T)


def test_moving_interface_keeps_its_normal_speed_and_only_liquid_tangential_donors(tmp_path):
    n = 32
    x = (np.arange(4*n)-2*n)/n
    times = np.array([0., .25])
    frames = []
    for i, t in enumerate(times):
        raw = np.empty((4*n, n, n, 4), dtype='<f8')
        raw[..., 0] = np.clip(.5+3*(x[:, None, None]-.25*t), 0., 1.)
        raw[..., 1:] = np.where((raw[..., 0] > .5)[..., None], [.75, -.11, .19], [90., 80., 70.])*(.36/n)
        path = tmp_path/f'field{i}.bin'
        raw.tofile(path)
        frames.append(surface.Frame(path, n, 2*n, 0.))
    flow = surface.Timeline(times, frames)
    t = .13
    positions = np.array([[0., .03, -.12], [.02, -.09, .15]])
    at_surface, _ = flow.project(t, positions)
    np.testing.assert_allclose(at_surface[:, 0], .25*t)
    np.testing.assert_allclose(flow.at(t, at_surface, 'velocity'), np.tile([.25, -.11, .19], (2, 1)))


def test_tracked_square_channel_budget_and_two_volume_conventions():
    record = read_json(study.PUBLISHED)
    assert record['source_sha256'] == {name: sha(study.HERE/name) for name in record['source_sha256']}
    assert record['cases']['moving64']['provenance']['volume_sha256'][-1] == record['cases']['frozen64']['provenance']['terminal_sha256']
    for key, case in record['cases'].items():
        b = case['uptake']
        regions = list(b['regions'].values())
        assert sum(r['fraction'] for r in regions) == pytest.approx(1.)
        assert sum(r['area_mm2'] for r in regions) == pytest.approx(b['total_area_mm2'])
        assert sum(r['conductance_m3_s'] for r in regions) == pytest.approx(b['total_conductance_m3_s'], abs=1e-20)
        for r in regions:
            assert r['area_mm2']*r['mean_flux_mm_s']*1e-9 == pytest.approx(r['conductance_m3_s'], abs=1e-21)
        for four in b['split_within_each_body_region'].values():
            np.testing.assert_allclose(four, [.25]*4, atol=.005)
        assert b['regions']['nose']['mean_flux_mm_s'] == pytest.approx(1.9)
        c1, c2 = b['mean_bulk_saturation']
        dt = np.diff(record['scenario']['exposure_interval_s'])[0]
        assert b['cell_volume_m3']*(c2-c1)*b['liquid_holdup']/dt == pytest.approx(b['total_conductance_m3_s'], abs=1e-20)
        assert -np.log((1-c2)/(1-c1))/dt == pytest.approx(b['kLa_liquid_volume_s_inv'])
        assert b['kLa_total_volume_s_inv'] == pytest.approx(b['liquid_holdup']*b['kLa_liquid_volume_s_inv'])
        assert all(row['open_edges'] == 0 and abs(row['tracked_area_relative_difference']) < .01 for row in case['geometry'])
        assert case['layer']['maximum_relative_column_budget'] < 1e-11
        assert case['layer']['maximum_outer_concentration'] < .001
        if case['moving']:
            assert len(case['provenance']['volume_sha256']) == 11
            assert b['meridian_wall_film_mm_s'] == pytest.approx(case['separate_moving_meridian_ale_mm_s'], rel=.02)
    example = record['example_conversion']
    b = record['cases']['moving64']['uptake']
    assert sum(example['rate_ng_s'].values()) == pytest.approx(b['total_conductance_m3_s']*8.26e9)
    assert example['total_pg_in_window'] == pytest.approx(example['total_ng_s']*1e3*dt)
    assert b['regions']['corners']['mean_distance_to_nearest_wall_um'] > b['regions']['wall_film']['mean_distance_to_nearest_wall_um']
    assert b['mean_bulk_saturation'][1]*b['liquid_volume_m3'] == pytest.approx(
        b['unadjusted_inventory_at_end_m3']+b['fitted_nose_dose_minus_computed_m3'], abs=1e-23)
    controls = record['cases']['moving64']['sensitivities']
    for key in ('coarser_normal_grid', 'finer_normal_grid', 'coarser_surface', 'half_tracking_step',
                'velocity_at_0p63um', 'every_second_native_observation'):
        assert controls[key]['kLa_total_volume_s_inv'] == pytest.approx(b['kLa_total_volume_s_inv'], rel=.01)
    for cut in (s for key, s in controls.items() if key.startswith('wall_sector_')):
        assert cut['kLa_total_volume_s_inv'] == pytest.approx(b['kLa_total_volume_s_inv'], rel=1e-10)
