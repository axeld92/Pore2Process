"""Transient spherical diffusion and recovery of uptake from sampled cap velocities."""
from pathlib import Path

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film import bordel_oxygen as bench


def test_polar_solver_recovers_transient_diffusion_outside_a_still_sphere():
    # For a unit surface step the external solution is R/r * erfc((r-R)/(2 sqrt(Dt))).
    d, t1, t2 = bench.oxygen.D, bench.oxygen.T1, bench.oxygen.T2
    exact = 1000*(d/bench.tip.RF + 2*np.sqrt(d/np.pi)/(np.sqrt(t2)+np.sqrt(t1)))
    errors = []
    for dr in (.1, .05):
        rates = bench.spherical_reference(dr, 2., with_flow=False)['mm_s']
        assert rates['first_2um'] == pytest.approx(rates['first_80um'], abs=1e-12)
        errors.append(abs(rates['first_2um']-exact))
    assert 3.8 < errors[0]/errors[1] < 4.1
    assert errors[1]/exact < .002


def test_exact_velocity_agrees_with_independent_polar_transport():
    record = bench.read_json(bench.RECORD)
    assert record['source_sha256'] == bench.sha(Path(bench.__file__))
    assert record['flow_reference_sha256'] == bench.sha(bench.tip.RECORD)
    assert record['oxygen_solver_sha256'] == bench.sha(Path(bench.oxygen.ale.__file__))
    reference = record['axisymmetric_reference']
    fine = reference[-1]['mm_s']
    direct = record['analytical_velocity_runs'][-1]['methods']
    for region in bench.REGIONS:
        rate = np.array([grid['mm_s'][region] for grid in reference])
        changes = abs(np.diff(rate))
        assert np.all(changes[:-1] > 3.8*changes[1:])
        assert changes[-1] < .001
        assert record['larger_domain_reference']['mm_s'][region] == pytest.approx(reference[1]['mm_s'][region])
        assert direct['continuity'][region] == pytest.approx(direct['normal'][region], abs=5e-7)
        assert direct['continuity'][region] == pytest.approx(fine[region], abs=.001)


def test_paired_oxygen_solves_cover_the_recorded_grid_positions():
    record = bench.read_json(bench.RECORD)
    for spacing in record['by_oxygen_spacing']:
        rows = [row for row in record['sampled_runs'] if row['dr_um'] == spacing['dr_um']]
        np.testing.assert_array_equal([row['start_grid_offset'] for row in rows], bench.tip.PHASES)
        assert bench.tip.nose_strain.matches_record(bench.summarize(rows), spacing['methods'])
    row = record['sampled_runs'][7]
    replay = bench.moving_uptake((row['n'], row['start_grid_offset'], row['dr_um']))
    assert bench.tip.nose_strain.matches_record(replay, row)
