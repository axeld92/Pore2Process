"""Regression checks for oxygen inventories and velocities on a moving interface."""
from copy import deepcopy

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.moving_film import oxygen_ale, oxygen_check, oxygen_inclination, oxygen_study
from pore2process_demo.io import read_json


def test_measured_taper_preserves_the_raw_relative_velocity_beyond_its_depth():
    tr = oxygen_study.sheet(.2,expansion=0.,velocity=(.18,.07))
    for frame in tr.frames:
        frame.u_outer[...,1] = .10
    length = 2e-6
    observed = []
    for trajectory,expected in ((tr,.03),(tr.freeze(1e-4),.10)):
        t0,t1 = trajectory.times[[0,-1]]
        left,right = trajectory.at(t0),trajectory.at(t1)
        midway = trajectory.at(.5*(t0+t1))
        w = (right.xy-left.xy)/(t1-t0)
        wn = (right.normal-left.normal)/(t1-t0)
        op = oxygen_ale.Operator(midway,w,wn,1e-6,tr.n,tr.join,2e-9,"normal",length,True,2,True)
        np.testing.assert_allclose(op.raw_residual,expected,atol=1e-13)
        # With planar parallel faces their area equals the gas-face area at every depth.
        averaged = op.qn/op.gas_area[:,None]
        target = expected*np.minimum(1.,tr.n/length)
        np.testing.assert_allclose(averaged,np.broadcast_to(target,averaged.shape),atol=1e-13)
        assert np.count_nonzero(averaged[:,0]) == 0
        observed.append(averaged[:,-1])
    np.testing.assert_allclose(observed[1]-observed[0],.07,atol=1e-13)


def test_uniform_zero_flux_and_unequal_cell_volumes_on_a_translating_sheet():
    tr = oxygen_study.sheet(.2)
    case = oxygen_study.do_case(tr,fresh=.37,gas_active=False)
    assert case["peak_relative_cell_volume_change"] == pytest.approx(.24,rel=1e-11)
    assert case["peak_gcl_error_fraction_of_cell_volume"] < 1e-12
    assert case["budgets_m2"][0] == 0.
    assert case["gas_mesh_tangent_rms_m_s"] > .18
    assert case["gas_mesh_normal_rms_m_s"] == pytest.approx(.07)
    np.testing.assert_allclose(case["concentration_bounds"],.37,atol=1e-11,rtol=0.)
    oxygen_check.check_budget(case)


def test_transverse_projection_restores_material_intersection_velocity_on_tilted_plane():
    # A liquid moving purely along z at U on rho = n + beta*z - beta*U*t = 0
    # has zero 3D relative normal velocity. The midplane intersection moves at beta*U.
    beta,uz=.3,.05
    speed=beta*uz
    tr=oxygen_study.sheet(.2,expansion=0.,velocity=(0.,speed))
    for frame in tr.frames:
        frame.u_outer[...,1]=0.
        correction=np.full(frame.u_outer.shape[:2],beta*uz)
        oxygen_inclination.add_projected_velocity(frame,correction)
    first,last=tr.frames[0],tr.frames[-1]
    w=(last.xy-first.xy)/(tr.times[-1]-tr.times[0])
    op=oxygen_ale.Operator(tr.at(.0001),w,np.zeros_like(w),1e-6,tr.n,tr.join,2e-9,
                           "normal",2e-6,True,2,True)
    np.testing.assert_allclose(op.raw_residual,0.,atol=2e-15)
    np.testing.assert_allclose(op.qn,0.,atol=1e-20)


def test_corrupted_layer_inventory_is_detected_even_if_the_total_agrees():
    record = read_json(oxygen_check.REFERENCE/"oxygen_n40.json")
    case = deepcopy(record["cases"]["moving_normal_0.1"])
    delta = .01*case["budget_scale_m2"]
    case["final_fine_mass_m2"] -= delta
    case["final_bulk_mass_m2"] += delta
    with pytest.raises(ValueError,match="independent fine and bulk"):
        oxygen_check.check_budget(case)


def test_compact_oxygen_results_and_native_input_identity():
    records = sorted(oxygen_check.REFERENCE.glob("oxygen_*.json"))
    assert {"oxygen_controls.json","oxygen_n40.json"}.issubset({p.name for p in records})
    for path in records:
        oxygen_check.check_record(path)
