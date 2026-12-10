import json
import math
import numpy as np
import pytest
from examples.mass_transfer.wild_column.free_rise import check,matching,results,run
from examples.mass_transfer.wild_column import run as base

def test_no_held_out_measurement_in_flow_or_transport_inputs(monkeypatch):
    original=base.read
    def without_kla(path):
        a=original(path)
        if path==base.EVIDENCE:del a['fig8']
        return a
    monkeypatch.setattr(base,'read',without_kla)
    c=base.conditions()[1]
    assert c['diameter_m']==pytest.approx(run.D)
    for n in ('v_side_6','v_inline_6','v_stagger_n80','v_mixed_6','v_mixshort_6'):
        q=run.case(n);r=np.array([v[3] for v in q['centres']]);frac=(4*math.pi/3*(r**3).sum())/q['width']**3
        assert frac==pytest.approx(c['gas_fraction'])
        assert 2*(r**3).sum()/(r**2).sum()==pytest.approx(1.)
        assert 'slip' not in q

def test_flux_interpolant_is_solenoidal_and_periodic():
    rng=np.random.default_rng(312);n=12;L=2.3;f=matching.project_faces(rng.normal(size=(n,n,n,3)))
    x=rng.uniform(-2*L,3*L,(32,3));eps=2e-7
    div=sum((matching.sample_faces(f,x+e*eps,L)[:,j]-matching.sample_faces(f,x-e*eps,L)[:,j])/(2*eps) for j,e in enumerate(np.eye(3)))
    assert np.max(abs(div))<1e-7
    assert matching.sample_faces(f,x+L,L)==pytest.approx(matching.sample_faces(f,x,L),abs=1e-12)

def test_true_diffusion_and_mass_balance():
    exact=results.exact_control()
    assert exact['true_inventory_end']>0 and exact['zero_gap_true_late_rate']>exact['finite_gap_late_rate']
    t=.05;k=.11;m=-math.expm1(-k*t)
    b=results.budget(dict(mean=m/t,se=.001),dict(mean=m,se=.0001),t)
    assert b['surface_effective_kLa_per_s']==pytest.approx(k)
    assert b['inventory_effective_kLa_per_s']==pytest.approx(k)
    assert b['difference_standard_errors']==pytest.approx(0,abs=1e-12)

def test_independent_bubble_evidence_is_bracketed():
    obs=results.measured_shape(run.D*1000)
    assert obs['speed_m_s']['interpolated']==pytest.approx(.36,abs=.003)
    assert obs['aspect']['interpolated']==pytest.approx(1.74,abs=.02)
    with pytest.raises(ValueError,match='Extrapolation'):results.measured_shape(2.1)

def test_archived_comparison_and_failed_original_control():
    folder=run.HERE/'reference';audit=check.audit(folder);data=json.loads((folder/'summary.json').read_text())
    for name in ('v_side_6','v_inline_6','v_stagger_6'):
        assert abs(data['oxygen'][name]['original_budget']['difference_standard_errors'])>5
        assert abs(data['oxygen'][name]['budget']['difference_standard_errors'])<4
        assert data['oxygen'][name]['samples']['matched_advection']['hits']==0
    assert audit['number_of_particle_experiments']>=50
    assert not audit['accepted_as_column_prediction']
    assert audit['largest_pair_gas_volume_drift']<.005
    assert data['native_flow']['still']['max_observed_liquid_speed_m_s']>.1
