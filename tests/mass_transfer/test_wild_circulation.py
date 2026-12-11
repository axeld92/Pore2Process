import gzip
import json
import math

import numpy as np
import pytest

from examples.mass_transfer.wild_column.circulation import check,report,run


def test_inputs_use_only_diameters_and_air_feed():
    data=run.figures()
    assert set(data)=={'fig4','fig5_high'}
    for name in (report.PRIMARY,'clean_hist_n18','immobile_fluxweighted_sato_n18'):
        stripped=run.inputs(name,data)
        changed=run.inputs(name,{**data,'fig7':{'gas_fraction':.9},'fig8':{'kla':123.}})
        assert stripped==changed
        assert set(stripped).isdisjoint({'holdup','target','gas_fraction','residence','kla'})
        assert stripped['feed']==.0059
    assert run.d32(data)==pytest.approx(.0016681,rel=.0001)
    q=run.inputs(report.PRIMARY)
    assert q['Uref']==pytest.approx(.36752,rel=.0001)
    assert q['liquid']/(math.pi*(q['column']/2)**2)==pytest.approx(.08488264)
    assert q['feed']*math.pi*(q['column']/2)**2*1e6==pytest.approx(4.1704642)


def test_target_uses_aerated_denominator():
    q=run.inputs(report.PRIMARY)
    o=report.target(dict(y_frame=[100,0],y_domain=[0,.1],centres=[[0,75]],upper_text_value=.026,uncertainty='unresolved'),q)
    assert o['gas_fraction']==pytest.approx(.025)
    assert o['implied_gas_m3']==pytest.approx(.025/.975*q['liquid'])
    assert o['implied_residence_s']*o['feed_m3_s']==pytest.approx(o['implied_gas_m3'])
    assert o['implied_gas_speed_m_s']==pytest.approx(q['feed']/.025)


def test_drag_branches_have_expected_steady_force_and_release_distribution():
    h=run.inputs('immobile_hist_n18');scaled=run.inputs('immobile_scaled_n18')
    f=run.inputs('immobile_fluxweighted_n18')
    for (d,w),(df,wf) in zip(h['bins'],f['bins']):
        assert d==df
        assert wf==pytest.approx(w*run.terminal(d,3))
    di,we=np.array(scaled['bins']).T
    assert np.sum(we*di**3)/np.sum(we*di**2)==pytest.approx(run.d32(run.figures()))
    water=run.P['water'];g=water['gravity']*(1-water['air_density']/water['density'])
    for d in (.0003,.0011,run.d32(run.figures()),.0025):
        for b in (1,2,3):
            u=run.terminal(d,b)
            assert .75*run.tomiyama(d,u,b)*u**2/d==pytest.approx(g)
    assert run.terminal(run.d32(run.figures()),3)<run.terminal(run.d32(run.figures()),1)


def test_quadratic_drag_trajectory_and_expanding_surface():
    q=run.inputs('primary_nocoupling_n18');tau,z,u=report.still_reference(q);t=np.array([.03,.1,.2]);eps=1e-6
    height=q['liquid']/(math.pi*(q['column']/2)**2)
    assert z(0)==pytest.approx(0)
    assert (z(t+eps)-z(t-eps))/(2*eps)==pytest.approx(u(t),abs=1e-9)
    assert z(tau)==pytest.approx(height+q['feed']*tau)
    fixed=report.still_reference({**q,'fixed_height':1})[0]
    assert fixed<tau


def test_post_detachment_sensitivity_uses_an_independent_experiment():
    q=run.inputs(report.PRIMARY);r=report.release_sensitivity(q)
    t,_,_=report.still_reference({**q,'fixed_height':1})
    assert t==pytest.approx(r['original_flight_s'])
    assert r['example_accelerations_m_s2']==[9.3,9.8]
    assert min(r['extra_flight_s'])>.012 and max(r['extra_flight_s'])<.015


def test_verified_native_archives_and_balance_detects_missing_gas():
    a=check.audit()
    assert a['gas_balance_passed'] and not a['column_holdup_recovered']
    records=json.loads(gzip.decompress((report.REF/'records.json.gz').read_bytes()))
    r=records[report.PRIMARY];h=report.array_dict(r['history']);h['gas_m3'][100]+=1e-8
    with pytest.raises(ValueError,match='Gas volume balance'):
        check.verify_ledgers(h,r['identity']['case'])
