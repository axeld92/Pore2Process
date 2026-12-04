import numpy as np
import pytest

from pore2process_demo.io import read_json, write_json, sha
from examples.mass_transfer.taylor_oxygen.repeated_passages import carrier, prepare, transport


def manufactured_hits(times, rates, eps):
    """One weighted first-hit event per reporting interval plus one surviving stratum."""
    rates=np.asarray(rates)
    loss=np.cumsum(rates*np.diff(times)*transport.TIME_UNIT/eps)
    survival=np.r_[1.,np.exp(-loss)]
    raw=np.zeros((6,len(times),7))
    for r in range(len(raw)):
        raw[r,:,0]=eps*(1+.0002*(r-2))*np.r_[-np.diff(survival),survival[-1]]
        raw[r,:,4]=np.r_[times[1:],-1.]
    return raw


def test_each_pass_uses_its_own_initial_deficit_and_duration():
    eps=.79
    times=1.875+np.r_[0.,np.cumsum([6.,7.,7.5,6.5,6.7,7.1,7.0,6.9,6.8])]
    rates=np.array([3.1,2.6,2.1,1.7,1.1,.75,.75,.75,.75])
    raw=manufactured_hits(times,rates,eps)
    rec=transport.forward(raw,times,eps)
    np.testing.assert_allclose([v['kLa_cell_s_inv']['mean'] for v in rec['passages']],rates,atol=1e-12)
    assert rec['whole_run_kLa_cell_s_inv']['mean']==pytest.approx(np.average(rates,weights=np.diff(times)))
    assert rec['late']['decision']=='decline exceeds tolerance'
    assert rec['maximum_log_budget_error']<1e-15
    constant=transport.forward(manufactured_hits(times,np.full(9,2.5),eps),times,eps)
    assert constant['late']['decision']=='within tolerance'
    gains=[row['gain_in_saturation']['mean']/row['duration_ms'] for row in constant['passages']]
    assert np.all(np.diff(gains)<0)
    rising=transport.forward(manufactured_hits(times,rates[::-1],eps),times,eps)
    assert rising['late']['decision']=='increase exceeds tolerance'
    zero=transport.forward(manufactured_hits(times,np.zeros(9),eps),times,eps)
    assert zero['late']['decision']=='unresolved'
    assert zero['late']['late_relative_to_first_and_middle'][0]['change'] is None


def test_analytic_reflecting_film_recovers_its_late_exponential_rate():
    # Liquid initially empty, one saturated face and one impermeable face.
    thickness, diffusivity = 8e-6, 2e-9
    report_time = np.arange(13) * .004
    wavenumber = (np.arange(80) + .5) * np.pi / thickness
    decay = diffusivity * wavenumber**2
    survival = np.r_[1., np.exp(-np.outer(report_time[1:], decay)) @ (2 / (thickness*wavenumber)**2)]
    exact = np.log(survival[:-1]/survival[1:]) / np.diff(report_time)
    times = report_time / transport.TIME_UNIT
    raw = manufactured_hits(times, exact, 1.)
    history = transport.forward(raw, times, 1.)
    assert history['late']['decision']=='within tolerance'
    np.testing.assert_allclose(history['late']['block_kla'][-1]['mean'],decay[0],rtol=1e-6)
    assert exact[0]>1.5*decay[0]


def test_circular_centroid_crossings_count_each_complete_period_once():
    n=32
    steps=np.arange(0,100001,100)
    time=steps*.36/n**2
    speed=.62
    pos=(.3+time*speed+2.)%4.-2.
    history=np.rec.fromarrays([steps,n*pos],names='step,centre_x')
    times=carrier.crossings(n,history,4)
    np.testing.assert_allclose(times,carrier.first.START+4*np.arange(5)/speed)
    with pytest.raises(ValueError,match='covered'):
        carrier.crossings(n,history,20)


def test_backward_slug_average_uses_only_the_specified_liquid_region():
    raw=np.zeros((6,6,7))
    raw[:,:,0]=np.array([.1,.1,.15,.15,.1,.2])
    raw[:,:,4]=np.array([1.,-1.,1.,1.,-1.,-1.])
    raw[:,:,6]=[1.,1.,1.,1.,0.,0.]
    raw[:,2:4,2]=.40
    result=transport.backward(raw,np.array([0.,7.]),.8)
    assert result['core_saturation']['mean']==pytest.approx(.5)
    assert result['outer_saturation']['mean']==pytest.approx(1.)
    assert result['slug_saturation']['mean']==pytest.approx(.8)
    assert result['bulk_saturation']['mean']==pytest.approx(.5)
    assert result['fraction_of_oxygen_in_slug']['mean']==pytest.approx(1.)
    assert transport.critical(19,.975)==pytest.approx(2.4334402)


def test_connected_bubble_distance_is_independent_of_periodic_wrapping(tmp_path):
    n,m=32,4
    box=prepare.grid.Box(m)
    times=np.arange(0.,18.)
    centres=.21+.5*times
    frames=[dict(t_star=t,centre_x_lu=n*((x+2.)%4.-2.)) for t,x in zip(times,centres,strict=True)]
    (tmp_path/'grid.txt').write_text('4 2 18 1 17\n0 .5 1\n'+' '.join(map(str,times))+'\n')
    write_json(tmp_path/'geometry.json',{'m':m})
    # The constant offset of an asymmetric sharp bubble cancels between crossings.
    g=.1+.015*box.nodes[:,0]
    np.broadcast_to(g[box.corners],(len(times),box.nc,4)).astype('<f8').tofile(tmp_path/'gas.bin')
    rec=prepare.principal_motion(tmp_path,dict(n=n,frames=frames,crossings_star=[1.,9.,17.]))
    np.testing.assert_allclose(rec['principal_travel_H_at_crossings'],[0.,4.,8.])
    assert rec['max_period_distance_error_fraction']<1.e-12


def test_published_no_reset_budgets_mixing_and_analytic_control():
    rec=read_json(carrier.HERE/'reference/summary.json')
    runs=rec['runs']
    for role in ('moving_40','moving_32','held_48','held_long'):
        v=runs[role]; history=v['result']; rows=history['passages']; eps=v['liquid_fraction']
        c=np.r_[0.,[r['bulk_saturation']['mean'] for r in rows]]
        assert np.all(np.diff(c)>0) and c[-1]<1.
        assert len(rows)==v['passages'] and history['maximum_log_budget_error']<1e-12
        # Averages of per-replica logarithms differ slightly from the logarithm of the mean.
        dt=np.array([r['duration_ms']*.001 for r in rows])
        estimated=eps*np.log((1-c[:-1])/(1-c[1:]))/dt
        np.testing.assert_allclose(estimated,[r['kLa_cell_s_inv']['mean'] for r in rows],rtol=.005)
        assert history['late']['decision'] in ('within tolerance','decline exceeds tolerance','unresolved')
    m=runs['moving_mix_10']
    assert 0<m['result']['slug_saturation']['mean']<1
    assert m['mode']=='backward' and m['passages']==10
    assert rec['field']['integrated_liquid_saturation']==pytest.approx(m['result']['bulk_saturation']['mean'])
    assert rec['field']['sha256']==sha(carrier.HERE/'reference/oxygen_after_ten_passages.vti')
    sphere=runs['sphere']; expected=rec['grids'][sphere['grid']]['analytic_interval_kLa']
    for s,x in zip(sphere['result']['passages'],expected,strict=True):
        record=s['kLa_cell_s_inv']
        assert abs(record['mean']-x)<4*record['se']
    for inventory in rec['independent_inventories'].values():
        assert abs(inventory['difference'])<4*inventory['combined_se']
    for role in ('moving_32_zero_D','moving_40_zero_D','held_zero_D','held_long_zero_D'):
        assert runs[role]['result']['gas_hits']==0
    for role in ('moving_32','moving_40'):
        grid=rec['grids'][runs[role]['grid']]
        assert len(grid['principal_travel_H_at_crossings'])==runs[role]['passages']+1
        assert grid['max_period_distance_error_fraction']<.02
        assert len(rec['native_flows'][role]['phase_gas_volume_H3_at_crossings'])==runs[role]['passages']+1
    assert rec['protocol_sha256']==sha(carrier.HERE/'protocol.toml')
    assert rec['source_sha256']=={p.name:sha(p) for p in carrier.HERE.glob('*.py')}
