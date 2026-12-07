import numpy as np
import pytest

from pore2process_demo.io import read_json, sha, write_json
from examples.mass_transfer.taylor_oxygen.conserved_passages import diagnostics, series


def test_live_crossing_waits_for_complete_fields_and_keeps_physical_velocity(tmp_path,monkeypatch):
    n,scale=4,2
    source=tmp_path/'native'
    source.mkdir()
    ticks=np.arange(145)
    t=ticks*.36*scale/n**2
    centre=n*((t+2.)%4.-2.)
    gas=np.full(len(t),n**3)
    history=np.c_[ticks,gas,centre,np.zeros(len(t)),np.full(len(t),.02),np.full(len(t),.75),np.full(len(t),.75)]
    np.savetxt(source/'hydro.csv',history,delimiter=',',header='step,gas_volume,centre_x,mean_u,max_speed,min_phi,max_phi',comments='')
    write_json(source/'command.json',dict(n=n,time_step_scale=scale))
    steps=[40,45,100,132,140]
    np.savetxt(source/'observe.txt',steps,fmt='%d')
    field=np.empty((4*n,n,n,4),dtype='<f8')
    field[:]=[.75,.02,-.01,0.]
    def snapshot(step):
        field.tofile(source/f'volume_{step}.bin')
        field[:,:,n//2-2:n//2+2].tofile(source/f'slice_{step}.bin')
    for step in steps[:-1]:
        snapshot(step)
    (source/'volume_140.bin').write_bytes(b'partial')
    assert series.ready_history(source,n,scale,1) is None
    monkeypatch.setattr(series,'sleep',lambda seconds:snapshot(140))
    target=tmp_path/'series'
    result=series.catalogue(source,target,1,wait=True)
    np.testing.assert_allclose(result['crossings_star'],[1.875,5.875])
    assert result['max_relative_native_phase_volume_drift']==0
    assert result['mean_bubble_speed_m_s']==pytest.approx([.5])
    frame=result['frames'][-1]
    stored=np.fromfile(target/frame['file'],'<f8').reshape(field.shape)
    np.testing.assert_array_equal(stored[...,0],field[...,0])
    np.testing.assert_array_equal(stored[...,1:],field[...,1:]/scale)
    np.testing.assert_array_equal(np.fromfile(source/'volume_140.bin','<f8').reshape(field.shape),field)
    assert frame['native_sha256']!=frame['sha256']
    assert read_json(target/'passage.json')==result


def test_native_sharp_volume_and_film_across_the_periodic_seam():
    n=24
    x,y,z=np.ogrid[:4*n,:n,:n]
    radius=.31
    for centre in (0.,2*n):
        dx=((x-centre+2*n)%(4*n)-2*n)/n
        r=np.sqrt(dx**2+((y+.5)/n-.5)**2+((z+.5)/n-.5)**2)
        phi=.5*(1+np.tanh((r-radius)*n/2))
        result=diagnostics.surface_metrics(phi,centre,n)
        assert result['primary_volume_H3']==pytest.approx(4*np.pi*radius**3/3,rel=.025)
        assert result['primary_area_H2']==pytest.approx(4*np.pi*radius**2,rel=.025)
        assert result['minimum_film_H']==pytest.approx(.5-radius,abs=.003)
        assert abs(result['primary_centroid_offset_H'])<1e-6
        assert result['secondary_area_fraction']==0


def test_empty_wet_stencil_uses_native_liquid_even_across_periodic_seam():
    from types import SimpleNamespace
    from examples.mass_transfer.taylor_oxygen.conserved_passages.fitted import LiquidVelocity
    n=12
    shape=(4*n,n,n)
    wet=np.zeros(shape,bool)
    wet[-1,4:8,4:8]=True
    field=np.full((*shape,3),999.)
    field[wet]=[.3,-.02,.04]
    frame=SimpleNamespace(n=n,start=np.array([-2.,.5/n-.5,.5/n-.5]),vel=field)
    sample=LiquidVelocity(frame,wet)
    p=frame.start+np.array([[.25,5.2,5.4],[4*n-.32,5.8,5.3]])/n
    np.testing.assert_allclose(sample(p,0.),[[.3,-.02,.04]]*2)
    assert sample.extended==1
    assert 1.<sample.max_nearest<sample.max_fourth<2


def test_exterior_liquid_preserves_the_native_surface_and_its_velocity_donors():
    from types import SimpleNamespace
    from examples.mass_transfer.taylor_oxygen.conserved_passages.fitted import exterior_liquid

    phase=np.full((32,16,16),.86)
    phase[6:26,3:13,3:13]=.16
    phase[16,8,8]=.91
    frame=SimpleNamespace(phi=phase)
    outside,enclosed=exterior_liquid(frame)
    assert enclosed==1 and not outside[16,8,8]
    assert frame.phi[16,8,8]==pytest.approx(.09)
    assert np.count_nonzero(frame.phi!=phase)==1
    assert np.all(frame.phi[outside]==phase[outside])
    assert phase[16,8,8]==.91

    # An exterior finger touches the internal region diagonally in an interpolation cell.
    phase[17:,9,8]=.86
    with pytest.raises(ValueError,match='shares an interpolation cell'):
        exterior_liquid(SimpleNamespace(phi=phase))


def test_native_wall_controls_isolate_the_leak_in_the_phase_wall():
    record=read_json(series.native.HERE/'reference/wall_controls.json')
    for n,cases in record.items():
        for mode,case in cases.items():
            original_phase=mode in ('original','momentum_only')
            links=case['phase_links']
            assert not any(r['missing'] or r['extra'] for r in links.values())
            assert sum(links[k]['count'] for k in ('face','corner','periodic_wall'))==80*int(n)**2-16*int(n)
            assert case['max_coupling_change_cells']==0.
            assert case['max_collision_change_cells']<3e-10
            assert case['max_step_budget_residual_cells']<4e-9
            mismatch=case['max_absolute_link_error_cells']
            assert mismatch['bulk']==mismatch['periodic']==0
            if original_phase:
                assert links['face']['q_max']==.5001220703125
                assert links['face']['off_half']>0
                assert mismatch['face']>0 and case['relative_gas_gain']>1e-5
            else:
                assert all(links[key]['q_min']==links[key]['q_max']==.5 for key in diagnostics.LINKS[2:])
                assert max(mismatch.values())==0 and abs(case['relative_gas_gain'])<1e-12
        assert cases['original']['relative_gas_gain']==pytest.approx(cases['momentum_only']['relative_gas_gain'],rel=1e-5)


def test_prescribed_angle_and_actual_wetting_profile():
    from examples.mass_transfer.taylor_oxygen.conserved_passages import wetting
    r=read_json(series.native.HERE/'reference/wetting.json')
    controls=r['probes']
    fixed=controls['probe']['initial']
    count=fixed['transition_sites']
    assert count>1000 and fixed['exactly_one']==count
    assert fixed['cell_theta_min']==pytest.approx(np.pi/3)
    assert fixed['max_angle_error']>.1
    assert not controls['stock-angle']['completed']
    assert controls['stock-angle']['initial']['nonfinite_ghosts']==count
    for k in ('liquid','gas'):
        assert controls[k]['completed'] and controls[k]['initial']['nonfinite_ghosts']==0
        assert controls[k]['max_finite_angle_error_over_probe']<2e-14
    assert max(r['initial_public_field_max_difference'])<2e-15
    phi=np.linspace(.0051,.9949,22)
    expected=.5*(1+np.tanh(np.arctanh(2*phi-1)+.25))
    np.testing.assert_allclose(wetting.prescribed_liquid_ghost(phi),expected,rtol=0.,atol=2*np.finfo(float).eps)
    for row in r['wall_contact_at_oxygen_start'].values():
        assert row['face_samples']==16*row['n']**2
        assert row['fully_gas_face_area_fraction']>.04
        assert row['both_adjacent_nodes_gas']/row['face_samples']==row['fully_gas_face_area_fraction']


def test_wait_detects_a_native_run_that_ended_before_its_crossing(tmp_path):
    write_json(tmp_path/'command.json',dict(n=8,time_step_scale=1))
    write_json(tmp_path/'termination.json',dict(completed=False,returncode=1))
    with pytest.raises(ValueError,match='not complete'):
        series.catalogue(tmp_path,tmp_path/'catalogue',2,wait=True)


def test_all_contours_without_diffusion_records_zero_gas_hits():
    from examples.mass_transfer.taylor_oxygen.conserved_passages.oxygen import pocket_inventory
    sample=np.zeros((4,8,7))
    sample[:,:,0]=.1
    sample[:,:,4]=-1.
    empty=pocket_inventory(sample,.12)
    assert empty['gas_hits']==0
    assert empty['kLa_total_s_inv']==dict(mean=0.,se=0.,halfwidth=0.)
    sample[:2,0,4]=.02
    partial=pocket_inventory(sample,.12)
    assert partial['gas_hits']==2
    assert partial['liquid_saturation']['mean']==pytest.approx(.0625)
    assert partial['kLa_total_s_inv']['mean']==pytest.approx(-.4*np.log(.875)/.12)


def test_full_native_replay_closes_the_archived_gas_gain_at_the_walls():
    result=read_json(series.native.HERE/'reference/leak_replay.json')
    assert result['byte_identical']==result['shared_native_fields'] and result['byte_identical']>=150
    assert len(result['archived_field_sha256_by_step'])==result['shared_native_fields']
    corrected=result['corrected_at_same_grid_and_step']
    assert corrected['passages']==10 and corrected['max_relative_change']<2e-11
    assert result['relative_gas_gain']==pytest.approx(.11263508154,rel=1e-9)
    flux=result['integrated_sampled_gains_cells']
    assert flux['bulk']==flux['periodic']==0.
    assert sum(flux.values())/result['observed_gas_gain_cells']==pytest.approx(
        result['sampled_wall_fraction_of_observed_gain'])
    assert abs(result['sampled_wall_fraction_of_observed_gain']-1.)<.001
    assert abs(result['alternate_sample_fraction_of_observed_gain']-1.)<.001


def test_whole_exterior_gas_interface_has_no_false_transfer_in_three_passage_control():
    controls=read_json(series.native.HERE/'reference/interface_checks.json')
    clean=controls['pockets']['grid-wetgas3-pocket-check']
    prior=controls['pockets']['grid-coarse3-pocket-check']
    assert clean['apparent_uptake_without_diffusion_s_inv']['mean']==0.
    difference=clean['difference_s_inv']
    assert abs(difference['mean'])<=difference['halfwidth']
    assert prior['apparent_uptake_without_diffusion_s_inv']['mean']>2.
    assert abs(prior['difference_s_inv']['mean']-prior['apparent_uptake_without_diffusion_s_inv']['mean'])<.1
    assert controls['secondary_phases']['wetgas-base3-topology']['max_detached_gas_cells']==0
    assert controls['secondary_phases']['coarse3-topology']['max_detached_gas_cells']>0
    assert max(controls['initial_state']['public_initial_field_max_difference'])<2e-15


def test_exterior_replay_and_matched_passage_distinguish_a_folding_fine_grid():
    results=read_json(series.native.HERE/'reference/interface_checks.json')['exterior_surface_checks']
    replay=results['exterior_replay_through_24']
    assert replay['passages']==24 and replay['gas_coefficients_identical']
    assert replay['byte_identical_flow_intervals']==replay['flow_intervals']==replay['frames']-1
    assert replay['changed_fields']==[]
    domain=results['fine_flow_domains']['wetgasfine6']
    assert domain['initial']['raw_node_crossings']['multiple']>0
    assert domain['initial']['exterior_node_crossings']['multiple']==0
    folds=domain['frames_with_folds_or_ambiguous_geometry']
    assert folds and all(f['node_crossings']['multiple'] and f['edge_crossings']['multiple'] for f in folds)
    window=results['matched_fresh_passage']
    assert window['native_passage']==2
    first,second=window['first'],window['second']
    assert [first['n'],second['n']]==[24,32]
    low,high=second['crossings_H_over_U']
    assert not any(low<=f['time_H_over_U']<=high for f in folds)
    for run in (first,second):
        assert run['gas_cells_outside_main_in_exposure']==run['zero_diffusion_hits']==0
        assert run['zero_diffusion_paths']>100_000
    measured=second['kLa_cell_s_inv']['mean']-first['kLa_cell_s_inv']['mean']
    diff=window['paired_rate_difference_s_inv']
    assert measured==pytest.approx(diff['mean']) and abs(measured)<diff['halfwidth']


def test_fixed_physical_width_allows_the_six_passage_grid_comparison():
    checks=read_json(series.native.HERE/'reference/interface_checks.json')['exterior_surface_checks']
    match=checks['matched_width_six']
    np.testing.assert_allclose(match['interface_width_over_channel'],[1/6,1/6])
    domain=checks['fine_flow_domains'][match['fine_study']]
    assert domain['passages']==6 and domain['frames_with_folds_or_ambiguous_geometry']==[]
    assert domain['max_detached_gas_cells']==0
    overall=match['uptake_windows'][0]
    assert overall['passages']==[1,6] and abs(overall['difference_s_inv'])<overall['difference_halfwidth_95']
    assert match['zero_diffusivity_gas_hits']==0 and match['zero_diffusivity_paths']>100_000
    closure=match['finer_independent_inventory']
    assert abs(closure['difference'])<=closure['halfwidth']


def test_evolving_96_passage_budget_and_test_for_settling():
    import tomllib

    here = series.native.HERE
    protocol = tomllib.loads((here/'protocol.toml').read_text())
    report = read_json(here/'reference/summary.json')
    primary_tag = report['long_record']
    main = report['studies'][primary_tag]
    flow = main['flow']
    times = np.asarray(flow['crossings_star'])
    assert flow['passages'] == 96 and len(times) == 97 and np.all(np.diff(times) > 0)
    assert flow['phase_setup'] == 'wet-gas' and flow['time_step_scale'] == 1 and flow['n'] == 24
    assert flow['max_relative_native_phase_volume_drift'] < protocol['native_relative_gas_conservation_tolerance']
    assert max(report['native_budgets'][primary_tag]['max_absolute_link_error_cells'].values()) == 0
    prefix = report['wet_gas_interim_prefix']
    assert prefix['byte_identical'] == prefix['common_native_fields'] == report['studies']['wetgas24']['flow']['snapshots']
    assert main['grid']['exterior_liquid_only'] and not report['mesh_checks']['primary_flow_domain']['frames_with_folds_or_ambiguous_geometry']

    result = main['runs']['forward']['result']
    rows = result['passages']
    assert [row['passage'] for row in rows] == list(range(1, 97))
    saturation = np.r_[0., [row['bulk_saturation']['mean'] for row in rows]]
    assert np.all(np.diff(saturation) > 0) and saturation[-1] < 1
    np.testing.assert_allclose(np.diff(saturation), [row['gain_in_saturation']['mean'] for row in rows])
    duration = np.asarray([row['duration_ms'] for row in rows])
    rates = np.asarray([row['kLa_cell_s_inv']['mean'] for row in rows])
    assert result['maximum_log_budget_error'] < 1e-12
    assert np.average(rates, weights=duration) == pytest.approx(result['whole_run_kLa_cell_s_inv']['mean'])
    late = result['late']
    assert late['passage_ranges'] == [[25, 48], [49, 72], [73, 96]]
    for (first, last), measured in zip(late['passage_ranges'], late['block_kla'], strict=True):
        window = slice(first-1, last)
        assert np.average(rates[window], weights=duration[window]) == pytest.approx(measured['mean'])
    assert late['tolerance'] == .1
    intervals = []
    for previous, comparison in zip(late['block_kla'][:2], late['late_relative_to_first_and_middle'], strict=True):
        relative = late['block_kla'][-1]['mean']/previous['mean'] - 1.
        assert comparison['change'] == pytest.approx(relative)
        margin = comparison['simultaneous_halfwidth']
        intervals.append((relative-margin, relative+margin))
    assert intervals[0][1] < -.1 and intervals[1][0] < -.1 < intervals[1][1]
    assert late['decision'] == 'decline exceeds tolerance'
    control = report['scalar_grid_check']
    assert control['m'] < main['runs']['forward']['m'] and control['dt_us'] > main['runs']['forward']['dt_us']
    assert control['result']['late']['decision'] == late['decision']
    for row, primary, coarser in zip(report['common_uptake_windows']['scalar_refinement'],
                                     late['block_kla'], control['result']['late']['block_kla'], strict=True):
        assert row['difference_s_inv'] == pytest.approx(coarser['mean'] - primary['mean'])
        assert abs(row['difference_s_inv']) < row['difference_halfwidth_95']


def test_final_3d_oxygen_field_recovers_the_independent_liquid_inventory():
    import pyvista as pv

    here = series.native.HERE
    ref = here/'reference'
    report = read_json(ref/'summary.json')
    main = report['studies'][report['long_record']]
    independent = main['runs']['backward']
    exported = report['oxygen_field']
    path = ref/'oxygen_after_96_passages.vti'
    assert exported['sha256'] == sha(path) and exported['passage'] == independent['passages'] == 96
    assert exported['source_run'] == independent['run_directory']
    mesh = pv.read(path)
    assert tuple(np.asarray(mesh.dimensions)-1) == tuple(exported['grid_cells']) == (32, 10, 10)
    volume = np.asarray(mesh.cell_data['liquid_volume_over_whole_cell'])
    oxygen = np.asarray(mesh.cell_data['volume_weighted_oxygen_over_whole_cell'])
    concentration = np.asarray(mesh.cell_data['oxygen_C_over_Csat'])
    wet = volume > 0
    assert np.all(volume >= 0) and np.all(oxygen[~wet] == 0)
    assert np.all(np.isnan(concentration[~wet]))
    assert np.all((concentration[wet] >= 0) & (concentration[wet] <= 1 + 1e-14))
    np.testing.assert_allclose(oxygen[wet], volume[wet]*concentration[wet], atol=1e-16)
    assert volume.sum() == pytest.approx(independent['liquid_fraction'])
    inventory = oxygen.sum()/volume.sum()
    assert inventory == pytest.approx(independent['result']['bulk_saturation']['mean'], abs=1e-12)
    assert inventory == pytest.approx(exported['integrated_liquid_saturation'], abs=1e-12)
    closure = main['independent_inventory']
    absorbed = main['runs']['forward']['result']['passages'][-1]['bulk_saturation']['mean']
    assert closure['passage'] == 96 and closure['difference'] == pytest.approx(absorbed-inventory, abs=1e-12)
    assert abs(closure['difference']) < closure['halfwidth']
    assert main['runs']['nodiff']['result']['gas_hits'] == 0
    assert report['interface_checks_sha256'] == sha(ref/'interface_checks.json')
    assert report['protocol_sha256'] == sha(here/'protocol.toml')
    assert report['source_sha256'] == {p.name: sha(p) for p in here.iterdir() if p.suffix in ('.py', '.h')}
