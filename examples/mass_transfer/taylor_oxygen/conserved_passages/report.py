"""Collect the measured wall, flow, scalar and mixing results for this case."""
import argparse
from pathlib import Path
import tomllib

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..repeated_passages import publish as previous
from . import diagnostics, native, wetting
from . import series as native_series


HERE,OUT=native.HERE,native.OUT
REFERENCE=HERE/'reference'


def wall_controls(protocol):
    result={}
    for n in (16,32):
        result[str(n)]={mode:diagnostics.budget(OUT/name) for mode,name in protocol[f'wall_controls_{n}'].items()}
    return result


def flow(series,geometry=None):
    r=read_json(series/'passage.json')
    command=r['flow']
    info={key:r[key] for key in ('n','native_flow','passages','crossings_star','mean_bubble_speed_m_s',
         'gas_volume_H3_at_crossings','gas_change_from_initial','max_relative_native_phase_volume_drift',
         'max_native_lattice_mach','phase_range','source_command_sha256')}
    info.update(series_sha256=sha(series/'passage.json'),time_step_scale=command['time_step_scale'],
         matched_forcing_response=command.get('matched_forcing_response',False),native=command['native'],
         phase_setup=command.get('phase_setup','inherited'),phase_mobility_ratio=command.get('phase_mobility_ratio',1.),
         interface_width_cells=command.get('interface_width_cells',4.),
         snapshots=len(r['frames']),geometry=geometry)
    return info


def old_replay(protocol):
    archived=read_json(previous.HERE/'reference/summary.json')['native_flows']['moving_32']
    old_dir=previous.OUT/archived['source_directory']
    if (old_dir/'passage.json').exists():
        if sha(old_dir/'hydro.csv')!=archived['history_sha256']:
            raise ValueError('The archived native history changed')
        prior={row['step']:row['sha256'] for row in read_json(old_dir/'passage.json')['frames']}
    else:
        compact=read_json(REFERENCE/'leak_replay.json')
        if compact['archived_history_sha256']!=archived['history_sha256']:
            raise ValueError('The archived replay and history refer to different runs')
        prior={int(k):v for k,v in compact['archived_field_sha256_by_step'].items()}
    reproduced=read_json(OUT/'series-original10/passage.json')
    path=OUT/protocol['flows']['original']
    duration=np.array(reproduced['crossings_star'])[[0,-1]]
    interval=duration*reproduced['n']**2/.36
    budget=diagnostics.budget(path,*interval)
    shared=[r for r in reproduced['frames'] if r['step'] in prior]
    matched=sum(prior[r['step']]==r['native_sha256'] for r in shared)
    if not shared or matched!=len(shared):
        raise ValueError('Native replay differs from the archived fields')
    measured=budget['observed_gas_gain_cells']
    sampled=sum(budget['integrated_sampled_gains_cells'][k] for k in diagnostics.LINKS[2:])
    budget.update(shared_native_fields=len(shared),byte_identical=matched,
                  sampled_wall_fraction_of_observed_gain=sampled/measured,
                  alternate_sample_fraction_of_observed_gain=budget['total_integrated_using_alternate_samples_cells']/measured,
                  archived_field_sha256_by_step={str(r['step']):prior[r['step']] for r in shared},
                  archived_history_sha256=archived['history_sha256'])
    if not (OUT/'series-base10').exists():
        native_series.catalogue(OUT/protocol['flows']['base'],OUT/'series-base10',10)
    corrected=read_json(OUT/'series-base10/passage.json')
    gas=corrected['gas_volume_H3_at_crossings']
    if corrected['n']!=reproduced['n'] or corrected['flow']['time_step_scale']!=1 or corrected['passages']!=10:
        raise ValueError('The matched ten-passage wall control changed its native grid, step or duration')
    budget['corrected_at_same_grid_and_step']=dict(flow=corrected['native_flow'],passages=10,
        max_relative_change=corrected['max_relative_native_phase_volume_drift'],net_relative_change=gas[-1]/gas[0]-1,
        native_series_sha256=sha(OUT/'series-base10/passage.json'))
    return budget


def observations(tag):
    study=read_json(OUT/f'study-{tag}.json')
    grid=OUT/study['grid']
    measured=read_json(grid/'geometry.json')
    geom=previous.measure_grid(grid,read_json(grid/'series.json'))
    pockets=measured['secondary_contours']
    geom['native_frames_with_external_gas']=sum(r['secondary_gas_cells']>0 for r in pockets)
    geom['max_external_gas_cells_including_bracketing_fields']=max(r['secondary_gas_cells'] for r in pockets)
    if measured.get('exterior_liquid_only'):
        for key in ('exterior_liquid_only','audited_node_rays_per_frame','audited_edge_rays_per_frame'):
            geom[key]=measured[key]
        geom['max_enclosed_liquid_cells_including_bracketing_fields']=max(r['enclosed_liquid_cells'] for r in pockets)
    donors=measured['liquid_donor_checks']
    geom['empty_stencil_fraction']=sum(x['extended'] for x in donors)/sum(x['samples'] for x in donors)
    geom['max_nearest_wet_donor_lattice_cells']=max(x['max_nearest_cells'] for x in donors)
    geom['max_fourth_wet_donor_lattice_cells']=max(x['max_fourth_cells'] for x in donors)
    runs={mode:read_json(OUT/name/'summary.json') for mode,name in study['runs'].items()}
    for k,d in runs.items():
        if d['grid']!=grid.name or d['geometry_sha256']!=geom['geometry_sha256']:
            raise ValueError('An oxygen result refers to another flow grid')
        d['run_directory']=study['runs'][k]
    result=dict(flow=flow(OUT/study['series'],study['geometry']),grid=geom,runs=runs)
    if 'backward' in runs:
        result['independent_inventory']=previous.compare_inventories(runs['forward'],runs['backward'])
    return result


def compare_native_speeds(reference,trial):
    """Equal physical-time window, raw lab-frame x velocity averaged over native liquid nodes."""
    def signal(series):
        record=read_json(series/'passage.json')
        n=record['n']
        times=[]; speeds=[]
        for row in record['frames']:
            raw=np.memmap(series/row['file'],'<f8',mode='r',shape=(4*n,n,n,4))
            times.append(row['t_star'])
            speeds.append(float(raw[...,1][raw[...,0]>.5].mean()*n*.5/.36))
        return record,np.array(times),np.array(speeds)
    base,t0,y0=signal(reference)
    other,t1,y1=signal(trial)
    first=max(base['start_star'],other['start_star'])
    last=min(base['end_star'],other['end_star'])
    ts=np.unique(np.r_[first,t0[(t0>first)&(t0<last)],t1[(t1>first)&(t1<last)],last])
    means=[float(np.trapezoid(np.interp(ts,t,y),ts)/(last-first)) for t,y in ((t0,y0),(t1,y1))]
    common=min(len(base['mean_bubble_speed_m_s']),len(other['mean_bubble_speed_m_s']))
    bubble=[4*.5*common/(r['crossings_star'][common]-r['start_star']) for r in (base,other)]
    return dict(common_flow_time_ms=(last-first)*.8,common_passages=common,liquid_axial_means_m_s=means,
                relative_liquid_speed_change=means[1]/means[0]-1,bubble_mean_speeds_m_s=bubble,
                relative_bubble_speed_change=bubble[1]/bubble[0]-1)


def reconstruction_check():
    archived=read_json(previous.HERE/'reference/summary.json')['runs']['moving_32_three_coarse']
    trials=[p for p in OUT.glob('forward32-p3-*') if (p/'summary.json').exists()
            and read_json(p/'command.json')['grid']=='grid-archived3']
    if len(trials)!=1: raise ValueError('Expected the paired archived-field oxygen check')
    new=read_json(trials[0]/'summary.json')
    prior_dir=previous.OUT/tomllib.loads((previous.HERE/'protocol.toml').read_text())['runs']['moving_32_three_coarse']
    t=read_json(OUT/'grid-archived3/series.json')['crossings_star']
    rates=[]
    for spec,directory in ((archived,prior_dir),(new,trials[0])):
        if any(spec[k]!=new[k] for k in ('tile','replicas','seed','dt_us','liquid_fraction')):
            raise ValueError('Paired reconstruction settings differ')
        samples=np.memmap(directory/'samples.bin','<f8',mode='r',shape=(spec['replicas'],spec['tile']**2*60,7))
        w,h=samples[:,:,0],samples[:,:,4]
        survival=np.array([1.-(w*((h>=0)&(h<=end))).sum(1)/w.sum(1) for end in t])
        rates.append(-spec['liquid_fraction']*np.diff(np.log(survival),axis=0)/(np.diff(t)[:,None]*previous.transport.TIME_UNIT))
    return dict(archived_geometry=archived['geometry_sha256'],new_grid_sha256=new['geometry_sha256'],
                new_run=trials[0].name,archived_kLa_s_inv=rates[0].mean(1).tolist(),new_kLa_s_inv=rates[1].mean(1).tolist(),
                paired_differences_s_inv=[previous.transport.estimate(x) for x in rates[1]-rates[0]])



def uptake_windows(run,times,ranges):
    """Use the same interval of passages for both independent oxygen calculations."""
    reps,tile=run['replicas'],run['tile']
    native_samples=np.memmap(OUT/run['run_directory']/'samples.bin','<f8','r',shape=(reps,60*tile**2,7))
    weights,hits=native_samples[:,:,0],native_samples[:,:,4]
    liquid=weights.sum(1)
    def deficit(crossing):
        return 1.-(weights*((hits>=0)&(hits<=times[crossing]+1e-10))).sum(1)/liquid
    endpoints={i:deficit(i) for i in {v for pair in ranges for v in pair}}
    return [previous.transport.estimate(run['liquid_fraction']*np.log(endpoints[a]/endpoints[b])/
              ((times[b]-times[a])*previous.transport.TIME_UNIT)) for a,b in ranges]


def rate_comparison(first,second,ranges):
    estimates=[]
    for x in (first,second):
        run=x['runs']['forward']
        estimates.append(uptake_windows(run,x['flow']['crossings_star'],ranges))
    df=min(first['runs']['forward']['replicas'],second['runs']['forward']['replicas'])-1
    return [dict(passages=[i+1,j],first=a,second=b,difference_s_inv=b['mean']-a['mean'],
                 difference_halfwidth_95=previous.transport.critical(df,.95)*float(np.hypot(a['se'],b['se'])))
            for (i,j),a,b in zip(ranges,*estimates,strict=True)]

def phase_marker_controls(protocol):
    checks={}
    for name,source in protocol['phase_indicator_controls'].items():
        if name=='comparison': continue
        folder=OUT/source
        command=read_json(folder/'command.json')
        rows=np.genfromtxt(folder/'hydro.csv',delimiter=',',names=True,ndmin=1)
        last=rows[-1]
        status=folder/'termination.json'
        checks[name]=dict(flow=source,n=command['n'],step_scale=command['time_step_scale'],
                requested_passages=command['requested_passages'],
                termination=read_json(status) if status.exists() else None,
                last_native_step=int(last['step']),last_max_speed=float(last['max_speed']),
                last_phase_range=[float(last['min_phi']),float(last['max_phi'])],
                native_limit_exceeded='limit exceeded' in (folder/'native.log').read_text(),
                max_relative_raw_gas_change=float(np.max(abs(rows['gas_volume']/rows['gas_volume'][0]-1))),
                history_sha256=sha(folder/'hydro.csv'))
    return checks


def repeated_flow_prefix(first,second):
    """Independently replay a prefix from rest before using the longer uninterrupted history."""
    a=read_json(first/'passage.json')
    b=read_json(second/'passage.json')
    observed={int(row['step']):row['native_sha256'] for row in b['frames']}
    pairs=[row for row in a['frames'] if row['step'] in observed]
    identical=sum(x['native_sha256']==observed[x['step']] for x in pairs)
    if len(pairs)!=len(a['frames']) or identical!=len(pairs):
        raise ValueError('The longer original-time-step replay changed the native flow prefix')
    return dict(first=first.name,second=second.name,common_native_fields=len(pairs),byte_identical=identical)


def mobility_checks():
    results={f.name.removesuffix('-interface.json'):read_json(f) for f in sorted(OUT.glob('mob-*-interface.json'))}
    failures=[]
    for folder in sorted(OUT.glob('exact*mob*')):
        log=folder/'native.log'
        if not log.exists() or 'limit exceeded' not in log.read_text(): continue
        c=read_json(folder/'command.json')
        r=np.genfromtxt(folder/'hydro.csv',delimiter=',',names=True,ndmin=1)[-1]
        failures.append(dict(flow=folder.name,n=c['n'],step_scale=c['time_step_scale'],
                    ratio=c['phase_mobility_ratio'],native_step=int(r['step']),last_phase_range=[r['min_phi'],r['max_phi']],
                    last_max_lattice_speed=r['max_speed'],log_sha256=sha(log)))
    return dict(completed=results,failed=failures)



def exterior_checks(protocol):
    settings=protocol['mesh_oxygen_check']
    tags=[settings[k] for k in ('four_cell_width_study','fixed_physical_width_study')]
    domains={tag:read_json(OUT/(tag+'-exterior.json')) for tag in tags if (OUT/(tag+'-exterior.json')).is_file()}
    files={'primary_flow_domain':'wetgas96-exterior.json','matched_fresh_passage':'wetgas-paired-passage2.json',
           'original_width_replay':'width4-replay.json','exterior_replay_through_24':'wetgas24-exterior-check.json'}
    checks=dict(fine_flow_domains=domains,**{name:read_json(OUT/file) for name,file in files.items() if (OUT/file).is_file()})
    tag=settings['fixed_physical_width_study']
    record=OUT/('study-'+tag+'.json')
    if record.is_file() and {'forward','backward','nodiff'}<=read_json(record)['runs'].keys():
        coarse,fine=observations('wetgas24'),observations(tag)
        advection=fine['runs']['nodiff']
        checks['matched_width_six']=dict(coarse_study='wetgas24',fine_study=tag,
            interface_width_over_channel=[c['flow']['interface_width_cells']/c['flow']['n'] for c in (coarse,fine)],
            uptake_windows=rate_comparison(coarse,fine,[(0,6),(0,2),(2,4),(4,6)]),
            finer_independent_inventory=fine['independent_inventory'],zero_diffusivity_gas_hits=advection['result']['gas_hits'],
            zero_diffusivity_paths=advection['paths'])
    return checks


def interface_controls(protocol):
    return dict(mobility=mobility_checks(),phase_indicator_controls=phase_marker_controls(protocol),
                initial_state=read_json(OUT/'wetgas-initial.json'),
                secondary_phases={p.stem:read_json(p) for p in sorted(OUT.glob('*-topology.json'))},
                pockets={p.stem:read_json(p) for p in sorted(OUT.glob('grid-*-pocket-check.json'))},
                exterior_surface_checks=exterior_checks(protocol))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--controls',action='store_true')
    p.add_argument('--wetting',action='store_true')
    p.add_argument('--interfaces',action='store_true')
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    protocol=tomllib.loads((HERE/'protocol.toml').read_text())
    REFERENCE.mkdir(exist_ok=True)
    if a.controls:
        write_json(REFERENCE/'wall_controls.json',wall_controls(protocol))
        return
    if a.wetting:
        modes={'probe':'probe','stock-angle':'stock_angle','liquid':'liquid_angle','gas':'gas_angle'}
        probes={k:dict(folder=protocol['wetting'][v],completed=k!='stock-angle') for k,v in modes.items()}
        write_json(REFERENCE/'wetting.json',wetting.measurements(probes,protocol['contact_flows']))
        return
    if a.replay:
        write_json(REFERENCE/'leak_replay.json',old_replay(protocol))
        return
    if a.interfaces:
        write_json(REFERENCE/'interface_checks.json',interface_controls(protocol))
        return
    studies={tag:observations(tag) for tag in protocol['oxygen_studies']['tags']}
    mesh_settings=protocol['mesh_oxygen_check']
    fine_tags=[mesh_settings[k] for k in ('four_cell_width_study','fixed_physical_width_study')]
    mesh_checks=exterior_checks(protocol)
    fine_domains=mesh_checks['fine_flow_domains']
    if set(fine_tags)!=set(fine_domains) or not {
            'primary_flow_domain','matched_fresh_passage','original_width_replay','exterior_replay_through_24'}<=mesh_checks.keys():
        raise ValueError('The full report requires the completed primary and finer-grid exterior checks')
    for tag,domain in fine_domains.items():
        if not domain['frames_with_folds_or_ambiguous_geometry']:
            studies[tag]=observations(tag)
            if tag==mesh_settings['fixed_physical_width_study'] and not {'forward','backward','nodiff'}<=studies[tag]['runs'].keys():
                raise ValueError('The six-passage fixed-width comparison requires both inventories and pure advection')
    long=protocol['oxygen_studies']['long_record']
    refined=protocol['oxygen_studies']['scalar_refinement_record']
    baseline=protocol['oxygen_studies']['original_liquid_marker']
    accelerated=protocol['oxygen_studies']['step_sensitivity']
    check=read_json(OUT/(refined+'-scalar-check.json'))
    control=read_json(OUT/check['run']/'summary.json')
    control['run_directory']=check['run']
    control_geometry=read_json(OUT/check['grid']/'geometry.json')
    if not (studies[long]['grid'].get('exterior_liquid_only') and control_geometry.get('exterior_liquid_only')):
        raise ValueError('The 96-passage primary and scalar comparison must both trace the verified exterior surface')
    field=previous.field(OUT/studies[long]['runs']['backward']['run_directory'],
                         REFERENCE/'oxygen_after_96_passages.vti')
    budgets={}
    for tag in ('base24',baseline,accelerated,long):
        f=studies[tag]['flow']
        start,end=np.array(f['crossings_star'])[[0,-1]]*f['n']**2/(.36*f['time_step_scale'])
        budgets[tag]=diagnostics.budget(OUT/f['native_flow'],start,end)
    report=dict(studies=studies,native_budgets=budgets,long_record=long,original_liquid_marker=baseline,step_sensitivity=protocol['oxygen_studies']['step_sensitivity'],scalar_refinement_record=refined,wetting_sha256=sha(REFERENCE/'wetting.json'),original_flow=flow(OUT/'series-original10'),original_replay=old_replay(protocol),
        scalar_grid_check=control,interface_checks_sha256=sha(REFERENCE/'interface_checks.json'),oxygen_field=field,
        common_uptake_windows={
            '24_original_vs_long_step':rate_comparison(studies['coarse12'],studies['long12'],[(0,3),(3,6),(6,9),(9,12)]),
            '32_original_vs_long_step':rate_comparison(studies['base24'],studies['matched16'],[(0,4),(4,8),(8,12),(12,16)]),
            '24_long_step_vs_32_original':rate_comparison(studies[accelerated],studies['base24'],[(0,6),(6,12),(12,18),(18,24)]),
            'late_original_vs_long_step':rate_comparison(studies[baseline],studies[accelerated],[(24,48),(48,72),(72,96)]),
            'late_liquid_vs_gas_marker':rate_comparison(studies[baseline],studies[long],[(24,48),(48,72),(72,96)]),
            'scalar_refinement':rate_comparison(studies[refined],
                    dict(flow=studies[refined]['flow'],runs=dict(forward=control)),[(24,48),(48,72),(72,96)])},
        reconstruction_check=reconstruction_check(),
        time_step_checks={f'{a}_vs_{b}':compare_native_speeds(OUT/('series-'+a),OUT/('series-'+b))
                          for a,b in [('base24','unmatched3'),('base24','matched16'),('coarse12','long12')] },
        original_step_replayed_prefix=repeated_flow_prefix(OUT/'series-coarse12',OUT/('series-'+baseline)),
        wet_gas_prefix=repeated_flow_prefix(OUT/'series-wetgas3',OUT/('series-'+long)),
        wet_gas_interim_prefix=repeated_flow_prefix(OUT/'series-wetgas24',OUT/('series-'+long)),
        unmatched_step_trial=flow(OUT/'series-unmatched3'),source_sha256={p.name:sha(p) for p in HERE.iterdir()
        if p.suffix in ('.py','.h')},wall_controls_sha256=sha(REFERENCE/'wall_controls.json'),
        protocol_sha256=sha(HERE/'protocol.toml'))
    report['mesh_checks']=mesh_checks
    for tag in fine_tags:
        if tag in studies:
            report['common_uptake_windows']['gas_marker_24_vs_'+tag]=(
                mesh_checks['matched_width_six']['uptake_windows'] if tag==mesh_settings['fixed_physical_width_study']
                else rate_comparison(studies['wetgas24'],studies[tag],[(0,6),(0,2),(2,4),(4,6)]))
    write_json(REFERENCE/'summary.json',report)


if __name__=='__main__':
    main()
