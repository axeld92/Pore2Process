"""Independently audit the archived hydrodynamic evidence; no OpenLB install needed."""
import argparse
import gzip
import json
import math
from pathlib import Path
import tomllib
import numpy as np
from . import report,run


def require(test,msg):
    if not test:
        raise ValueError(msg)


def verify_ledgers(h,q):
    # These identities hold from startup, including bubbles still in the vessel.
    tol=1e-9
    t=h['time_s']; gas=h['gas_m3']; vi=h['injected_m3']; vo=h['vented_m3']; vi_end=max(vi[-1],1e-15)
    age=h['inventory_time_m3s']; total_scale=max(age[-1],1e-15)
    require(np.all(h['births']-h['vents']==h['active']),'Particle count balance')
    require(max(abs(vi-vo-gas))<=tol*vi_end,'Gas volume balance')
    require(max(abs(age-h['exited_age_m3s']-h['active_age_m3s']))<=5e-9*total_scale,'Particle residence balance')
    require(min(gas)>=-1e-15 and np.all(np.diff(vi)>=-1e-20) and np.all(np.diff(vo)>=-1e-20),'Negative gas or flux')
    A=math.pi*(q['column']/2)**2
    require(max(abs((q['liquid']+gas)/A-h['height_m']))<5e-13,'Level expansion')
    if q['feed']>0:
        gap=q['feed']*A*t-vi
        maxv=max(np.pi/6*d**3 for d,w in q['bins'] if w>0)
        require(min(gap)>-tol*vi_end and max(gap)<=maxv+tol*vi_end,'Gas feed schedule')
        require(gas[0]==0,'Column did not start gas-free')
    require(max(h['proj_error'])<1e-10,'Conservative interphase projection')


def audit(folder=report.REF):
    folder=Path(folder);s=json.loads((folder/'summary.json').read_text())
    records=json.loads(gzip.decompress((folder/'records.json.gz').read_bytes()))
    require(set(records)==set(s['cases']),'Case list')
    require(not(set(s['stopped_runs'])&set(records)),'Stopped case used as a completed run')
    require(not s['oxygen_simulated'],'Outside hydrodynamic scope')
    for name,record in records.items():
        ident=record['identity'];q=ident['case'];h=report.array_dict(record['history'])
        require(ident['source']==run.sha(run.HERE/'openlb/column.cpp') and ident['coupling']==run.sha(run.HERE/'openlb/exchange.h'),'Native source differs from archived version')
        if 'solver' in q:
            require(ident['collision_variant']==run.sha(run.HERE/(q['solver']+'.py')),'Collision variant source differs')
        require(set(q).isdisjoint({'holdup','gas_fraction','target','kla','residence'}),'Observation in native input')
        verify_ledgers(h,q)
        middle=[row[1:] for row in record['rz_profile'] if row[0]==.5]
        require(middle==record['middle_height_profile'] and all(np.isfinite(row).all() for row in middle),'Radial profile')
        m=report.summarize(h,q)
        require(m==s['cases'][name],'Archive/summary discrepancy for '+name)
    m=s['cases'];p=m[report.PRIMARY];qr=records[report.PRIMARY]['identity']['case'];o=s['observation']
    expected=report.target(tomllib.loads(run.E.read_text())['fig7'],qr)
    require(expected==o,'Observation provenance')
    require(abs(o['implied_gas_m3']/o['implied_residence_s']-o['feed_m3_s'])<1e-17,'Experimental throughput')
    require(abs(p['residence_inventory_s']-p['residence_exits_s'])<1.e-4,'Exit and inventory residence times')
    require(abs(p['mean_bubble_z']-qr['feed']/p['gas_fraction'])<1e-3,'Gas velocity vs superficial flow')
    require(abs(p['gas_out_over_feed']-1)<.002,'Stationary gas feed vs vents')
    require(p['core_z']>0>p['outer_z'] and abs(p['up_m3_s']/p['down_m3_s']-1)<.005,'Closed water circulation')
    require(max(p['block_gas_fractions'])-min(p['block_gas_fractions'])<.00005,'Primary averaging-window drift')
    grids=[m['primary_long_n'+str(n)] for n in (12,18,24)]
    require(all(x['accepted'] for x in grids),'Grid comparison requires passing histories')
    require(np.ptp([x['gas_fraction'] for x in grids])<.0001,'Liquid grid sensitivity')
    seeds=[p,m['primary_long_n18_seed2'],m['primary_long_n18_seed3']]
    require(np.ptp([x['gas_fraction'] for x in seeds])<.00005,'Release-seed sensitivity')
    z=m['primary_n18_zero'];require(z['births']==0 and z['rms_liquid']==0,'Zero-feed control')
    n='primary_single_nocoupling_fixed_n18';q=records[n]['identity']['case']
    path=report.array_dict(records[n]['single']);tt=path['time_s']
    tau,pos,vel=report.still_reference(q)
    require(max(abs(pos(tt)-path['z_m']))<3e-6 and max(abs(vel(tt)-path['vz_m_s']))<6e-5,'Analytical trajectory')
    require(abs(m[n]['residence_exits_s']-tau)<1e-5,'Analytical exit')
    q=records['primary_nocoupling_nowall_n18']['identity']['case'];A=math.pi*(q['column']/2)**2
    v=report.still_reference(q)[0]*q['feed']*A
    require(abs(m['primary_nocoupling_nowall_n18']['gas_fraction']-v/(q['liquid']+v))<3e-6,'Analytical still-water gas inventory')
    require(all(m[n]['accepted'] for n in ('primary_sato_extended_n18','immobile_sato_long_n18','clean_sato_long_n18')),
            'Bubble-induced viscosity checks')
    require(abs(m['primary_sato_extended_n18']['gas_fraction']-p['gas_fraction'])<.0003,'Independent circulation closure')
    wakegrids=[m[n] for n in ('primary_sato_long_n12','primary_sato_extended_n18','primary_sato_long_n24','primary_sato_long_n30','primary_sato_long_n18_halfdt')]
    require(all(x['accepted'] and x['core_z']>0>x['outer_z'] for x in wakegrids),'Wake mixing grid and time-step checks')
    require(np.ptp([x['gas_fraction'] for x in wakegrids])<.00015,'Four-grid wake mixing sensitivity')
    require(m['clean_sato_long_n18']['gas_fraction'] < o['gas_fraction'] < m['immobile_sato_long_n18']['gas_fraction'],'Published drag scenarios')
    return dict(completed=len(m),screened_out=sum(not x['accepted'] for x in m.values()),stopped=len(s['stopped_runs']),
                primary_gas_holdup_percent=100*p['gas_fraction'],observed_percent=100*o['gas_fraction'],
                gas_balance_passed=True,column_holdup_recovered=round(100*p['gas_fraction'],2)==round(100*o['gas_fraction'],2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=report.REF)
    print(json.dumps(audit(parser.parse_args().folder),indent=2))
