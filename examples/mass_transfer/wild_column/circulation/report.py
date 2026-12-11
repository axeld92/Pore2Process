"""Archive column histories and compare with Wild Fig. 7 after the flow solution."""
import argparse
import gzip
import json
import math
import re
import tomllib
from pathlib import Path

import numpy as np

from . import run

PRIMARY = 'primary_long_n18'
REF = run.HERE / 'reference'
# Applied to the entire history, without reference to measured holdup.
DENSITY_LIMIT, MACH_LIMIT = .03, .15


def target(figure, q):
    y0,y1 = figure['y_frame']
    lo,hi = figure['y_domain']
    eps = lo + (hi-lo)*(figure['centres'][-1][1]-y0)/(y1-y0)
    area = math.pi * (q['column']/2)**2
    feed = q['feed'] * area
    gas = q['liquid'] * eps/(1-eps)
    return dict(figure='Wild et al. (2023), Fig. 7, high-rate water square',
                gas_fraction=eps, text_fraction=figure['upper_text_value'],
                uncertainty=figure['uncertainty'], area_m2=area, feed_m3_s=feed,
                water_height_m=q['liquid']/area, implied_gas_m3=gas,
                implied_residence_s=gas/feed, implied_gas_speed_m_s=q['feed']/eps,
                implied_expansion_m=gas/area)


def point_at(h, field, t):
    return np.interp(t, h['time_s'], h[field])


def average(h, field, t0, t1):
    t = np.asarray(h['time_s'])
    k = (t>t0)&(t<t1)
    times = np.r_[t0,t[k],t1]
    return float(np.trapezoid(np.interp(times,t,h[field]),times)/(t1-t0))


def delta(h, field, t0, t1):
    return float(point_at(h,field,t1)-point_at(h,field,t0))


def summarize(h, q):
    """The integrated inventory includes partial steps for newborn and vented bubbles."""
    t = h['time_s']; a,b = q['discard'],q['end']; vl=q['liquid']
    if t[0]!=0 or abs(t[-1]-b)>1e-5 or np.any(np.diff(t)<=0):
        raise ValueError('Incomplete time axis')
    if not all(np.all(np.isfinite(x)) for x in h.values()):
        raise ValueError('Non-finite observation')
    area=math.pi*(q['column']/2)**2; Q=area*q['feed']
    v=delta(h,'inventory_time_m3s',a,b)/(b-a); out=delta(h,'vented_m3',a,b)
    max_bubble=math.pi/6*max(d for d,w in q['bins'] if w>0)**3
    feed_error = Q*t-h['injected_m3']
    gas_residual = h['injected_m3']-h['vented_m3']-h['gas_m3']
    age_residual = h['inventory_time_m3s']-h['active_age_m3s']-h['exited_age_m3s']
    def frac(t0,t1):
        vol=delta(h,'inventory_time_m3s',t0,t1)/(t1-t0)
        return vol/(vl+vol)
    sub=np.linspace(a,b,5)
    rho_span=max(1-min(h['rho_min']),max(h['rho_max'])-1)
    ma=max(h['max_mach'])
    result=dict(accepted=bool(rho_span<=DENSITY_LIMIT and ma<=MACH_LIMIT),n=q['N'],
        dx_m=q['column']/q['N'],from_s=a,to_s=b,gas_fraction=v/(vl+v),
        mean_instantaneous_gas_fraction=average({**h,'e':h['gas_m3']/(vl+h['gas_m3'])},'e',a,b),
        mean_gas_m3=v, expansion_m=v/area,
        block_gas_fractions=[frac(i,j) for i,j in zip(sub,sub[1:])],
        block_core_m_s=[average(h,'core_z',i,j) for i,j in zip(sub,sub[1:])],
        duration_turnovers=(b-a)*Q/v if Q and v>0 else None,
        residence_inventory_s=v/Q if Q else None,
        residence_exits_s=delta(h,'exited_age_m3s',a,b)/out if out else None,
        gas_out_over_feed=out/((b-a)*Q) if Q else None,
        max_relative_density_deviation=float(rho_span),max_liquid_mach=float(ma),
        max_count_error=int(max(abs(h['births']-h['vents']-h['active']))),
        max_gas_balance_m3=float(max(abs(gas_residual))),
        max_residence_balance_m3s=float(max(abs(age_residual))),
        max_projected_force_relative=float(max(h['proj_error'])),
        max_particle_volume_m3=max_bubble,
        min_feed_remainder_m3=float(min(feed_error)) if Q else None,
        max_feed_remainder_m3=float(max(feed_error)) if Q else None,
        births=int(h['births'][-1]),exits=int(h['vents'][-1]),resident_end=int(h['active'][-1]))
    for f in ('mean_bubble_z','mean_local_water_z','mean_slip_z','core_z','outer_z','up_m3_s','down_m3_s','rms_liquid'):
        result[f]=average(h,f,a,b)
    return result


def still_reference(q):
    u=q['Uref']; ratio=q['rg']/q['rho']
    relax=(.5+ratio)*u/(q['gravity']*(1-ratio))
    def position(t):
        x=np.asarray(t)/relax
        return u*relax*(np.logaddexp(x,-x)-math.log(2))
    water=q['liquid']/(math.pi*(q['column']/2)**2)
    feed=0 if q['fixed_height'] else q['feed']
    lo,hi=0.,2.
    for _ in range(70):
        mid=(lo+hi)/2
        if position(mid)<water+feed*mid:lo=mid
        else:hi=mid
    time=.5*(lo+hi)
    return time,position,lambda t:u*np.tanh(np.asarray(t)/relax)


def release_sensitivity(q):
    """Still-water timing after release at fixed depth and slip; distinct from a new column run."""
    data_path=run.ROOT/'literature/sources/krzan2023/evidence.toml'
    accelerations=tomllib.loads(data_path.read_text())['initial_acceleration_range_m_s2']
    u=q['Uref'];ratio=q['rg']/q['rho']; grav=q['gravity']*(1-ratio)/(.5+ratio)
    h=q['liquid']/(math.pi*(q['column']/2)**2)
    def transit(a):
        return u/a*math.acosh(math.exp(a*h/u**2))
    t0=transit(grav)
    return dict(isolated_model_acceleration_m_s2=grav,depth_m=h,terminal_m_s=u,
                original_flight_s=t0,example_accelerations_m_s2=accelerations,
                example_flight_s=[transit(a) for a in accelerations],
                extra_flight_s=[transit(a)-t0 for a in accelerations],
                source='Krzan et al. (2023), section 3.2, DOI 10.3390/ma16052125',
                scope='Separate post-detachment still-water calculation; no change to any OpenLB comparison.')


def load_dat(path):
    rows=np.atleast_1d(np.genfromtxt(path,names=True))
    return {key:rows[key] for key in rows.dtype.names}


def array_dict(raw):
    return {k:np.asarray(v) for k,v in raw.items()}


def serial(h):
    return {k:v.tolist() for k,v in h.items()}


def sections(path,q):
    """Azimuthal/time means on the native 5 by 8 grid; z/H and r/R bin centres."""
    p=load_dat(path); ans=[]
    for i in range(5):
        for j in range(8):
            k=(p['time_s']>=q['discard'])&(p['zbin']==i)&(p['rbin']==j)
            if np.any(k):
                means=[float(np.average(p[f][k],weights=p['cell_count'][k])) for f in ('uz_m_s','ur_m_s','void')]
                ans.append([(i+.5)/5,(j+.5)/8,*means])
    return ans


def analyze(out=run.OUT, dest=REF, names=None):
    out=Path(out);dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    records={}; metrics={}; rejected={}; controls={}; pending=[];seen=set();stop_data={}
    for history in sorted(out.glob('*/history.dat')):
        d=history.parent; name=d.name; done=d/'completed.json'
        if names is not None and name not in names:continue
        seen.add(name)
        if not done.is_file():
            log=(d/'run.log').read_text()
            fail=re.search(r'(Unstable liquid|Nonphysical bubble speed) at [0-9.]+',log)
            if fail:
                rejected[name]=fail[0]
                tail=load_dat(history)
                stop_data[name]={key:tail[key][-5:].tolist() for key in ('time_s','rho_min','rho_max','max_mach')}
            else:pending.append(name)
            continue
        ident=json.loads(done.read_text());q=ident['case'];h=load_dat(history)
        m=summarize(h,q);metrics[name]=m
        profile=sections(d/'profiles.dat',q)
        records[name]={'history':serial(h),'identity':ident,'rz_profile':profile,
                       'middle_height_profile':[row[1:] for row in profile if row[0]==.5]}
        if q['single'] and not q['fluid']:
            s=load_dat(d/'single.dat');records[name]['single']=serial(s)
            tau,position,speed=still_reference(q)
            controls['single']=dict(analytic_exit_s=tau,simulated_exit_s=m['residence_exits_s'],
                max_position_error_m=float(max(abs(position(s['time_s'])-s['z_m']))),
                max_speed_error_m_s=float(max(abs(speed(s['time_s'])-s['vz_m_s']))))
        if name=='primary_nocoupling_nowall_n18':
            tau=still_reference(q)[0];Q=q['feed']*math.pi*(q['column']/2)**2
            controls['still_feed']=dict(analytic_fraction=Q*tau/(q['liquid']+Q*tau),analytic_residence_s=tau,
                                        simulated_fraction=m['gas_fraction'])
    if names is not None:pending.extend(sorted(set(names)-seen))
    if pending:raise ValueError('Runs still in progress or incomplete: '+', '.join(pending))
    q=records[PRIMARY]['identity']['case']
    obs=target(tomllib.loads(run.E.read_text())['fig7'],q)
    controls['release_sensitivity']=release_sensitivity(q)
    builds={}
    for p in sorted(out.glob('build*/build.json')):
        meta=json.loads(p.read_text())
        builds[p.parent.name]={key:meta[key] for key in ('vendor_integrity','compiler','source_sha256')}
    provenance=dict(builds=builds,protocol_sha256=run.sha(run.HERE/'protocol.toml'),wild_evidence_sha256=run.sha(run.E),
        simulation_uses=['Wild Fig. 4 high-rate size','Wild Fig. 5 high-rate size histogram for optional cases'],
        isolated_case='free_rise/reference/summary.json :: flow/axi_wild_11/late_relative_rise_m_s',
        independent_clean_terminal_m_s=run.isolated_speed(),comparison_uses='Wild Fig. 7 high-rate water square')
    result=dict(primary=PRIMARY,provenance=provenance,observation=obs,primary_relative_error=metrics[PRIMARY]['gas_fraction']/obs['gas_fraction']-1,
        hydraulic_scenario='Two-way coupled dilute particles and 3D OpenLB water; Fig. 7 first used in comparison.',
        quality_rule=dict(max_density_departure=DENSITY_LIMIT,max_mach=MACH_LIMIT,scope='Full time record. Accuracy diagnostic for comparing completed runs.'),
        checks=controls,cases=metrics,stopped_runs=rejected,final_samples_before_stop=stop_data,stable_forever_claimed=False,oxygen_simulated=False)
    data=json.dumps(records,separators=(',',':'),allow_nan=False).encode()
    (dest/'records.json.gz').write_bytes(gzip.compress(data,compresslevel=8,mtime=0))
    run.write(dest/'summary.json',result)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runs',type=Path,default=run.OUT)
    p.add_argument('--dest',type=Path,default=REF)
    opt=p.parse_args();r=analyze(opt.runs,opt.dest)
    print(f"{len(r['cases'])} completed; {len(r['stopped_runs'])} stopped; primary gas fraction {r['cases'][PRIMARY]['gas_fraction']:.7f}")
