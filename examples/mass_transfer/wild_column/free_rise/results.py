"""Recalculate the finite-window comparison from flow histories and native particle counts."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from . import run,native,study
from .. import run as base

AXI=[f'axi_{kind}_{i}' for kind in ('small','room','wild') for i in (9,10,11)]
PAIRS=[f'v_{kind}_{i}' for i in ('5','6') for kind in ('side','stagger','inline')]+['v_side_n80','v_stagger_n80','v_inline_n80']
EXTRA=['v_dense_6','v_dilute_6','v_rest_5','v_mixed_6','v_mixshort_6']
CONTROL=['control_static_matched','control_translation_matched','control_rotation_matched']
TG=math.sqrt(run.D/9.80665)

def measured_shape(d_mm):
    s=base.read(base.ROOT/'literature/sources/duineveld1995/evidence.toml')
    def reading(prefix,ykey):
        p=s['plot'];xx,yy=np.array(p[prefix+'_bracketing_marks_px']).T
        xx=np.interp(xx,p[prefix+'_x_px'],p[prefix+'_diameter_mm'])
        yy=np.interp(yy,p[prefix+'_y_px'][::-1],p[ykey][::-1])
        if not xx[0]<=d_mm<=xx[1]:raise ValueError('Extrapolation outside printed markers')
        return dict(interpolated=float(np.interp(d_mm,xx,yy)),bracket_diameters_mm=xx.tolist(),bracket_values=yy.tolist())
    return dict(speed_m_s=reading('speed','speed_m_s'),aspect=reading('shape','shape_aspect_ratio'),
                small_bubble=s['small'],temperature_C=s['temperature_C'])

def flow(name):
    p=run.OUT/name;c=run.case(name)
    if not(p/'completed.json').exists():raise ValueError('Incomplete flow '+name)
    a=np.loadtxt(p/'history.dat',skiprows=1);late=a[a[:,0]>=.75*c['end']-1e-7]
    if abs(a[-1,0]-c['end'])>1e-6:raise ValueError('Truncated time series')
    grid=c.get('cells',2**c['lev']);start=a[a[:,0]==0,3].sum()
    sums=[a[a[:,0]==t,3].sum() for t in np.unique(a[:,0])]
    v=dict(cells_per_diameter=grid/c['width'],width_d=c['width'],end_s=float(a[-1,1]),
        late_relative_rise_m_s=float(np.mean(late[:,7])),late_speed_range_m_s=[float(late[:,7].min()),float(late[:,7].max())],
        aspect=float(late[:,8].mean()),mean_liquid_up_m_s=float(late[:,9].mean()),
        local_peak_wake_mean_m_s=float(late[:,10].mean()),
        max_gas_drift_from_centroid_accounting=float(max(abs(x/start-1) for x in sums)),
        end_gas_drift_from_centroid_accounting=float(sums[-1]/start-1))
    if c['mode']=='3d':
        holdups=[];gasflux=[];still_peaks=[]
        for f in sorted(p.glob('frame_*.f32')):
            u=np.memmap(f,mode='r',dtype='<f4',shape=(grid,grid,grid,4));g=1.-u[...,0]
            if not c['grav']:
                still_peaks.append(float(np.max(np.linalg.norm(u[u[...,0]>.999,1:],axis=1))*math.sqrt(c['props'][0]*9.80665)))
            holdups.append(float(g.mean(dtype=np.float64)));gasflux.append(float(np.mean(g*u[...,1],dtype=np.float64))*math.sqrt(c['props'][0]*9.80665)*100.)
        if still_peaks:v['peak_saved_pure_water_speed_m_s']=max(still_peaks)
        v.update(initial_holdup=holdups[0],max_relative_gas_volume_change=float(np.max(np.abs(np.array(holdups)/holdups[0]-1))),
                 full_transient_superficial_gas_cm_s=float(np.trapezoid(gasflux,dx=1/(len(gasflux)-1))),
                 late_superficial_gas_cm_s=float(np.mean(gasflux[math.ceil(.75*(len(gasflux)-1)):])),
                 bubble_diameters_mm=[2*q[3]*c['props'][0]*1e3 for q in c['centres']])
    return v

def pack_counts(p,key,book):
    meta=json.loads((p/(key+'.json')).read_text())
    counts=np.loadtxt(p/(key+'.counts'),skiprows=1,ndmin=2)
    book[p.name+'/'+key]=dict(inputs=meta['inputs'],rows=counts.tolist())
    m=meta['inputs']['mode']
    a=meta['rate_per_s'] if m==0 else meta['saturation']
    v=dict(mean=a['mean'],se=a['se'],paths=meta['liquid_samples'],swept=meta['swept_hits'],hits=meta['gas_hits'])
    if m==0:v.update(kL_m_s=meta['kL_m_s']['mean'],area_m_inv=meta['area_m_inv']['mean'])
    return v

def budget(flux,inventory,duration):
    f,fs=flux['mean'],flux['se'];x,xs=inventory['mean'],inventory['se']
    predicted=f*duration;delta=predicted-x;err=math.hypot(fs*duration,xs)
    return dict(duration_s=duration,from_surface_saturation=predicted,from_inventory_saturation=x,
                surface_effective_kLa_per_s=-math.log1p(-predicted)/duration,
                inventory_effective_kLa_per_s=-math.log1p(-x)/duration,
                surface_kLa_sampling_se=fs/(1-predicted),inventory_kLa_sampling_se=xs/((1-x)*duration),
                difference_standard_errors=delta/err,relative_difference=(predicted-x)/x)

def exact_control():
    d=run.D;tg=TG;D=run.TARGET['D_m2_s'];L=3*d;radius=d/2.;A=4*math.pi*radius**2/(L**3-4*math.pi*radius**3/3)
    def mass(t):return A*(D*t/radius+2*math.sqrt(D*t/math.pi))
    def surface(t0,t1,gap):
        # Analytical gradient at the same finite launch distance as the particle sample.
        delta=gap*math.sqrt(D*tg);u,w=np.polynomial.legendre.leggauss(160);t=.5*((t1-t0)*u+t0+t1)*tg
        surv=1-radius/(radius+delta)*np.array([math.erfc(delta/math.sqrt(4*D*v)) for v in t])
        return float(A*D/delta*np.dot(w,surv)*.5)
    return dict(zero_gap_true_late_rate=(mass(4*tg)-mass(3*tg))/tg,finite_gap_late_rate=surface(3,4,.15),
                finite_gap_all_rate=surface(0,4,.13),true_inventory_end=mass(4*tg))

def pilots():
    out={}
    for key in native.PILOTS:
        p=run.OUT/('pilot_'+key);c=(p/'case.in').read_text().split();a=np.loadtxt(p/'history.dat',skiprows=1,ndmin=2);late=a[a[:,0]>=.75*a[-1,0]]
        pure=[]
        for snap in p.glob('frame_*.f32'):
            field=np.fromfile(snap,dtype='<f4').reshape(-1,4)
            pure.append(float(np.linalg.norm(field[field[:,0]>.999,1:],axis=1).max()))
        out[key]=dict(max_pure_water_speed_in_saved_fields_m_s=max(pure),config=(p/'case.in').read_text(),completed=int(a[-1,0])==int(c[4]),
                     last_recorded_step=int(a[-1,0]),end_s=float(a[-1,1]),max_observed_liquid_speed_m_s=float(a[:,9].max()),
                     end_max_liquid_speed_m_s=float(a[-1,9]),final_log_line=(p/'log').read_text().splitlines()[-1],
                     last_quarter_gas_centroid_speed_m_s=float(np.polyfit(late[:,1],late[:,6],1)[0]*float(c[8])/int(c[0])) if len(late)>2 else None)
    return out

def collect(book):
    data=dict(high_aeration=run.TARGET,held_out_high_kLa_per_s=base.measured()[1],analytical=exact_control(),
              observation_at_case_diameter=measured_shape(run.D*1000),native_flow=pilots(),flow={},oxygen={},controls={})
    for name in AXI+PAIRS+EXTRA:data['flow'][name]=flow(name)
    data['provenance']=dict(
        basilisk_tarball_sha256=run.TARBALL_SHA,
        openlb_vendor_integrity=json.loads((run.OUT/'build/build.json').read_text())['vendor_integrity'],
        openlb_compiler=json.loads((run.OUT/'oxygen_build/build.json').read_text())['compiler'],
        compiled_binary_sha256={key:base.sha(run.BUILD/path) for key,path in [('3d','carrier_3d'),('3d_sized','carrier_3d_sized'),('axi','carrier_axi'),('openlb_flow','build/rise'),('openlb_oxygen','oxygen/oxygen')]},
        sources_sha256={str(p.relative_to(run.HERE)):base.sha(p) for p in sorted(run.HERE.rglob('*')) if p.suffix in ('.py','.cpp','.c') and p.is_file()},
        input_evidence_sha256={key:base.sha(k) for key,k in [('wild',base.EVIDENCE),('duineveld',base.ROOT/'literature/sources/duineveld1995/evidence.toml'),('protocol',run.HERE/'protocol.toml')]})
    data['mixed_size_topology']=json.loads((run.OUT/'v_mixed_6/topology.json').read_text())
    for p in CONTROL:
        w={k:pack_counts(run.OUT/p,k,book) for k in ('exact','zero_all','zero_inv')}
        w['budget']=budget(w['zero_all'],w['zero_inv'],4*TG);data['controls'][p]=w
    for name in PAIRS+['v_dense_6','v_dilute_6','v_mixshort_6']:
        p=run.OUT/name;mix=name=='v_mixshort_6'
        keys=[('mix_flux' if mix else 'matched_flux'),('mix_inventory' if mix else 'matched_inventory'),('mix_early' if mix else 'matched_late')]
        for k in (j[0] for j in study.MAIN+study.SENS+study.PRECISION):
            if (p/(k+'.json')).exists() and k not in keys:keys.append(k)
        expected=[]
        if name in study.PAIR or name.endswith('n80'):expected += [x[0] for x in study.MAIN]
        if name.endswith('n80'):expected += [x[0] for x in study.PRECISION]
        if name in ('v_side_6','v_stagger_6','v_side_n80','v_stagger_n80'):expected += [x[0] for x in study.SENS]
        if name in ('v_side_6','v_stagger_6'):expected += ['width16_late','width29_late']
        for item in expected:
            if not(p/(item+'.json')).exists():raise ValueError('Missing experiment '+name+'/'+item)
        if name in study.PAIR:keys+=['all_flux','inventory','advection']
        for tag in ('width16','width29'):
            if (p/(tag+'_late.json')).exists():keys += [tag+'_'+k for k in ('flux','inventory','late')]
        sample={k:pack_counts(p,k,book) for k in keys}
        t=data['flow'][name]['end_s'];bp=budget(sample[keys[0]],sample[keys[1]],t)
        entry=dict(samples=sample,budget=bp,chart=json.loads((p/'chart_matched/summary.json').read_text()),
                   matching=json.loads((p/'chart_matched/matching.json').read_text()))
        for tag in ('width16','width29'):
            if tag+'_late' in sample:entry[tag+'_budget']=budget(sample[tag+'_flux'],sample[tag+'_inventory'],t)
        if 'inventory' in sample:entry['original_budget']=budget(sample['all_flux'],sample['inventory'],t)
        if 'matched_fineflux' in sample:entry['refined_oxygen_budget']=budget(sample['matched_fineflux'],sample['matched_fineinventory'],t)
        if 'precise_inventory' in sample:
            entry['higher_statistics_budget']=budget(sample['precise_flux'],sample['precise_inventory'],t)
        if 'matched_inventory3' in sample:
            pre='precise_' if 'precise_inventory3' in sample else 'matched_'
            s3=sample[pre+'inventory3']['mean'];s4=sample[pre+'inventory']['mean'];dt=TG
            sf=sample['matched_late']['mean'];q=sf*dt/(1.-s3)
            entry['late_effective_kLa_per_s']=-math.log1p(-q)/dt
            entry['late_from_two_inventories_per_s']=math.log((1-s3)/(1-s4))/dt
            entry['late_inventory_sampling_se']=math.hypot(sample[pre+'inventory3']['se']/(1-s3),sample[pre+'inventory']['se']/(1-s4))/dt
        data['oxygen'][name]=entry
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=run.OUT/'verified')
    args=p.parse_args();args.output.mkdir(exist_ok=True,parents=True);book={}
    data=collect(book);blob=gzip.compress(json.dumps(book,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    (args.output/'counts.json.gz').write_bytes(blob)
    data['counts_sha256']=hashlib.sha256(blob).hexdigest()
    base.write(args.output/'summary.json',data)
    print(args.output)
if __name__=='__main__':main()
