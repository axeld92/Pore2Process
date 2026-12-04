"""Collect verified passage histories and plot uptake and liquid-slug mixing."""
import argparse
from pathlib import Path
import tomllib

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from .carrier import HERE, OUT
from . import transport


def measure_grid(grid,series):
    meta=read_json(grid/'geometry.json')
    record={key:meta[key] for key in ('n','m','nr','liquid_fraction','maximum_relative_area_difference',
                                     'maximum_radial_rescale_fraction','relative_projection_max',
                                     'periodic_closure_max','gas_volume_H3_range','steady_projection') if key in meta}
    record.update(series,geometry_sha256=sha(grid/'geometry.json'),series_sha256=sha(grid/'series.json'))
    if series['flow_model']!='manufactured rotating sphere':
        duration_star=np.diff(series['crossings_star'])
        record['mean_bubble_speed_m_s_per_passage']=(4*transport.first.U0/duration_star).tolist()
    snapshots=meta.get('secondary_contours',[])
    if snapshots:
        t=np.array([r['t_star'] for r in snapshots])
        tf=np.array(series['crossings_star'])
        areas=np.array([r['main_area_H2'] for r in snapshots])
        secondary=np.array([r['secondary_area_fraction'] for r in snapshots])
        record['main_area_H2_at_crossings']=np.interp(tf,t,areas).tolist()
        included=(t>=tf[0])&(t<=tf[-1])
        record['peak_secondary_fraction_of_area']=float(secondary[included].max())
        record['secondary_area_fraction_at_crossings']=np.interp(tf,t,secondary).tolist()
    return record


def measure_carrier(folder):
    """Retain the native diffuse gas inventory before imposing sharp-volume conservation."""
    series=read_json(folder/'passage.json')
    hydro=folder/'hydro.csv'
    if sha(hydro)!=series['history_sha256']:
        raise ValueError('The native flow history changed after its crossings were identified')
    rows=np.genfromtxt(hydro,delimiter=',',names=True)
    n=series['n']
    t=rows['step']*.36/n**2
    crossings=np.asarray(series['crossings_star'])
    gas_at_crossings=np.interp(crossings,t,rows['gas_volume'])/n**3
    return dict(n=n,source_directory=folder.name,history_sha256=sha(hydro),
                phase_gas_volume_H3_at_crossings=gas_at_crossings.tolist(),
                end_relative_gas_volume_change=float(gas_at_crossings[-1]/gas_at_crossings[0]-1))


def field(run,output):
    """Volume-average the continuously evolved 3D solution using the same replica weights as the inventory."""
    import pyvista as pv
    spec=read_json(run/'summary.json')
    if spec['mode']!='backward': raise ValueError('The field requires a backward concentration run')
    reps,tile=spec['replicas'],spec['tile']; eps=spec['liquid_fraction']
    raw=np.memmap(run/'samples.bin','<f8',mode='r',shape=(reps,tile**2*60,7))
    shape=(32,10,10); low=np.array([-2.,-.5,-.5]); size=np.array([4.,1.,1.])
    v=np.zeros((reps,np.prod(shape))); mass=np.zeros_like(v); hits=np.zeros(v.shape[1],int)
    for i,row in enumerate(raw):
        weight=row[:,0]*(eps/row[:,0].sum())
        idx=np.clip(((row[:,1:4]-low)*shape/size).astype(int),0,np.array(shape)-1)
        slot=np.ravel_multi_index(idx.T,shape)
        reached=row[:,4]>=0
        v[i]=np.bincount(slot,weights=weight,minlength=v.shape[1])
        mass[i]=np.bincount(slot,weights=weight*reached,minlength=v.shape[1])
        hits+=np.bincount(slot[reached & (weight>0)],minlength=v.shape[1])
    volume=v.mean(0); wet=volume>0
    c=np.full(len(volume),np.nan); c[wet]=mass.mean(0)[wet]/volume[wet]
    se=np.full(len(volume),np.nan)
    se[wet]=(mass[:,wet]-v[:,wet]*c[wet]).std(0,ddof=1)/(np.sqrt(reps)*volume[wet])
    scale=transport.first.H*1e6
    mesh=pv.ImageData(dimensions=np.array(shape)+1,spacing=size*scale/shape,origin=low*scale)
    for key,x in [('oxygen_C_over_Csat',c),('mc_standard_error',se),
                  ('liquid_volume_over_whole_cell',volume),('volume_weighted_oxygen_over_whole_cell',mass.mean(0)),
                  ('absorbed_trajectories',hits)]:
        mesh.cell_data[key]=x.reshape(shape).ravel(order='F')
    mesh.set_active_scalars('oxygen_C_over_Csat'); mesh.save(output)
    cells=pv.read(output).cell_data
    inventory=np.nansum(cells['oxygen_C_over_Csat']*cells['liquid_volume_over_whole_cell'])/eps
    if abs(inventory-spec['result']['bulk_saturation']['mean'])>1.e-12:
        raise ValueError('The exported field fails its liquid oxygen balance')
    return dict(source_run=run.name,passage=spec['passages'],grid_cells=list(shape),coordinates='micrometres',
                integrated_liquid_saturation=float(inventory),sha256=sha(output))


def compare_inventories(forward,backward):
    """Compare cumulative absorbed oxygen with independent samples of the final liquid."""
    j=backward['passages']
    if forward['grid']!=backward['grid'] or forward['passages']<j:
        raise ValueError('Independent inventories require the same flow, grid and endpoint')
    f=forward['result']['passages'][j-1]['bulk_saturation']
    b=backward['result']['bulk_saturation']
    difference=f['mean']-b['mean']
    se=float(np.hypot(f['se'],b['se']))
    # The smaller replicate count gives a conservative interval for independent estimates.
    df=min(forward['replicas'],backward['replicas'])-1
    return dict(passage=j,forward_saturation=f['mean'],backward_saturation=b['mean'],
                difference=difference,combined_se=se,halfwidth=transport.critical(df,.95)*se)


def plot(r,path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig=plt.figure(figsize=(11.1,7.2),layout='constrained')
    gs=fig.add_gridspec(2,2,height_ratios=(1.12,1))
    moving,held,spatial=fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,:])
    runs=r['runs']
    def rates(ax,key,color,shape,label):
        rows=runs[key]['result']['passages']
        x=[v['passage'] for v in rows]
        y=[v['kLa_cell_s_inv']['mean'] for v in rows]
        e=[v['kLa_cell_s_inv']['halfwidth'] for v in rows]
        ax.errorbar(x,y,e,fmt=shape+'-',lw=1.25,ms=4,capsize=2,color=color,label=label)
    rates(moving,'moving_40','#076c60','o','40 flow cells across')
    rates(moving,'moving_32','#b75b30','s','32 flow cells across')
    prior=r['first_passage']['kLa_cell_s_inv']
    moving.errorbar(1,prior['mean'],prior['halfwidth'],fmt='D',ms=5,mfc='white',color='#30343b',
                    capsize=2,label='Original 48-cell passage')
    moving.set(title='Bubble and flow evolved on every passage',xticks=[1,2,4,6,8,10],xlim=(.65,10.4))
    longest='held_long' if 'held_long' in runs else 'held_48'
    last=runs[longest]['passages']
    long_result=runs[longest]['result']
    points=long_result['passages']
    held.scatter([p['passage'] for p in points],[p['kLa_cell_s_inv']['mean'] for p in points],
                 color='#a4b2b7',s=8,label='Individual passages')
    groups=long_result['grouped_history']
    for i,g in enumerate(groups):
        k=g['kLa_cell_s_inv']
        held.errorbar((g['first']+g['last'])/2,k['mean'],k['halfwidth'],fmt='o',ms=4,capsize=2,color='#32798e',
                      label=f"{groups[0]['last']}-passage mean" if i==0 else None)
    late=long_result['late']
    for i,((a,b),v) in enumerate(zip(late['passage_ranges'],late['block_kla'],strict=True)):
        held.hlines(v['mean'],a-.45,b+.45,color='#1a4149',linewidth=3,label='Late block means' if i==0 else None)
        held.errorbar((a+b)/2,v['mean'],v['halfwidth'],fmt='none',ecolor='#1a4149',capsize=3)
    if 'held_long_coarse' in runs:
        coarse=runs['held_long_coarse']['result']['late']
        for i,((a,b),v) in enumerate(zip(coarse['passage_ranges'],coarse['block_kla'],strict=True)):
            held.errorbar((a+b)/2,v['mean'],v['halfwidth'],fmt='s',ms=4,mfc='white',color='#aa583b',capsize=2,
                          label='Coarser oxygen grid' if i==0 else None)
    ticks=[1,16,32,48,64,80,96] if last>32 else [1,8,16,24,32]
    held.set(title='48-cell flow held fixed after 6.0 ms',xticks=ticks,xlim=(-.3,last+.7))
    for ax in (moving,held):
        ax.set(xlabel='Passage number',ylabel=r'$k_La$ per total volume (s⁻¹)',ylim=(0,None))
        ax.legend(frameon=False,fontsize=8)
    original=r['first_passage']
    held_mixing=[(1,original['core_saturation'],original['outer_saturation'])]
    moving_mixing={32:[],40:[]}
    for name,run in runs.items():
        if run['mode']!='backward': continue
        entry=(run['passages'],run['result']['core_saturation'],run['result']['outer_saturation'])
        if name.startswith('held_mix'): held_mixing.append(entry)
        elif name.startswith('moving_mix') or name=='check_32_mix_6':
            moving_mixing[run['n']].append(entry)
    for idx,color,label in [(1,'#355b91','Slug centre'),(2,'#c1682d','Surrounding slug liquid')]:
        for group,mark,kind in [(held_mixing,'o--','48-cell extension'),
                                (moving_mixing[32],'s','32-cell moving flow'),
                                (moving_mixing[40],'^','40-cell moving flow')]:
            data=sorted(group,key=lambda v:v[0])
            x=[v[0] for v in data]; y=[100*v[idx]['mean'] for v in data]; err=[100*v[idx]['halfwidth'] for v in data]
            spatial.errorbar(x,y,err,fmt=mark,color=color,lw=1,ms=5,mfc=color if group is held_mixing else 'white',
                             capsize=2,label=f'{label}, {kind}')
    last_mix=max(e[0] for e in held_mixing)
    ticks=[i for i in (1,3,6,10,16,32,64,96) if i<=last_mix]
    spatial.set(xlabel='Passage number (log scale)',ylabel='Oxygen (% of saturation)',title='Mixing in the gas-free liquid slug',
                ylim=(0,None),xscale='log',xlim=(.88,last_mix*1.15))
    spatial.set_xticks(ticks,labels=[str(i) for i in ticks])
    spatial.legend(frameon=False,fontsize=8,ncol=2,loc='upper left')
    for ax in (moving,held,spatial):
        ax.spines[['right','top']].set_visible(False); ax.set_axisbelow(True)
        ax.grid(axis='y',alpha=.35,color='#bbc5c8')
    fig.savefig(path,dpi=175); plt.close(fig)


def publish(protocol,output):
    plan=tomllib.loads(protocol.read_text()); output.mkdir(parents=True,exist_ok=True)
    previous=read_json(HERE.parent/'passage/reference/summary.json')
    old=previous['field']
    def adapt(v): return dict(mean=v['mean'],se=v['se'],halfwidth=v['mc95_halfwidth'])
    report=dict(protocol_sha256=sha(protocol),first_passage=dict(core_saturation=adapt(old['slug_core_saturation']),
                outer_saturation=adapt(old['slug_outer_saturation']),
                kLa_cell_s_inv=adapt(previous['runs']['passage_forward']['result']['kLa_total_s_inv'])),
                runs={},grids={})
    for role,name in plan['runs'].items():
        folder=OUT/name; s=read_json(folder/'summary.json'); grid=OUT/s['grid']
        if sha(folder/'samples.bin')!=s['raw_sha256'] or sha(grid/'geometry.json')!=s['geometry_sha256']:
            raise ValueError(f'The archived input or result for {role} changed')
        if s['grid'] not in report['grids']:
            report['grids'][s['grid']]=measure_grid(grid,s['series'])
        raw=np.memmap(folder/'samples.bin','<f8',mode='r',shape=(s['replicas'],s['tile']**2*60,7))
        times=np.asarray(s['series']['crossings_star'][:s['passages']+1])
        if s['mode'] in ('forward','backward'):
            fn=transport.forward if s['mode']=='forward' else transport.backward
            recalculated=fn(raw,times,s['liquid_fraction'])
            for metric in ('mean','se','halfwidth'):
                if not np.isclose(recalculated['whole_run_kLa_cell_s_inv'][metric],
                                  s['result']['whole_run_kLa_cell_s_inv'][metric],rtol=1e-10,atol=1e-14):
                    raise ValueError(f'Recalculated oxygen uptake for {role} differs')
            if role=='moving_32':
                first_six=transport.forward(raw,times[:7],s['liquid_fraction'])
                recalculated['first_six_passages']={
                    'whole_run_kLa_cell_s_inv':first_six['whole_run_kLa_cell_s_inv'],
                    'late':first_six['late']
                }
            s['result']=recalculated
        elif s['mode']=='nodiff':
            endpoint_file=folder/'endpoints.bin'
            positions=np.memmap(endpoint_file,'<f8',mode='r',shape=(*raw.shape[:2],3))
            checked=transport.uniform_tracer(raw,positions,grid,read_json(grid/'geometry.json'),times[-1])
            for key,value in checked.items():
                saved=s['result'][key]
                if isinstance(value,dict):
                    saved=[saved[k] for k in value]
                    value=list(value.values())
                if not np.allclose(value,saved,rtol=1e-10,atol=1e-14):
                    raise ValueError(f'The re-integrated {key} for {role} differs')
            s['result']=checked
            s['endpoints_sha256']=sha(endpoint_file)
        entry={k:v for k,v in s.items() if k!='series'}
        entry['source_run']=name
        report['runs'][role]=entry
    original=previous['runs']['moving_40_forward']
    earlier_hashes=previous['grids'][original['grid_digest']]['native_sha256']
    complete=read_json(OUT/report['runs']['moving_40']['grid']/'geometry.json')['native_sha256']
    if complete[:len(earlier_hashes)]!=earlier_hashes:
        raise ValueError('The moving 40-cell continuation differs from the archived first-passage flow')
    report['matched_native_first_passage_volumes_40']=len(earlier_hashes)
    report['native_flows']={role:measure_carrier(OUT/name) for role,name in plan['flows'].items()}
    pairs=[('moving_32_three_coarse','moving_mix_3'),('moving_32_half_cadence_six','check_32_mix_6'),
           ('moving_40','moving_mix_6'),('moving_32','moving_mix_10'),
           ('held_48','held_mix_32'),('held_long','held_mix_96')]
    report['independent_inventories']={
        b:compare_inventories(report['runs'][f],report['runs'][b]) for f,b in pairs
    }
    report['field']=field(OUT/plan['runs']['moving_mix_10'],output/'oxygen_after_ten_passages.vti')
    report['source_sha256']={p.name:sha(p) for p in sorted(HERE.glob('*.py'))}
    write_json(output/'summary.json',report)
    plot(report,output/'passages.png')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol',type=Path,default=HERE/'protocol.toml'); p.add_argument('--output',type=Path,default=HERE/'reference')
    a=p.parse_args(); publish(a.protocol,a.output)
