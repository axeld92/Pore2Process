"""Collect native run records and bin backward oxygen samples in physical Cartesian space."""
import argparse
import hashlib
import json
from pathlib import Path
import tomllib

import numpy as np
import pyvista as pv

from pore2process_demo.io import read_json, sha, write_json
from .carrier import HERE, OUT, H
from .run import estimate


def field(run, output):
    rec=read_json(run/'summary.json')
    if rec['mode']!='backward' or sha(run/'samples.bin')!=rec['raw_sha256']:
        raise ValueError('The field needs the verified backward concentration samples')
    data=np.memmap(run/'samples.bin','<f8',mode='r',shape=(rec['reps'],rec['tile']**2*60,7))
    shape=np.array([32,10,10])
    low=np.array([-2.,-.5,-.5]); width=np.array([4.,1.,1.])
    volumes=[]; masses=[]; total=np.zeros(shape.prod(),int); hits=total.copy()
    groups={key:[] for key in ('slug_volume_fraction','slug_core_saturation','slug_outer_saturation')}
    for row in data:
        w=row[:,0]; pos=row[:,1:4]; oxygen=row[:,4]>=0
        index=np.clip(((pos-low)*shape/width).astype(int),0,shape-1)
        idx=np.ravel_multi_index(index.T,shape)
        volumes.append(np.bincount(idx,weights=w,minlength=len(total)))
        masses.append(np.bincount(idx,weights=w*oxygen,minlength=len(total)))
        total+=np.bincount(idx[w>0],minlength=len(total))
        hits+=np.bincount(idx[(w>0)&oxygen],minlength=len(total))
        slug=row[:,6]>0; core=np.max(abs(pos[:,1:]),axis=1)<.25
        groups['slug_volume_fraction'].append(w[slug].sum())
        for name,mask in [('slug_core_saturation',slug&core),('slug_outer_saturation',slug&~core)]:
            groups[name].append(w[oxygen&mask].sum()/w[mask].sum())
    volume=np.mean(volumes,axis=0); mass=np.mean(masses,axis=0)
    c=np.divide(mass,volume,out=np.full_like(volume,np.nan),where=volume>0)
    se=np.full_like(volume,np.nan); wet=volume>0
    se[wet]=(masses-c*volumes)[:,wet].std(0,ddof=1)/(np.sqrt(len(data))*volume[wet])
    mesh=pv.ImageData(dimensions=shape+1,spacing=width*H*1e6/shape,origin=low*H*1e6)
    for name,values in [('oxygen_C_over_Csat',c),('mc_standard_error',se),('liquid_volume_over_whole_cell',volume),
                        ('volume_weighted_oxygen_over_whole_cell',mass),('trajectories',total),('absorbed_trajectories',hits)]:
        mesh.cell_data[name]=values.reshape(shape).ravel(order='F')
    mesh.set_active_scalars('oxygen_C_over_Csat')
    mesh.save(output)
    # Reopen the published field and integrate it independently of the native report.
    saved=pv.read(output); cells=saved.cell_data
    integrated=float(np.nansum(cells['oxygen_C_over_Csat']*cells['liquid_volume_over_whole_cell']))
    if abs(integrated/rec['geometry']['liquid_fraction']-rec['result']['liquid_saturation']['mean'])>1e-11:
        raise ValueError('Exported 3D field disagrees with the native oxygen inventory')
    return dict(units='micrometres',dimensions_cells=shape.tolist(),absorbed_volume_over_cell=integrated,
                source_run=run.name,sha256=sha(output),**{k:estimate(v) for k,v in groups.items()})


def pocket_difference(primary, inclusive):
    """Use the same endpoint strata, Brownian seed and time step to compare the gas geometries."""
    rates=[]; previous=None
    for run in (primary,inclusive):
        rec=read_json(run/'summary.json')
        setup=tuple(rec[k] for k in ('seed','dt_us','reps','tile','end_star'))
        if previous is not None and setup!=previous:
            raise ValueError('The two pocket runs must use matching endpoint sampling')
        previous=setup
        raw=np.memmap(run/'samples.bin','<f8',mode='r',shape=(rec['reps'],rec['tile']**2*60,7))
        if sha(run/'samples.bin')!=rec['raw_sha256']:
            raise ValueError('Pocket-sensitivity samples changed')
        w=raw[:,:,0]; mass=(w*(raw[:,:,4]>=0)).sum(1)
        eps=rec['geometry']['liquid_fraction'] if run==primary else w.sum(1)
        rates.append(-eps*np.log1p(-mass/eps)/rec['geometry']['passage_s'])
    return estimate(rates[1]-rates[0])


def render(record,path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs=record['runs']
    a=runs['passage_forward']['result']; b=runs['passage_backward']['result']; early=runs['early_fine']['result']
    fig,(ax,profile)=plt.subplots(1,2,figsize=(10,3.65),layout='constrained')
    history=a['uptake_history']
    ends=np.array([r['time_ms'] for r in history]); starts=np.r_[0.,ends[:-1]]
    means=np.array([r['interval_kLa_total_s_inv']['mean'] for r in history])
    err=np.array([r['interval_kLa_total_s_inv']['mc95_halfwidth'] for r in history])
    ax.hlines(means,starts,ends,color='#146858',linewidth=2.6,label='One-eighth passage intervals')
    ax.errorbar(.5*(starts+ends),means,err,fmt='none',ecolor='#146858',capsize=2)
    ax.axhline(a['kLa_total_s_inv']['mean'],color='#222e38',ls='--',label='Whole passage')
    ax.hlines(record['earlier_kLa_total_s_inv'],.10,.20,linewidth=5,color='#bc5831',label='Earlier oxygen-layer estimate')
    ax.errorbar(.15,early['early_kLa_total_s_inv']['mean'],early['early_kLa_total_s_inv']['mc95_halfwidth'],
                fmt='o',markerfacecolor='white',markeredgecolor='#733719',color='#733719',ms=4,label='3D, same early interval')
    ax.set(xlabel='Time from first oxygen exposure (ms)',ylabel='Apparent $k_La$ per total volume (s⁻¹)',
           title='Oxygen uptake during one passage',xlim=(-.08,ends[-1]+.05),ylim=(0,None))
    ax.legend(frameon=False,fontsize=8)
    rows=b['axial_profile']; x=np.array([r['x_H'] for r in rows])*H*1e6
    v=np.array([r['saturation']['mean'] for r in rows])*100
    e=np.array([r['saturation']['mc95_halfwidth'] for r in rows])*100
    lo,hi=record['final_bubble_tips_um']
    profile.axvspan(lo,hi,color='#dedbd2',alpha=.65,label='Axial extent of bubble')
    profile.errorbar(x,v,e,fmt='.-',lw=1.2,color='#275275',capsize=2,label='Liquid cross-section mean')
    profile.axhline(100*b['slug_liquid_saturation']['mean'],ls='--',color='#527a8a',label='Gas-free slug mean')
    profile.set(xlabel='Position relative to bubble centre (µm)',ylabel='Dissolved oxygen (% of saturation)',
                title='Where the oxygen is at passage end',xlim=(-800,800),ylim=(0,None))
    profile.legend(frameon=False,fontsize=8)
    for axes in (ax,profile):
        axes.spines[['top','right']].set_visible(False)
        axes.grid(axis='y',color='#dce2e2',alpha=.6); axes.set_axisbelow(True)
    fig.savefig(path,dpi=175); plt.close(fig)


def publish(protocol,output):
    spec=tomllib.loads(protocol.read_text()); paths={k:OUT/v for k,v in spec['runs'].items()}
    output.mkdir(exist_ok=True,parents=True)
    old=read_json(HERE.parent/'whole_bubble/reference/summary.json')['cases']['moving64']['uptake']
    report=dict(earlier_kLa_total_s_inv=old['kLa_total_volume_s_inv'],earlier_liquid_fraction=old['liquid_holdup'],runs={},grids={})
    for name,folder in paths.items():
        raw=read_json(folder/'summary.json'); g=raw['geometry']
        key=hashlib.sha256(json.dumps(g['prepared_sha256'],sort_keys=True).encode()).hexdigest()
        stats={k:v for k,v in g.items() if k not in ('prepared_sha256','secondary_contours')}
        pockets=g.get('secondary_contours',[])
        if pockets:
            stats['peak_secondary_area_fraction']=max(r['secondary_area_fraction'] for r in pockets)
            stats['peak_secondary_gas_cells']=max(r['secondary_gas_cells'] for r in pockets)
        report['grids'][key]=stats
        result=raw['result'].copy()
        if name!='passage_forward': result.pop('uptake_history',None)
        if name!='passage_backward': result.pop('axial_profile',None)
        report['runs'][name]={k:v for k,v in raw.items() if k not in ('geometry','result')}
        report['runs'][name].update(source_run=folder.name,result=result,grid_digest=key)
    report['controls']=read_json(OUT/spec['controls']['planar_and_fourier']/'controls.json')
    report['field']=field(paths['passage_backward'],output/'oxygen_field.vti')
    report['paired_pocket_increase_s_inv']=pocket_difference(paths['pocket_matched_primary'],paths['all_contours'])
    report['carrier_passages']={}
    for name,folder in spec['flows'].items():
        record=read_json(OUT/folder/'passage.json')
        report['carrier_passages'][name]={k:v for k,v in record.items() if k!='frames'}
    final_grid=OUT/spec['controls']['passage_grid']
    digest=hashlib.sha256(json.dumps(read_json(final_grid/'geometry.json')['prepared_sha256'],sort_keys=True).encode()).hexdigest()
    if digest!=report['runs']['passage_backward']['grid_digest']:
        raise ValueError('Final bubble limits must come from the grid used for the concentration field')
    times=np.loadtxt(final_grid/'grid.txt',skiprows=2,ndmin=1)
    regions=np.loadtxt(final_grid/'regions.txt')
    end=report['runs']['passage_backward']['end_star']
    report['final_bubble_tips_um']=[float(np.interp(end,times,col)*H*1e6) for col in regions[:,:2].T]
    report['source_sha256']={p.name:sha(p) for p in sorted(HERE.iterdir()) if p.suffix in ('.py','.h','.cpp')}
    write_json(output/'summary.json',report)
    render(report,output/'passage.png')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol',type=Path,default=HERE/'protocol.toml')
    p.add_argument('--output',type=Path,default=HERE/'reference')
    a=p.parse_args(); publish(a.protocol,a.output)
