"""Compare native gas topology and cap thickness when changing phase mobility."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json,write_json
from . import diagnostics,series


def cap_widths(phi,centre):
    n=phi.shape[1]
    line=np.roll(phi[:,n//2-1:n//2+1,n//2-1:n//2+1].mean((1,2)),2*n-round(centre))
    widths=[]
    for indices in (np.arange(2*n,4*n),np.arange(2*n,-1,-1)):
        ray=line[indices]
        crossings=[]
        for level in (.1,.9):
            crossing=np.flatnonzero((ray[:-1]<level)&(ray[1:]>=level))
            if not len(crossing): raise ValueError('The connected bubble lacks a complete 10–90% cap profile')
            i=crossing[0]
            crossings.append(i+(level-ray[i])/(ray[i+1]-ray[i]))
        widths.append(float(crossings[1]-crossings[0]))
    return widths


def screen(source,tag,count):
    out=source.parent
    observed=out/('series-'+tag)
    if not observed.exists(): series.catalogue(source,observed,count,wait=True)
    record=read_json(observed/'passage.json')
    n=record['n']
    result=diagnostics.geometry(observed)
    widths=[]
    for row in record['frames']:
        if record['start_star']<=row['t_star']<=record['end_star']:
            raw=np.memmap(observed/row['file'],'<f8',mode='r',shape=(4*n,n,n,4))
            widths.append(cap_widths(raw[...,0],row['centre_x_lu']))
    w=np.asarray(widths)
    result.update(n=n,passages=count,flow=source.name,series=observed.name,
                  phase_mobility_ratio=record['flow'].get('phase_mobility_ratio',1.),
                  phase_tau=record['flow']['phase_tau'],mean_bubble_speed_m_s=record['mean_bubble_speed_m_s'],
                  gas_volume_drift=record['max_relative_native_phase_volume_drift'],phase_range=record['phase_range'],
                  cap_width_10_to_90_cells={k:dict(minimum=w[:,i].min(),median=np.median(w[:,i]),maximum=w[:,i].max())
                                             for i,k in enumerate(('front','rear'))})
    target=out/(tag+'-interface.json')
    write_json(target,result)
    print(target,result['ranges'],result['cap_width_10_to_90_cells'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('tag')
    p.add_argument('--count',type=int,default=3)
    a=p.parse_args()
    screen(a.source,a.tag,a.count)
