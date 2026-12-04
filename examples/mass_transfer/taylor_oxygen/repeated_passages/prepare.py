"""Prepare a continuous moving flow or extend it with a steadily translating bubble."""
import argparse
import os
from pathlib import Path
import shutil

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..passage import grid
from ..passage.pockets import isolate
from ..whole_bubble.surface import Frame
from .carrier import first


def link_field(source,target):
    try:
        os.link(source,target)
    except OSError:
        shutil.copyfile(source,target)


def principal_motion(grid_dir,history):
    """Compare native crossings with the first volume moment of the connected bubble.

    On a ray with outer axial coordinate x and cubed gas radius g, integration
    of position over the gas gives (3/4) x g**(4/3) times the chart volume.
    Four equal-weight Gauss points integrate over the angular cell.
    """
    meta=read_json(grid_dir/'geometry.json')
    times=np.fromstring((grid_dir/'grid.txt').read_text().splitlines()[2],sep=' ')
    box=grid.Box(meta['m'])
    gas=np.memmap(grid_dir/'gas.bin','<f8',mode='r',shape=(len(times),box.nc,4))
    xnodes=box.nodes[box.corners,0]
    offset=np.zeros(len(times))
    q=(.5-.5/np.sqrt(3),.5+.5/np.sqrt(3))
    for a in q:
        for b in q:
            weights=np.array([(1-a)*(1-b),a*(1-b),(1-a)*b,a*b])
            outer=(xnodes*weights).sum(1)
            for i,g in enumerate(gas):
                volume=(box.base*g.mean(1)).sum()
                offset[i]+=.75*(box.base*outer*(g*weights).sum(1)**(4./3.)).sum()/(4.*volume)
    native=history['frames']; n=history['n']
    centers=np.unwrap(np.array([f['centre_x_lu'] for f in native])*np.pi/(2*n))*2/np.pi
    x=np.interp(times,[f['t_star'] for f in native],centers)+offset
    crossings=np.asarray(history['crossings_star'])
    x0=np.interp(crossings[0],times,x)
    travel=np.interp(crossings,times,x)-x0
    return dict(principal_travel_H_at_crossings=travel.tolist(),
                max_period_distance_error_fraction=float(np.max(abs(np.diff(travel)/4.-1))))


def moving(flow,output,m,nr,stride=1):
    history=read_json(flow/'passage.json')
    grid.prepare(flow,output,m,nr,stride)
    write_json(output/'series.json',dict(flow_model='continuously evolved OpenLB flow',
        crossings_star=history['crossings_star'],native_series_sha256=sha(flow/'passage.json'),
        **principal_motion(output,history)))


def hold(flow,original,output,count):
    if count<2:
        raise ValueError('The extension requires at least two passages')
    rec=read_json(flow/'passage.json')
    meta=read_json(original/'geometry.json')
    rows=rec['frames']
    if rec['n']!=meta['n'] or [r['sha256'] for r in rows]!=meta['native_sha256']:
        raise ValueError('The 3D flow and fitted grid come from different native observations')
    m,nr,n=meta['m'],meta['nr'],meta['n']
    box=grid.Box(m)
    lines=(original/'grid.txt').read_text().splitlines()
    edges=np.fromstring(lines[1],sep=' '); times=np.fromstring(lines[2],sep=' ')
    center=np.unwrap(np.array([r['centre_x_lu'] for r in rows])*np.pi/(2*n))*2/np.pi
    speed=np.gradient(center,times,edge_order=2)[-1]
    hist=np.genfromtxt(flow/'hydro.csv',delimiter=',',names=True)
    native_time=hist['step']*.36/n**2
    measured=np.unwrap(hist['centre_x']*np.pi/(2*n))*2/np.pi
    distance=np.interp(times[-1],native_time,measured)-np.interp(first.START,native_time,measured)
    joined=times[-1]
    stops=np.r_[first.START,rec['end_star'],joined+(4*np.arange(2,count+1)-distance)/speed]
    if not stops[1]<joined<stops[2] or speed<=0.:
        raise ValueError('The last moving observation must lie between passages one and two')
    frame_path=flow/rows[-1]['file']
    if sha(frame_path)!=rows[-1]['sha256']:
        raise ValueError('The terminal native field changed')
    output.mkdir(parents=True,exist_ok=False)
    for i in range(len(times)-1):
        path=original/f'flow{i}.bin'
        if sha(path)!=meta['prepared_sha256'][path.name]:
            raise ValueError('A moving flow interval changed')
        link_field(path,output/path.name)
    for name in ('gas.bin','grid.txt','regions.txt'):
        if sha(original/name)!=meta['prepared_sha256'][name]:
            raise ValueError('The moving geometry changed')
    old_gas=np.memmap(original/'gas.bin','<f8',mode='r',shape=(len(times),box.nc,4))
    g=np.empty(len(box.nodes)); g[box.corners]=old_gas[-1]
    if not np.array_equal(g[box.corners],old_gas[-1]):
        raise ValueError('Inconsistent shared surface coordinates at the join')
    frame=Frame(frame_path,n,center[-1]*n,speed)
    isolate(frame)
    faces=grid.physical_faces(frame,speed,box,g,np.zeros_like(g),edges)
    steady=output/f'flow{len(times)-1}.bin'
    check=grid.write_interval(steady,box,g,g,1.,edges,faces,faces)
    extra=stops[2:]
    for i in range(1,len(extra)):
        link_field(steady,output/f'flow{len(times)-1+i}.bin')
    with (output/'gas.bin').open('wb') as f:
        old_gas.tofile(f)
        for _ in extra:
            old_gas[-1].tofile(f)
    regions=np.loadtxt(original/'regions.txt')
    np.savetxt(output/'regions.txt',np.vstack((regions,np.repeat(regions[-1:],len(extra),axis=0))))
    times=np.r_[times,extra]
    (output/'grid.txt').write_text(f'{m} {nr} {len(times)} {first.START:.17g} {stops[-1]:.17g}\n'+
                                   lines[1]+'\n'+' '.join(map(str,times))+'\n')
    write_json(output/'geometry.json',dict(n=n,m=m,nr=nr,start_star=first.START,end_star=stops[-1],
        liquid_fraction=meta['liquid_fraction'],source_geometry_sha256=sha(original/'geometry.json'),
        last_shape_sha256=sha(frame_path),steady_flux_sha256=sha(steady),steady_projection=check,
        maximum_relative_area_difference=meta['maximum_relative_area_difference'],
        maximum_radial_rescale_fraction=meta['maximum_radial_rescale_fraction']))
    write_json(output/'series.json',dict(flow_model='moving first passage followed by fixed translating flow',
            crossings_star=stops.tolist(),held_from_t_star=joined,held_speed_m_s=speed*first.U0,
            displacement_at_join_H=distance,native_series_sha256=sha(flow/'passage.json')))
    print(output,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('moving','hold'))
    p.add_argument('flow',type=Path); p.add_argument('output',type=Path)
    p.add_argument('--original-grid',type=Path); p.add_argument('--passages',type=int,default=32)
    p.add_argument('--m',type=int,default=24); p.add_argument('--radial',type=int,default=32)
    p.add_argument('--stride',type=int,default=1)
    a=p.parse_args()
    if a.action=='moving': moving(a.flow,a.output,a.m,a.radial,a.stride)
    else: hold(a.flow,a.original_grid,a.output,a.passages)
