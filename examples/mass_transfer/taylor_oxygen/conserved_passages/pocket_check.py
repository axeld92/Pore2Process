"""Measure the sensitivity of the oxygen inventory to the detached native gas contours."""
import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..passage.pockets import isolate
from ..repeated_passages import transport
from ..whole_bubble.surface import Frame
from . import oxygen


def prepare(observed,grid,target):
    series=read_json(observed/'passage.json')
    meta=read_json(grid/'geometry.json')
    n=series['n']
    rows=series['frames'][::meta['stride']]
    if rows[-1]!=series['frames'][-1]: rows=rows+[series['frames'][-1]]
    if [row['sha256'] for row in rows]!=meta['native_sha256']:
        raise ValueError('The detached contours and connected surface must use identical native fields')
    with TemporaryDirectory(dir=target.parent,prefix='pockets-') as temp:
        work=Path(temp)/'grid'
        work.mkdir()
        for path in grid.iterdir():
            if path.name!='geometry.json':
                os.link(path,work/path.name)
        pocket_hashes={}
        for i,row in enumerate(rows):
            frame=Frame(observed/row['file'],n,row['centre_x_lu'],0.)
            path=work/f'pocket{i}.bin'
            stats=isolate(frame,path)
            if stats['secondary_gas_cells']!=meta['secondary_contours'][i]['secondary_gas_cells']:
                raise ValueError('The detached native gas masks differ')
            pocket_hashes[path.name]=sha(path)
        meta['prepared_sha256'].update(pocket_hashes)
        meta['connected_grid_sha256']=sha(grid/'geometry.json')
        write_json(work/'geometry.json',meta)
        work.rename(target)


def compare(observed,grid,count,tile,reps,dt,threads):
    target=grid.parent/(grid.name+'-pockets')
    if not target.exists(): prepare(observed,grid,target)
    modes=('backward','backward-pockets','pocket-advection')
    runs=[oxygen.solve(target,mode,count,tile,reps,dt,731441,threads) for mode in modes]
    return summarize(grid,target,count,runs)


def summarize(grid,target,count,runs):
    modes=('backward','backward-pockets','pocket-advection')
    specs=[read_json(folder/'summary.json') for folder in runs]
    reference=specs[0]
    if [s['mode'] for s in specs]!=list(modes) or any(
            s[key]!=reference[key] for s in specs for key in ('grid','passages','tile','replicas','dt_us','seed','geometry_sha256')):
        raise ValueError('The pocket controls must pair the same sample locations, settings and geometry')
    if count!=reference['passages'] or target.name!=reference['grid']:
        raise ValueError('The selected pocket exposure differs from its recorded run')
    reps,tile=reference['replicas'],reference['tile']
    rates=[]
    for folder,r in zip(runs,specs,strict=True):
        raw=np.memmap(folder/'samples.bin','<f8',mode='r',shape=(reps,tile*tile*60,7))
        weight=raw[:,:,0]
        water=weight.sum(1)
        sat=(weight*(raw[:,:,4]>=0)).sum(1)/water
        eps=r['liquid_fraction'] if r['mode']=='backward' else water
        t=read_json(target/'series.json')['crossings_star']
        rates.append(-eps*np.log1p(-sat)/((t[count]-t[0])*transport.TIME_UNIT))
    result=dict(passages=count,grid=target.name,runs={key:r.name for key,r in zip(modes,runs,strict=True)},
        apparent_uptake_without_diffusion_s_inv=transport.estimate(rates[2]),
        connected_only_s_inv=transport.estimate(rates[0]),all_contours_s_inv=transport.estimate(rates[1]),
        difference_s_inv=transport.estimate(rates[1]-rates[0]))
    write_json(grid.parent/(grid.name+'-pocket-check.json'),result)
    print(result,flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('series',type=Path);p.add_argument('grid',type=Path)
    p.add_argument('--count',type=int,required=True);p.add_argument('--tile',type=int,default=20)
    p.add_argument('--replicas',type=int,default=12);p.add_argument('--dt-us',type=float,default=6.)
    p.add_argument('--threads',type=int,default=3)
    a=p.parse_args();compare(a.series,a.grid,a.count,a.tile,a.replicas,a.dt_us,a.threads)
