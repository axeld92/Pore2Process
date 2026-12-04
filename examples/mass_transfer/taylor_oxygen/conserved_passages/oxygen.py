"""Run the native full-volume oxygen solver from one initial condition."""
import argparse
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..repeated_passages import transport
from .native import OUT


def solve(grid, mode, count, tile, reps, dt, seed, threads):
    grid=grid.resolve()
    meta=read_json(grid/'geometry.json')
    series=read_json(grid/'series.json')
    times=np.asarray(series['crossings_star'][:count+1])
    if len(times)!=count+1 or count<1 or np.any(np.diff(times)<=0) or times[-1]>meta['end_star']+1e-9:
        raise ValueError('The native grid does not cover the exposure')
    if mode not in ('forward','backward','nodiff','backward-pockets','pocket-advection') or reps<3 or min(tile,dt,threads)<=0:
        raise ValueError('Invalid transport run settings')
    native=transport.native
    if not native.PROGRAM.exists():
        native.build()
    native.verified()
    folder=Path(mkdtemp(prefix=f'{mode}{meta["n"]}-p{count}-',dir=OUT))
    shape=(reps,tile*tile*60)
    spec=dict(grid=grid.name,n=meta['n'],m=meta['m'],nr=meta['nr'],passages=count,mode=mode,
              tile=tile,replicas=reps,dt_us=dt,seed=seed,threads=threads,paths=int(np.prod(shape)),
              geometry_sha256=sha(grid/'geometry.json'),series_sha256=sha(grid/'series.json'),
              binary_sha256=sha(native.PROGRAM),liquid_fraction=meta['liquid_fraction'])
    write_json(folder/'command.json',spec)
    print(folder,flush=True)
    path=folder/'samples.bin'
    with (folder/'native.log').open('w') as log:
        subprocess.run([str(native.PROGRAM),str(grid),mode,str(tile),str(reps),str(dt),str(seed),
                        str(times[-1]),str(path)],cwd=folder,stdout=log,stderr=subprocess.STDOUT,
                       env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC='FALSE'),check=True)
    return summarize(grid,folder)


def pocket_inventory(raw,elapsed):
    weights=raw[:,:,0]
    water=weights.sum(1)
    hit=raw[:,:,4]>=0.
    if not np.isfinite(water).all() or np.any(weights<0.) or np.any(water<=0.) or elapsed<=0.:
        raise ValueError('Invalid liquid quadrature or pocket exposure')
    saturation=(weights*hit).sum(1)/water
    if np.any(saturation>=1.):
        raise ValueError('No sampled oxygen deficit remains for a finite rate estimate')
    rate=-water*np.log1p(-saturation)/elapsed
    return dict(gas_hits=int(np.count_nonzero(hit)),liquid_saturation=transport.estimate(saturation),
                kLa_total_s_inv=transport.estimate(rate),all_contours_liquid_fraction=transport.estimate(water))


def summarize(grid,folder):
    spec=read_json(folder/'command.json')
    meta=read_json(grid/'geometry.json')
    if spec['geometry_sha256']!=sha(grid/'geometry.json') or spec['series_sha256']!=sha(grid/'series.json'):
        raise ValueError('The oxygen trajectories and geometry do not belong to the same calculation')
    times=np.asarray(read_json(grid/'series.json')['crossings_star'][:spec['passages']+1])
    shape=(spec['replicas'],60*spec['tile']**2)
    if len(times)!=spec['passages']+1 or int(np.prod(shape))!=spec['paths']:
        raise ValueError('The recorded oxygen sample has inconsistent dimensions')
    mode=spec['mode']
    path=folder/'samples.bin'
    if path.stat().st_size!=spec['paths']*7*8: raise ValueError('Incomplete oxygen trajectories')
    raw=np.memmap(path,'<f8',mode='r',shape=(*shape,7))
    if mode=='nodiff':
        endpoint=folder/'endpoints.bin'
        positions=np.memmap(endpoint,'<f8',mode='r',shape=(*shape,3))
        result=transport.uniform_tracer(raw,positions,grid,meta,times[-1])
        spec['endpoints_sha256']=sha(endpoint)
    elif mode in ('backward-pockets','pocket-advection'):
        result=pocket_inventory(raw,(times[-1]-times[0])*transport.TIME_UNIT)
    else:
        fn=transport.forward if mode=='forward' else transport.backward
        result=fn(raw,times,meta['liquid_fraction'])
    write_json(folder/'summary.json',dict(**spec,result=result,raw_sha256=sha(path)))
    print(result.get('whole_run_kLa_cell_s_inv',result.get('gas_hits')),flush=True)
    return folder


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('grid',type=Path)
    p.add_argument('mode',choices=['forward','backward','nodiff','backward-pockets','pocket-advection'])
    p.add_argument('--passages',type=int,required=True);p.add_argument('--tile',type=int,default=28)
    p.add_argument('--replicas',type=int,default=20);p.add_argument('--dt-us',type=float,default=4.)
    p.add_argument('--seed',type=int,default=821171);p.add_argument('--threads',type=int,default=4)
    a=p.parse_args();solve(a.grid,a.mode,a.passages,a.tile,a.replicas,a.dt_us,a.seed,a.threads)
