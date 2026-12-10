"""Use the first three gravity times of the mixed-size run before the VOF merger."""
import json
import os
import numpy as np
from . import run,charts,oxygen,matching
from .. import run as base

def components(f):
    cells=set(map(tuple,np.argwhere(f<.5)));n=f.shape[0];sizes=[]
    while cells:
        queue=[cells.pop()];count=0
        while queue:
            u=queue.pop();count+=1
            for d in range(3):
                for off in (-1,1):
                    z=list(u);z[d]=(z[d]+off)%n;v=tuple(z)
                    if v in cells:cells.remove(v);queue.append(v)
        sizes.append(count)
    return sorted(sizes,reverse=True)

def prepare():
    source=run.OUT/'v_mixed_6';name='v_mixshort_6';dest=run.OUT/name;c=run.case(name)
    if not(source/'completed.json').is_file():raise ValueError('Need the original mixed run')
    dest.mkdir(parents=True,exist_ok=True);run.write_config(c,dest/'case.in')
    hist=(source/'history.dat').read_text().splitlines()
    (dest/'history.dat').write_text('\n'.join([hist[0]]+[line for line in hist[1:] if float(line.split()[0])<=c['end']])+'\n')
    for i in range(round(c['end']/c['frame'])+1):
        frame=f'frame_{i:04d}.f32'
        if not(dest/frame).exists():os.link(source/frame,dest/frame)
    base.write(dest/'completed.json',dict(case=c,carrier_sha256=base.sha(run.HERE/'carrier.c'),basilisk_sha256=run.TARBALL_SHA,
                                         parent_run='v_mixed_6',parent_configuration=base.sha(source/'case.in')))
    after={}
    for i in (24,28,29,30,31,32):
        f=np.memmap(source/f'frame_{i:04d}.f32',mode='r',dtype='<f4',shape=(64,64,64,4))[...,0]
        after[str(i/8)]=dict(component_voxels=components(f),gas_fraction=float((1.-f).mean(dtype=np.float64)))
    base.write(source/'topology.json',after)
    folder=matching.build(name)
    q=json.loads((folder/'matching.json').read_text())
    if q['max_overlap_fraction']>0:raise ValueError('Mixed-size matching layers overlap')
    oxygen.sample(name,'mix_flux',0,(0,3),4500,.014,.11,.15,'matched',2,827003)
    oxygen.sample(name,'mix_inventory',1,(3,3),14000,.014,.11,.15,'matched',2,827004)
    oxygen.sample(name,'mix_early',0,(2,3),4000,.014,.11,.15,'matched',2,827005)
if __name__=='__main__':prepare()
