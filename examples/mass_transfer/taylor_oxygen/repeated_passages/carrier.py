"""Observe fresh OpenLB flow and identify successive crossings of one channel period."""
import argparse
from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..passage import carrier as first


HERE = Path(__file__).resolve().parent
OUT = first.OUT.parent/'repeated_passages'


def crossings(n, history, count):
    time = history['step']*.36/n**2
    center = np.unwrap(history['centre_x']*np.pi/(2*n))*2/np.pi
    valid = time >= first.START-.04
    if np.any(np.diff(time)<=0) or np.any(np.diff(center[valid])<=0):
        raise ValueError('The native gas centroid must advance continuously')
    x0 = np.interp(first.START,time,center)
    targets = x0+4*np.arange(count+1)
    if center[-1]<targets[-1]:
        raise ValueError('The native flow has not covered all requested passages')
    return np.interp(targets,center[valid],time[valid])


def catalogue(folder,n,count,target=None):
    target=folder if target is None else target
    history=(folder/'hydro.csv').read_bytes()
    history=history[:history.rfind(b'\n')+1]
    hist = np.genfromtxt(BytesIO(history),delimiter=',',names=True)
    ends = crossings(n,hist,count)
    if abs(ends[0]-first.START)>1e-10:
        raise ValueError('The oxygen start does not lie in the recorded history')
    steps = np.loadtxt(folder/'observe.txt',dtype=int,ndmin=1)
    times = steps*.36/n**2
    # Retain two observations beyond the last crossing for interpolation and its time derivative.
    last = int(np.searchsorted(times,ends[-1]))+1
    if last>=len(steps):
        raise ValueError('Two terminal flow observations are required')
    frames = []
    for step,time in zip(steps[:last+1],times[:last+1],strict=True):
        path = folder/f'volume_{step}.bin'
        native = np.memmap(path,'<f8',mode='r',shape=(4*n,n,n,4))
        meridian = np.fromfile(folder/f'slice_{step}.bin','<f8').reshape(4*n,n,4,4)
        if not np.array_equal(native[:,:,n//2-2:n//2+2],meridian):
            raise ValueError('The full native field differs from its independent central planes')
        row, = hist[hist['step']==step]
        frames.append(dict(step=int(step),t_star=float(time),centre_x_lu=float(row['centre_x']),
                           gas_cells=float(row['gas_volume']),file=os.path.relpath(path,target),sha256=sha(path)))
    record=dict(n=n,frames=frames,start_star=float(ends[0]),end_star=float(ends[-1]),
                crossings_star=ends.tolist(),passages=count,history_sha256=sha256(history).hexdigest(),
                flow=read_json(folder/'command.json'))
    if target!=folder:
        target.mkdir(parents=True,exist_ok=False)
        (target/'hydro.csv').write_bytes(history)
    write_json(target/'passage.json',record)
    print(f'Observed {count} complete passages at N={n}',flush=True)
    return record


def launch(n,count,threads):
    if n<12 or n>160 or n%2 or count<2 or threads<1:
        raise ValueError('Use an even native width in [12,160], at least two passages and a positive thread count')
    observer=first.observer
    stamp_path=observer.BUILD/'build.json'
    if not stamp_path.exists() or not observer.PROGRAM.exists() or sha(observer.PROGRAM)!=read_json(stamp_path)['binary']:
        observer.build()
    stamp=read_json(stamp_path)
    if stamp['source']!=sha(Path(observer.__file__)) or stamp['carrier']!=sha(observer.original.ORIGINAL):
        raise ValueError('Rebuild the native OpenLB full-volume observer')
    OUT.mkdir(parents=True,exist_ok=True)
    folder=Path(mkdtemp(prefix=f'flow{n}-',dir=OUT))
    times=np.unique(np.r_[observer.original.AGES,np.arange(2.25,9.376,.125),
                          np.arange(9.875,first.START+7.5*count+1.01,.5)])
    steps=np.rint(times*n**2/.36).astype(int)
    (folder/'observe.txt').write_text(''.join(f'{s}\n' for s in steps))
    args=[str(observer.PROGRAM),str(n),str(steps[-1]),str(round(.05*n*n/.36))]
    write_json(folder/'command.json',dict(n=n,requested_passages=count,threads=threads,arguments=args[1:],
               native_binary_sha256=stamp['binary'],original_carrier_sha256=stamp['carrier'],
               observed_header_sha256=stamp['observed_header']))
    print(folder,flush=True)
    with (folder/'native.log').open('w') as log:
        subprocess.run(args,cwd=folder,env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC='FALSE'),
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    catalogue(folder,n,count)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--n',type=int,required=True)
    p.add_argument('--passages',type=int,required=True)
    p.add_argument('--threads',type=int,default=6)
    p.add_argument('--existing-flow',type=Path,help='Catalogue a completed portion of a native run')
    p.add_argument('--output',type=Path,help='New directory for a partial flow record')
    a=p.parse_args()
    if a.existing_flow:
        if a.output is None: p.error('--output is required with --existing-flow')
        catalogue(a.existing_flow,a.n,a.passages,a.output)
    else:
        launch(a.n,a.passages,a.threads)
