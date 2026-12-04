"""Solve without resets and measure oxygen uptake between successive centroid crossings."""
import argparse
from functools import lru_cache
import math
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..passage import run as native
from .carrier import OUT, first


TIME_UNIT=first.H/first.U0
TOLERANCE=.10


@lru_cache(maxsize=None)
def critical(df,coverage):
    """Integrate the t density using x=sqrt(df)*tan(theta) and the cosine-power recurrence."""
    if df<1 or int(df)!=df or not 0<coverage<1:
        raise ValueError('The t quantile needs positive integer degrees of freedom and coverage in (0,1)')
    power=df-1
    def integral(angle):
        sn,cs=math.sin(angle),math.cos(angle)
        val=sn if power%2 else angle
        for k in range(2+power%2,power+1,2):
            val=(sn*cs**(k-1)+(k-1)*val)/k
        return val
    low,high=0.,math.pi/2
    target=coverage*integral(high)
    for _ in range(54):
        mid=.5*(low+high)
        if integral(mid)<target: low=mid
        else: high=mid
    return math.sqrt(df)*math.tan(.5*(low+high))


def estimate(v,coverage=.95):
    x=np.asarray(v,dtype=float)
    if x.ndim!=1 or len(x)<3 or not np.isfinite(x).all():
        raise ValueError('A sampling interval requires at least three finite independent replicas')
    se=x.std(ddof=1)/math.sqrt(len(x))
    return dict(mean=float(x.mean()),se=float(se),halfwidth=float(critical(len(x)-1,coverage)*se))


def rate(survival,times,eps,i,j):
    return eps*np.log(survival[:,i]/survival[:,j])/((times[j]-times[i])*TIME_UNIT)


def late_blocks(survival,times,eps):
    """Test recent passage blocks using their within-trajectory covariance."""
    count = len(times) - 1
    if count < 6:
        return None
    width = max(2, count // 4)
    edges = np.arange(count - 3 * width, count + 1, width)
    bounds = list(zip(edges[:-1], edges[1:], strict=True))
    blocks = [rate(survival, times, eps, i, j) for i, j in bounds]
    comparisons = []
    for earlier in blocks[:-1]:
        reference = earlier.mean()
        if reference == 0:
            comparisons.append(dict(change=None, simultaneous_halfwidth=None))
            continue
        ratio = blocks[-1].mean() / reference
        paired = (blocks[-1] - ratio * earlier) / reference
        margin = estimate(paired, coverage=.975)['halfwidth']
        comparisons.append(dict(change=float(ratio - 1), simultaneous_halfwidth=margin))

    ranges = [(r['change'] - r['simultaneous_halfwidth'], r['change'] + r['simultaneous_halfwidth'])
              for r in comparisons if r['change'] is not None]
    decision = 'unresolved'
    if len(ranges) == 2 and all(-TOLERANCE <= low <= high <= TOLERANCE for low, high in ranges):
        decision = 'within tolerance'
    else:
        falling = any(high < -TOLERANCE for _, high in ranges)
        rising = any(low > TOLERANCE for low, _ in ranges)
        if falling and rising:
            decision = 'changes exceed tolerance'
        elif falling:
            decision = 'decline exceeds tolerance'
        elif rising:
            decision = 'increase exceeds tolerance'

    return dict(block_width=int(width), passage_ranges=[[int(i+1), int(j)] for i, j in bounds],
                block_kla=[estimate(v) for v in blocks], late_relative_to_first_and_middle=comparisons,
                tolerance=TOLERANCE, decision=decision)


def forward(raw,times,eps):
    w,hit=raw[:,:,0],raw[:,:,4]
    water=w.sum(1)
    if np.any(abs(water-eps)>.015): raise ValueError('Endpoint quadrature missed liquid')
    absorbed=[np.zeros(len(raw))]
    for end in times[1:]:
        absorbed.append((w*((hit>=0)&(hit<=end+1e-10))).sum(1)/water)
    saturation=np.stack(absorbed,axis=1)
    survival=1.-saturation
    if np.any(survival<=0.) or np.any(np.diff(saturation,axis=1)<-1e-14):
        raise ValueError('Oxygen inventory is outside the closed-cell budget')
    rows=[]
    for i in range(1,len(times)):
        k=rate(survival,times,eps,i-1,i)
        rows.append(dict(passage=i,time_ms=float((times[i]-times[0])*TIME_UNIT*1000),
                    duration_ms=float((times[i]-times[i-1])*TIME_UNIT*1000),
                    kLa_cell_s_inv=estimate(k),kLa_liquid_s_inv=estimate(k/eps),
                    bulk_saturation=estimate(saturation[:,i]),gain_in_saturation=estimate(saturation[:,i]-saturation[:,i-1])))
    duration=np.diff(times)*TIME_UNIT
    integral=sum(rate(survival,times,eps,i,i+1)*dt/eps for i,dt in enumerate(duration))
    n=len(times)-1
    block_width=max(1,n//12)
    grouped=[]
    for i in range(0,n,block_width):
        j=min(n,i+block_width)
        grouped.append(dict(first=i+1,last=j,kLa_cell_s_inv=estimate(rate(survival,times,eps,i,j))))
    return dict(passages=rows,grouped_history=grouped,late=late_blocks(survival,times,eps),
                whole_run_kLa_cell_s_inv=estimate(rate(survival,times,eps,0,len(times)-1)),
                maximum_log_budget_error=float(np.max(abs(integral+np.log(survival[:,-1])))),
                initial_liquid_volume_quadrature=estimate(water))


def backward(raw,times,eps):
    w=raw[:,:,0]
    reached=raw[:,:,4]>=0
    slug=raw[:,:,6]>0
    core=slug & (np.max(abs(raw[:,:,2:4]),axis=2)<.25)
    def concentration(mask):
        weight=w*mask
        return (weight*reached).sum(1)/weight.sum(1)
    c=concentration(True)
    slug_c,core_c,outer_c=[concentration(mask) for mask in (slug,core,slug & ~core)]
    return dict(passage=len(times)-1,time_ms=float((times[-1]-times[0])*TIME_UNIT*1000),
               bulk_saturation=estimate(c),slug_saturation=estimate(slug_c),core_saturation=estimate(core_c),
               outer_saturation=estimate(outer_c),outer_minus_core=estimate(outer_c-core_c),
               contrast_over_slug_deficit=estimate((outer_c-core_c)/(1.-slug_c)),
               fraction_of_oxygen_in_slug=estimate((w*slug*reached).sum(1)/(w*reached).sum(1)),
               whole_run_kLa_cell_s_inv=estimate(-eps*np.log1p(-c)/((times[-1]-times[0])*TIME_UNIT)))


def uniform_tracer(raw,positions,grid,meta,end):
    eps=meta['liquid_fraction']
    t=np.fromstring((grid/'grid.txt').read_text().splitlines()[2],sep=' ')
    limits=np.loadtxt(grid/'regions.txt')
    lo,hi=[np.interp(end,t,v) for v in limits[:,:2].T]
    slug=(positions[:,:,0]<lo)|(positions[:,:,0]>hi)
    core=slug & (np.max(abs(positions[:,:,1:]),axis=2)<.25)
    expected_slug=(4.-(hi-lo))/(4*eps)
    w=raw[:,:,0]
    w=w/w.sum(1)[:,None]
    expected_axial=native.axial_volume(grid,meta,end)/eps
    observed=np.array([np.histogram(p[:,0],np.linspace(-2,2,25),weights=a)[0]
                       for a,p in zip(w,positions,strict=True)])
    hits=int((raw[:,:,4]>=0).sum())
    if hits: raise ValueError('Advection crossed the material bubble')
    return dict(gas_hits=hits,expected_slug_fraction_of_liquid=float(expected_slug),
                slug_fraction_error=estimate((w*slug).sum(1)-expected_slug),
                core_fraction_error=estimate((w*core).sum(1)-expected_slug/4),
                axial_total_variation=float(.5*abs(observed.mean(0)-expected_axial).sum()))


def launch(grid,mode,passages,tile,reps,dt,seed,threads):
    if reps<3 or min(tile,dt,threads)<=0:
        raise ValueError('Positive sampling settings and at least three replicas are required')
    grid=grid.resolve()
    series=read_json(grid/'series.json')
    meta=read_json(grid/'geometry.json')
    times=np.asarray(series['crossings_star'])
    n=passages or len(times)-1
    if n<1 or n>=len(times) or np.any(np.diff(times)<=0):
        raise ValueError('Requested passages lie outside the flow history')
    times=times[:n+1]
    if abs(times[0]-meta['start_star'])>1e-9 or times[-1]>meta['end_star']+1e-9:
        raise ValueError('Prepared field does not cover these crossings')
    if not native.PROGRAM.exists(): native.build()
    native.verified()
    OUT.mkdir(exist_ok=True,parents=True)
    folder=Path(mkdtemp(prefix=f"{mode}{meta['n']}-p{n}-",dir=OUT))
    path=folder/'samples.bin'
    args=[str(native.PROGRAM),str(grid),mode,str(tile),str(reps),str(dt),str(seed),str(times[-1]),str(path)]
    spec=dict(grid=grid.name,n=meta['n'],m=meta['m'],nr=meta['nr'],passages=n,mode=mode,
              tile=tile,replicas=reps,paths=reps*tile**2*60,dt_us=dt,seed=seed,threads=threads,
              series=series,geometry_sha256=sha(grid/'geometry.json'),liquid_fraction=meta['liquid_fraction'],
              binary_sha256=sha(native.PROGRAM),native_sources=native.sources())
    write_json(folder/'command.json',spec)
    print(folder,flush=True)
    with (folder/'native.log').open('w') as log:
        subprocess.run(args,cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True,
                       env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC='FALSE'))
    if path.stat().st_size!=spec['paths']*7*8: raise ValueError('Incomplete tracer sample file')
    raw=np.memmap(path,'<f8',mode='r',shape=(reps,tile**2*60,7))
    eps=meta['liquid_fraction']
    if mode=='backward':
        result=backward(raw,times,eps)
    elif mode=='forward':
        result=forward(raw,times,eps)
    else:
        positions=np.memmap(folder/'endpoints.bin','<f8',mode='r',shape=(reps,tile**2*60,3))
        result=uniform_tracer(raw,positions,grid,meta,times[-1])
    write_json(folder/'summary.json',dict(**spec,result=result,raw_sha256=sha(path)))
    print(result.get('whole_run_kLa_cell_s_inv',result.get('gas_hits')),flush=True)
    return folder


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('grid',type=Path); p.add_argument('mode',choices=('forward','backward','nodiff'))
    p.add_argument('--passages',type=int,default=0); p.add_argument('--tile',type=int,default=24)
    p.add_argument('--replicas',type=int,default=16); p.add_argument('--dt-us',type=float,default=5.)
    p.add_argument('--seed',type=int,default=421037); p.add_argument('--threads',type=int,default=4)
    a=p.parse_args(); launch(a.grid,a.mode,a.passages,a.tile,a.replicas,a.dt_us,a.seed,a.threads)
