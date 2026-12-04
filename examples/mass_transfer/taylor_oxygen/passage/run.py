"""Build the native OpenLB particle transport and integrate its three-dimensional oxygen field."""
import argparse
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..whole_bubble import carrier as observer
from ..run import analytical_fraction
from .carrier import HERE, OUT, H, U0


BUILD=observer.BUILD.parent/'passage'
PROGRAM=BUILD/'oxygen'
REGIONS=('wall_film','corner','front_cap','rear_cap')


def sources():
    return {name:sha(HERE/name) for name in ('oxygen.cpp','coordinates.h')}


def build():
    BUILD.mkdir(parents=True,exist_ok=True)
    stamp=observer.original.BUILD/'build.json'
    if not stamp.exists():
        observer.original.build()
    commands=read_json(stamp)['commands']
    compile_cmd,link=commands[-2:]
    directory=observer.original.BUILD
    obj=BUILD/'oxygen.o'
    compile_cmd=[str(HERE/'oxygen.cpp') if x==str(observer.original.NATIVE/'main.cpp') else
                 str(obj) if x==str(directory/'main.o') else x for x in compile_cmd]
    link=[str(obj) if x==str(directory/'main.o') else str(PROGRAM) if x==str(observer.original.BINARY) else x for x in link]
    with (BUILD/'build.log').open('w') as log:
        subprocess.run(compile_cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        subprocess.run(link,stdout=log,stderr=subprocess.STDOUT,check=True)
    write_json(BUILD/'build.json',dict(sources=sources(),binary=sha(PROGRAM),vendor=observer.original.verify_vendor()))


def verified():
    if not PROGRAM.exists() or read_json(BUILD/'build.json')['sources']!=sources() or read_json(BUILD/'build.json')['binary']!=sha(PROGRAM):
        raise ValueError('Build the native passage oxygen solver first')


def estimate(data):
    data=np.asarray(data)
    if len(data)<3:
        raise ValueError('Use at least three independent replicas')
    # Two-sided Student-t critical values, with an upper critical value between tabulated sizes.
    dof=len(data)-1
    critical=next(c for n,c in reversed([(2,4.303),(3,3.183),(4,2.777),(5,2.571),(7,2.365),
            (9,2.263),(11,2.202),(15,2.132),(19,2.094),(23,2.069),(31,2.040),(47,2.012),(63,1.999)]) if dof>=n)
    se=data.std(ddof=1)/np.sqrt(len(data))
    return dict(mean=float(data.mean()),se=float(se),mc95_halfwidth=float(critical*se))


def axial_volume(grid,meta,end):
    """Integrate liquid volume in fixed axial bins independently of particle positions."""
    from .grid import Box
    m=meta['m']; box=Box(m)
    grid_times=np.array(list(map(float,(grid/'grid.txt').read_text().splitlines()[2].split())))
    i=np.clip(np.searchsorted(grid_times,end)-1,0,len(grid_times)-2)
    f=(end-grid_times[i])/(grid_times[i+1]-grid_times[i])
    data=np.memmap(grid/'gas.bin','<f8',mode='r',shape=(len(grid_times),box.nc,4))
    v00,v10,v01,v11=((1-f)*data[i]+f*data[i+1]).T
    p=box.nodes[box.corners,0]; xbins=np.linspace(-2,2,25)
    vol=np.zeros(len(xbins)-1)
    gnodes,qw=np.polynomial.legendre.leggauss(6)
    for a,wa in zip(.5+.5*gnodes,.5*qw,strict=True):
        for b,wb in zip(.5+.5*gnodes,.5*qw,strict=True):
            ex=p[:,0]+a*(p[:,1]-p[:,0])+b*(p[:,2]-p[:,0])
            lam=np.cbrt((1-b)*((1-a)*v00+a*v10)+b*((1-a)*v01+a*v11))
            bounds=np.clip(xbins[None,:]/ex[:,None],lam[:,None],1.)
            vol+=wa*wb*((box.base/4)@abs(np.diff(bounds**3,axis=1)))
    return vol


def analyse(path,meta,mode,tile,reps,end,grid):
    raw=np.memmap(path,'<f8',mode='r',shape=(reps,tile*tile*60,7))
    weight,x,_,_,hit,source,slug=raw.transpose(2,0,1)
    start,eps=meta['start_star'],meta['liquid_fraction']
    elapsed=(end-start)*H/U0
    water=weight.sum(1)
    if np.max(abs(water-eps))>.015 or np.any(weight<0):
        raise ValueError('Sampling missed part of the liquid volume')
    record=dict(volume_quadrature=estimate(water),physical_liquid_fraction=eps,exposure_ms=elapsed*1000)
    mass=(weight*(hit>=0)).sum(1)
    def cdf(t):
        return (weight*((hit>=0)&(hit<=t+1e-11))).sum(1)
    def rate(initial,final,dt):
        return eps*np.log1p((final-initial)/(eps-final))/dt
    if np.any(mass>=eps):
        raise ValueError('Unphysical oxygen inventory')
    pockets=mode in ('backward-pockets','pocket-advection')
    if pockets:
        eps=water  # Volume excludes endpoints that are gas on a detached half-phase contour.
        record['all_contours_liquid_fraction']=estimate(water)
    record['liquid_saturation']=estimate(mass/eps)
    record['kLa_total_s_inv']=estimate(rate(0,mass,elapsed))
    record['kLa_liquid_s_inv']=estimate(rate(0,mass,elapsed)/eps)
    if mode=='nodiff':
        record['gas_hits']=int(np.sum(hit>=0))
        if record['gas_hits']!=0: raise ValueError('Advection leaked through the impermeable bubble')
        final=np.memmap(path.parent/'endpoints.bin','<f8',mode='r',shape=(reps,tile*tile*60,3))
        measured=np.array([np.histogram(r[:,0],bins=np.linspace(-2,2,25),weights=w)[0]
                           for r,w in zip(final,weight,strict=True)])
        expected=axial_volume(grid,meta,end)
        record['axial_uniform_tracer_total_variation']=float(abs(measured.mean(0)-expected).sum()/(2*eps))
        record['expected_axial_volumes']=expected.tolist()
        record['measured_axial_volumes']=measured.mean(0).tolist()
    if mode=='forward':
        if end>=start+.25-1e-10:
            a,b=cdf(start+.125),cdf(start+.25)
            record['early_kLa_total_s_inv']=estimate(rate(a,b,.1e-3))
            record['early_liquid_saturation']=[estimate(a/eps),estimate(b/eps)]
        record['uptake_history']=[]
        for fraction in np.arange(1,9)/8:
            t=start+fraction*(end-start)
            current=cdf(t); prev=cdf(t-(end-start)/8)
            record['uptake_history'].append(dict(time_ms=fraction*elapsed*1000,
                    bulk_saturation=estimate(current/eps),interval_kLa_total_s_inv=estimate(rate(prev,current,elapsed/8))))
        record['surface_shares']={name:estimate((weight*(source==i)).sum(1)/mass) for i,name in enumerate(REGIONS)}
    if mode=='backward' or pockets:
        w=weight*slug
        slug_mass=(w*(hit>=0)).sum(1)
        record['slug_liquid_saturation']=estimate(slug_mass/w.sum(1))
        record['slug_oxygen_fraction']=estimate(slug_mass/mass)
        record['slug_raw_hits']=int(((hit>=0)&(slug>0)).sum())
        if np.min(slug_mass)>0:
            sources=(*REGIONS,'detached_pocket') if pockets else REGIONS
            record['origins_of_slug_oxygen']={name:estimate((w*(source==i)).sum(1)/slug_mass) for i,name in enumerate(sources)}
        if pockets:
            record['detached_pocket_oxygen_fraction']=estimate((weight*(source==4)).sum(1)/mass)
        profile=[]
        for low,high in zip(np.linspace(-2,2,25)[:-1],np.linspace(-2,2,25)[1:],strict=True):
            w=weight*((x>=low)&(x<high)); vol=w.sum(1); oxy=(w*(hit>=0)).sum(1)
            profile.append(dict(x_H=(low+high)/2,saturation=estimate(oxy/vol),liquid_volume_fraction=vol.mean()))
        record['axial_profile']=profile
    return record


def launch(grid,mode,tile,reps,dt,seed,end,threads):
    verified()
    grid=grid.resolve()
    meta=read_json(grid/'geometry.json')
    for name,digest in meta.get('prepared_sha256',{}).items():
        if sha(grid/name)!=digest: raise ValueError('Prepared transport field differs from its recorded digest')
    end=end or meta['end_star']
    folder=Path(mkdtemp(prefix=f"{mode}{meta['n']}-",dir=OUT))
    print(folder,flush=True)
    data=folder/'samples.bin'
    with (folder/'native.log').open('w') as log:
        subprocess.run([str(PROGRAM),str(grid),mode,str(tile),str(reps),str(dt),str(seed),str(end),str(data)],
                       cwd=folder,env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC='FALSE'),
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    result=analyse(data,meta,mode,tile,reps,end,grid)
    rec=dict(mode=mode,tile=tile,reps=reps,paths=reps*tile*tile*60,dt_us=dt,seed=seed,
             end_star=end,geometry=meta,binary_sha256=sha(PROGRAM),native_sources=sources(),raw_sha256=sha(data),result=result)
    write_json(folder/'summary.json',rec)
    print(result['kLa_total_s_inv'],result.get('early_kLa_total_s_inv',''),flush=True)
    return folder


def controls(threads):
    verified(); rows=[]
    OUT.mkdir(parents=True,exist_ok=True)
    folder=Path(mkdtemp(prefix='controls-',dir=OUT))
    for dt in (2.,.5):
        text=subprocess.check_output([str(PROGRAM),'controls','400000',str(dt),'731597'],cwd=folder,
                 env=dict(os.environ,OMP_NUM_THREADS=str(threads)),text=True)
        line=next(line for line in text.splitlines() if line.startswith('CHECK')).split()
        obs=list(map(float,line[2:]))
        exact=[analytical_fraction(2e-9*t/1e-12) for t in (1e-4,2e-4)]
        exact.append(np.cos(np.pi*(.42-.27*.4)/2)*np.cos(np.pi*.2)*np.cos(2*np.pi*.12)*
                     np.exp(-.035*.4*((np.pi/2)**2+np.pi**2+(2*np.pi)**2)))
        se=[np.sqrt(p*(1-p)/400000) for p in exact[:2]]+[obs[3]]
        if np.max(abs((np.array(obs[:3])-exact)/se))>4:
            raise ValueError('Analytical oxygen benchmark differs by more than four sampling standard errors')
        rows.append(dict(dt_us=dt,samples=400000,measured=obs[:3],analytic=exact,standard_errors=se))
    write_json(folder/'controls.json',dict(controls=rows,binary_sha256=sha(PROGRAM)))
    print(folder,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('build','controls','forward','backward','nodiff','backward-pockets','pocket-advection'))
    p.add_argument('grid',nargs='?',type=Path)
    p.add_argument('--tile',type=int,default=16); p.add_argument('--replicas',type=int,default=12)
    p.add_argument('--dt-us',type=float,default=6.); p.add_argument('--seed',type=int,default=317493)
    p.add_argument('--end-star',type=float,default=0.); p.add_argument('--threads',type=int,default=6)
    a=p.parse_args()
    if a.action=='build': build()
    elif a.action=='controls': controls(a.threads)
    else: launch(a.grid,a.action,a.tile,a.replicas,a.dt_us,a.seed,a.end_star,a.threads)
