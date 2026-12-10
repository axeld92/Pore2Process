"""Compute surface and bulk oxygen independently using the native OpenLB trajectories."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
from threading import Lock
import subprocess
import numpy as np
from . import run,charts
from .. import run as base

_control_lock=Lock()

def control(name):
    with _control_lock:
        return _control(name)

def _control(name):
    folder=run.OUT/name;folder.mkdir(exist_ok=True);n=12;nt=26;np_=48;nf=33;dt=.125;L=3.
    d=run.D;D=run.TARGET['D_m2_s'];speed=1.5 if 'translation' in name else 0.
    done=folder/'fixture.json'
    spec=dict(format=1,speed=speed,matched=name.endswith('_matched'),n=n,nt=nt,nphi=np_,nf=nf,dt=dt,width=L,d=d,D=D)
    if done.is_file() and json.loads(done.read_text())==spec:return folder,L,math.pi/6,d
    center=np.array([[.6+speed*k*dt,1.2,1.4] for k in range(nf)],dtype='<f8')
    maps=np.zeros((nf,1,nt,np_,6),dtype='<f4');maps[:,:,:,:,0]=.5;maps[:,:,:,:,1]=1
    if 'rotation' in name:
        # A differential rotation confined to the shell is tangent to every
        # sphere, so the physical diffusion solution remains exactly radial.
        dirs=charts.angles(nt,np_)[0]
        rot=.5*4.*np.cross(np.array([1.,0.,0.]),dirs)
        maps[:,0,:,:,3:]=rot.reshape(nt,np_,3)
    with (folder/'charts.bin').open('wb') as f:
        np.array([nf,1,nt,np_,n],dtype='<i4').tofile(f);np.array([L,dt,d,D],dtype='<f8').tofile(f);center.tofile(f);maps.tofile(f)
    field=np.zeros((n,n,n,4),dtype='<f4');field[...,1]=speed
    for k in range(nf):field.tofile(folder/f'frame_{k:04d}.f32')
    if spec['matched']:
        with (folder/'shell.bin').open('wb') as f:
            np.array([.22],dtype='<f8').tofile(f);np.zeros((nf,nt,np_,10),dtype='<f4').tofile(f)
        face=np.zeros((n,n,n,3),dtype='<f4');face[...,0]=speed
        for k in range(nf):face.tofile(folder/f'face_{k:04d}.f32')
    base.write(done,spec)
    return folder,L,4*math.pi*.5**3/3,d

def series(a):
    return dict(mean=float(a.mean()),se=float(a.std(ddof=1)/math.sqrt(len(a))),replicas=a.tolist())

def sample(name,label,mode=0,window=(3.,4.),n=2400,step=.022,gap=.13,match=.15,variant='main',threads=3,seed=814039):
    if name.startswith('control_'):
        chart,L,vg,d=control(name);folder=chart
    else:
        c=run.case(name);folder=run.OUT/name;chart=folder/('chart_'+variant)
        L=c['width'];vg=sum(4*math.pi*q[3]**3/3 for q in c['centres']);d=c['props'][0]
    data=folder/(label+'.counts');stamp=folder/(label+'.inputs.json');reps=16
    exe=run.BUILD/'oxygen/oxygen'
    spec=dict(chart=base.sha(chart/'charts.bin'),source=base.sha(run.HERE/'transport/oxygen.cpp'),binary=base.sha(exe),
              mode=mode,window=list(window),paths=n,reps=reps,step=step,gap=gap,match=match,seed=seed)
    if (chart/'matching.json').exists():
        spec['matching']=base.sha(chart/'matching.json')
    if not(stamp.exists() and json.loads(stamp.read_text())==spec and data.exists()):
        with (folder/(label+'.log')).open('w') as log:
            subprocess.run(list(map(str,[exe,chart/'charts.bin',folder,reps,n,seed,mode,*window,step,gap,match,data])),
                           cwd=folder,check=True,env={**os.environ,'OMP_NUM_THREADS':str(threads)},stdout=log,stderr=log)
        base.write(stamp,spec)
    a=np.loadtxt(data,skiprows=1,ndmin=2)
    if len(a)!=reps or np.any(a[:,1]+a[:,2]!=n):raise ValueError("Incomplete Monte Carlo sample")
    tg=math.sqrt(d/9.80665); liquid=L**3-vg
    v=dict(inputs=spec,swept_hits=int(a[:,4].sum()),liquid_samples=int(a[:,1].sum()),gas_hits=int(a[:,3].sum()))
    if mode==0:
        # Flux per unit liquid volume and unit surface-to-initial concentration difference.
        v.update(rate_per_s=series(a[:,7]/(liquid*tg)),kL_m_s=series(a[:,7]*d/(a[:,6]*tg)),
                 area_m_inv=series(a[:,6]/(liquid*d)))
    else:v['saturation']=series(a[:,3]/a[:,1])
    base.write(folder/(label+'.json'),v)
    print(name,label,v.get('rate_per_s',v.get('saturation'))['mean'],v['swept_hits'],flush=True)
    return v

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('names',nargs='+');p.add_argument('--set',default='standard',choices=['standard','budget','refine','control','previous'])
    p.add_argument('--threads',type=int,default=3);p.add_argument('--workers',type=int,default=1);p.add_argument('--variant',default='main')
    ns=p.parse_args()
    jobs={'standard':[('late',0,(3.,4.),3600,.020,.13,.15),('early',0,(2.,3.),1800,.020,.13,.15)],
          'budget':[('all_flux',0,(0.,4.),3600,.025,.13,.15),('inventory',1,(4.,4.),12000,.025,.13,.15),
                    ('advection',2,(4.,4.),1000,.025,.13,.15)],
          'refine':[('half_dt',0,(3.,4.),2800,.010,.13,.15),('small_gap',0,(3.,4.),3000,.020,.085,.15),
                    ('short_match',0,(3.,4.),2600,.020,.13,.10)],
          'control':[('exact',0,(3.,4.),8500,.025,.15,.15)],'previous':[('late',0,(3.,4.),3600,.020,.13,.15)]}
    tasks=[(name,conf,123 if j==0 else 7907*j) for name in ns.names for j,conf in enumerate(jobs[ns.set])]
    def one(task):
        name,conf,shift=task;label,mode,w,n,dt,g,m=conf
        return sample(name,label if ns.variant=='main' else label+'_'+ns.variant,mode,w,n,dt,g,m,ns.variant,ns.threads,814039+shift)
    with ThreadPoolExecutor(ns.workers) as ex:list(ex.map(one,tasks))
if __name__=='__main__':main()
