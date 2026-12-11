"""Run air and water hydrodynamics. The retained holdup data are read only in report.py."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import os
import subprocess
import tomllib
from pore2process_demo.paths import ROOT
from pore2process_demo.runtime.openlb import build_case

HERE=Path(__file__).resolve().parent
OUT=ROOT/'results/mass_transfer/wild_column/circulation'
BUILD=ROOT/'.local/wild_column/circulation'
P=tomllib.loads((HERE/'protocol.toml').read_text())
E=ROOT/'literature/sources/wild2023/evidence.toml'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(exist_ok=True,parents=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')

def figures():
    article=tomllib.loads(E.read_text())
    return {key:article[key] for key in ("fig4","fig5_high")}
def d32(e):
    f=e['fig4'];y=f['centres'][-1][1];y0,y1=f['y_frame'];d0,d1=f['y_domain']
    return .001*(d0+(d1-d0)*(y-y0)/(y1-y0))
def isolated_speed():
    # Read the isolated physical case only. No swarm run at prescribed holdup is used.
    p=HERE.parent/'free_rise/reference/summary.json'
    return json.loads(p.read_text())['flow']['axi_wild_11']['late_relative_rise_m_s']
def tomiyama(d,v,branch):
    w=P['water'];re=max(1e-12,abs(v)*d/w['kinematic_viscosity'])
    eo=(w['density']-w['air_density'])*w['gravity']*d*d/w['surface_tension']
    if branch==1:a=min(16*(1+.15*re**.687),48)/re
    elif branch==2:a=min(24*(1+.15*re**.687),72)/re
    elif branch==3:a=24*(1+.15*re**.687)/re
    else:raise ValueError('Unknown drag branch')
    return max(a,8*eo/(3*(eo+4)))
def terminal(d,branch):
    if branch==0:return isolated_speed()
    w=P['water'];g=w['gravity']*(1-w['air_density']/w['density']);lo,hi=0.,2.
    for _ in range(70):
        v=(lo+hi)/2
        if .75*tomiyama(d,v,branch)*v*v/d>g:hi=v
        else:lo=v
    return .5*(lo+hi)

def inputs(name,e=None):
    e=figures() if e is None else e;a=P['apparatus'];w=P['water'];d=d32(e)
    q=dict(N=16,end=12.,discard=3.,seed=22461,drag=0,fluid=1,feed=a['superficial_gas_m_s'],single=0,mesh_height=0.,
           dt_dx=.70,exchange=.003,filter=.0032,sample_ahead=0.,lift=.288,wall=1.,cs=.14,emitter=1.,end_offset=0.,
           fixed_height=0,adapted=0,size='mono',gravity=w['gravity'],mu=w['kinematic_viscosity'],rho=w['density'],rg=w['air_density'],
           sigma=w['surface_tension'],column=a['inner_diameter_m'],liquid=a['liquid_volume_m3'])
    parts=name.split('_')
    for key in parts:
        if key=='primary':pass
        elif key.startswith('n') and key[1:].isdigit():q['N']=int(key[1:])
        elif key=='pilot':q.update(end=1.,discard=.2)
        elif key=='long':q.update(end=24.,discard=6.)
        elif key=='extended':q.update(end=48.,discard=12.)
        elif key=='seed2':q['seed']=33598
        elif key=='seed3':q['seed']=80023
        elif key in ('mrt','sato'):q['solver']=key
        elif key=='clean':q['drag']=1
        elif key=='slight':q['drag']=2
        elif key=='immobile':q['drag']=3
        elif key=='hist':q['size']='observed'
        elif key=='scaled':q['size']='scaled'
        elif key=='fluxweighted':q['size']='fluxweighted'
        elif key=='nocoupling':q['fluid']=0
        elif key=='zero':q.update(feed=0.,end=2.,discard=.5)
        elif key=='single':q.update(feed=0.,single=1,end=.8,discard=0.)
        elif key=='fixed':q['fixed_height']=1
        elif key=='adapted':q['adapted']=1
        elif key=='narrow':q['emitter']=.75
        elif key=='tophat':q['emitter']=.50
        elif key=='finefilter':q['filter']=.0023
        elif key=='broadfilter':q['filter']=.0045
        elif key=='ahead':q['sample_ahead']=1.
        elif key=='nolift':q['lift']=0.
        elif key=='nowall':q['wall']=0.
        elif key=='halfdt':q.update(dt_dx=.35,exchange=.0015)
        elif key=='nearends':q['end_offset']=.5
        elif key=='leslow':q['cs']=.075
        elif key=='reducedfeed':q['feed']*=.5
        else:raise ValueError('Unknown case '+key)
    if q['size']=='mono':bins=[[d,1.]]
    else:
        h=e['fig5_high'];bins=[[(h['diameter_start_mm']+i*h['bin_spacing_mm'])*.001,max(0,h['y_tick_pixels'][0]-y)] for i,y in enumerate(h['top_rows_px'])]
        if q['size']=='scaled':
            dm=sum(v*di**3 for di,v in bins)/sum(v*di**2 for di,v in bins)
            bins=[[di*d/dm,v] for di,v in bins]
        if q['size']=='fluxweighted':bins=[[di,v*terminal(di,q['drag'])] for di,v in bins]
        if q['drag']==0:raise ValueError('Size-specific DNS drag is not available')
    if q['adapted']:
        parent=name.replace('_adapted','');p=OUT/parent/'history.dat'
        if not p.is_file() or not(p.parent/'completed.json').is_file():raise ValueError('Run '+parent+' before adapting the grid height')
        import numpy as np
        z=np.genfromtxt(p,names=True);q['mesh_height']=float(z['height_m'][z['time_s']>=q['discard']].mean())
    q['bins']=bins;q['Uref']=isolated_speed() if q['drag']==0 else 0.
    return q

KEYS='N end discard seed drag fluid feed single mesh_height dt_dx exchange filter sample_ahead lift wall cs emitter end_offset fixed_height gravity mu rho rg sigma column liquid Uref'.split()
def execute(name):
    q=inputs(name);p=OUT/name;p.mkdir(exist_ok=True,parents=True)
    solver=q.get('solver');binary=((BUILD.parent/('column_'+solver)) if solver else BUILD)/'column';ident={'case':q,'binary':sha(binary),'source':sha(HERE/'openlb/column.cpp'),'coupling':sha(HERE/'openlb/exchange.h')}
    if solver:ident['collision_variant']=sha(HERE/(solver+'.py'))
    done=p/'completed.json'
    if done.is_file():
        if json.loads(done.read_text())==ident:return
        done.unlink()  # A different binary must earn a new completion record.
    (p/'case.in').write_text(' '.join(str(q[k]) for k in KEYS)+' '+str(len(q['bins']))+'\n'+''.join(f'{d:.16g} {n:.16g}\n' for d,n in q['bins']))
    with (p/'run.log').open('w') as log:
        code=subprocess.run([str(binary),'case.in'],cwd=p,env={**os.environ,'OMP_NUM_THREADS':'1'},stdout=log,stderr=subprocess.STDOUT).returncode
    if code:raise RuntimeError(f'{name} failed, '+(p/'run.log').read_text()[-750:])
    final=float((p/'history.dat').read_text().splitlines()[-1].split()[0])
    if abs(final-q['end'])>.0001:raise ValueError('Truncated '+name)
    write(done,ident);print(name,'complete',flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--build',action='store_true');a.add_argument('--workers',type=int,default=3);a.add_argument('names',nargs='*');s=a.parse_args()
    if s.build:build_case(HERE/'openlb',BUILD,OUT/'build')
    with ThreadPoolExecutor(s.workers) as ex:list(ex.map(execute,s.names))
