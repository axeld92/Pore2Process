"""Build the two external OpenLB apps and reproduce the free-surface pilot."""
import argparse
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pore2process_demo.runtime.openlb import build_case
from . import run
from .. import run as base

PILOTS = {
    'still': (12,32,900,0.,.045,2000,'smag'),
    'buoy': (12,32,900,9.795,.045,2000,'smag'),
    'physical': (12,32,900,9.795,.035,101325,'trt'),
    'soft': (12,32,900,9.795,.035,2000,'trt'),
    'still_fine': (16,43,1600,0.,.012,101325,'trt'),
    'buoy_fine': (16,43,1600,9.795,.012,101325,'trt'),
}
def build(solver):
    app,build_dir,out={'flow':('openlb','build','build'),'oxygen':('transport','oxygen','oxygen_build')}[solver]
    return build_case(run.HERE/app,run.BUILD/build_dir,run.OUT/out)

def pilot(name):
    n,N,steps,g,lam,pabs,method=PILOTS[name]
    folder=run.OUT/('pilot_'+name);folder.mkdir(parents=True,exist_ok=True)
    config=f'{n} {N} {N} {N} {steps} 15 300 2 .00166812 993.3 6.96e-7 .07005 {g} {lam} {pabs} .10 {method} 1\n.48 .51 .45 .5\n'
    (folder/'case.in').write_text(config)
    with (folder/'log').open('w') as log:
        r=subprocess.run([str(run.BUILD/'build/rise'),'case.in'],cwd=folder,env={**os.environ,'OMP_NUM_THREADS':'1'},stdout=log,stderr=subprocess.STDOUT)
    last=(folder/'log').read_text().splitlines()[-1]
    if r.returncode and 'outside the resolved range' not in last and 'Original gas pocket lost' not in last:
        raise RuntimeError('Unexpected OpenLB failure: '+last)
    base.write(folder/'exit.json',dict(code=r.returncode,diagnostic=last))
    print(name,r.returncode,last,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--build',choices=['flow','oxygen']);p.add_argument('pilots',nargs='*')
    a=p.parse_args()
    if a.build:build(a.build)
    with ThreadPoolExecutor(2) as ex:list(ex.map(pilot,a.pilots))
