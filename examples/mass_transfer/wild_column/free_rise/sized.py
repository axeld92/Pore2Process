"""Build the identical uniform 3D carrier on non-power-of-two multigrids."""
import os
import subprocess
from . import run

def source():
    s=(run.HERE/'carrier.c').read_text()
    edits={'init_grid(1<<lvl);':'int base = lvl; while (!(base % 2)) base /= 2; dimensions(base,base,base); init_grid(lvl);',
           'int n=1<<lvl;float *out':'int n=lvl;float *out'}
    for before,after in edits.items():
        if s.count(before)!=1:raise ValueError('Carrier mesh hook changed')
        s=s.replace(before,after)
    return s

def build():
    src=run.BUILD/'basilisk/src'
    (run.BUILD/'carrier_sized.c').write_text(source())
    cc=os.environ.get('BASILISK_OPENMP_CC') or '/opt/homebrew/bin/gcc-15'
    env={**os.environ,'BASILISK':str(src),'PATH':str(src)+':'+os.environ['PATH'],'CC99':cc+' -std=gnu99 -D_DARWIN_C_SOURCE'}
    with (run.BUILD/'compile_sized.log').open('w') as log:
        subprocess.run([str(src/'qcc'),'-O3','-fopenmp','-disable-dimensions','-DCASE3D=1','-grid=multigrid3D',
                        'carrier_sized.c','-o','carrier_3d_sized','-lm'],cwd=run.BUILD,stdout=log,stderr=subprocess.STDOUT,env=env,check=True)
if __name__=='__main__':build()
