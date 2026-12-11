"""Build the same external column application with the stock forced MRT collision operator."""
from pathlib import Path
import shutil
from . import run
from pore2process_demo.runtime.openlb import build_case

def source():
    s=(run.HERE/'openlb/column.cpp').read_text()
    edits=[('using D=D3Q19<FORCE>;','using D=ForcedMRTD3Q19Descriptor;'),
           ('using Liquid=dynamics::Tuple<double,D,momenta::BulkTuple,equilibria::SecondOrder,\n collision::SmagorinskyEffectiveOmega<collision::TRT>,forcing::Guo<momenta::ForcedWithStress>>;',
            'using Liquid=SmagorinskyForcedMRTdynamics<double,D>;'),
           ('l.setParameter<collision::TRT::MAGIC>((tau-.5)*.5);','')]
    for old,new in edits:
        if s.count(old)!=1:raise ValueError('Column collision interface changed')
        s=s.replace(old,new)
    return s
def build():
    src=run.BUILD.parent/'column_mrt_source';src.mkdir(parents=True,exist_ok=True)
    for n in ('Makefile','config.mk','exchange.h'):shutil.copy2(run.HERE/'openlb'/n,src/n)
    (src/'column.cpp').write_text(source())
    return build_case(src,run.BUILD.parent/'column_mrt',run.OUT/'build_mrt')
if __name__=='__main__':build()
