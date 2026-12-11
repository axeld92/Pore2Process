"""Add the Sato bubble-induced eddy viscosity to the external TRT application.

The stock cell-wise relaxation modifiers keep the carrier dynamics in OpenLB.
The measured column holdup does not enter this build. Concentrations and slip
in the eddy viscosity come from the particles actually present at each step.
"""
import shutil
from . import run
from pore2process_demo.runtime.openlb import build_case


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError('Column coupling interface changed: ' + old)
    return text.replace(old, new)


def sources():
    main = (run.HERE/'openlb/column.cpp').read_text()
    main = replace(main, 'using D=D3Q19<FORCE>;', 'using D=D3Q19<FORCE,TAU_EFF,collision::TRT::MAGIC>;')
    main = replace(main, 'collision::SmagorinskyEffectiveOmega<collision::TRT>,forcing',
        'collision::ParameterFromCell<collision::TRT::MAGIC, collision::OmegaFromCellTauEff<'
        'collision::SmagorinskyEffectiveOmega<collision::TRT>>>,forcing')
    main = replace(main, 'l.initialize();', '''AnalyticalConst3D<double,double> tau0(tau),magic0((tau-.5)*.5);
 l.defineField<TAU_EFF>(all,tau0);l.defineField<collision::TRT::MAGIC>(all,magic0);l.initialize();''')
    main = replace(main,'X.deposit(s,data[i].vol,f);', '''V v=b.template getField<MOBILITY,VELOCITY>();
   X.deposit(s,data[i].vol,f,data[i].d*norm(v-X.interp(s,&Bin::u)));''')
    main = replace(main, 'X.scatter(bl,p.coupled)', 'X.scatter(bl,p.coupled,p.nu)')
    header = (run.HERE/'openlb/exchange.h').read_text()
    for old,new in [
      ('vol=0.,gas=0.;','vol=0.,gas=0.,weightedSlip=0.;'),
      ('n.gas=0.;','n.gas=0.;n.weightedSlip=0.;'),
      ('double volume,V f){','double volume,V f,double diameterSlip){'),
      ('b.gas+=s.w[a]*volume;', 'b.gas+=s.w[a]*volume;b.weightedSlip+=s.w[a]*volume*diameterSlip;'),
      ('B& block,bool coupled){', 'B& block,bool coupled,double nu){'),
      ('if(n.vol>1e-18)n.force*=1/n.vol;', 'if(n.vol>1e-18){n.force*=1/n.vol;n.weightedSlip/=n.vol;}'),
      ('block.get(n.id).template setField<olb::descriptors::FORCE>', '''double nuS=0.;
   for(int t=0;t<8;t++)nuS+=n.s.w[t]*bins[n.s.idx[t]].weightedSlip;
   double tau=.5+3.*(nu+(coupled?.6*nuS:0.))*dt/(dx*dx);auto c=block.get(n.id);
   c.template setField<olb::descriptors::TAU_EFF>(tau);c.template setField<olb::collision::TRT::MAGIC>((tau-.5)*.5);
   c.template setField<olb::descriptors::FORCE>''')]:
        header = replace(header,old,new)
    return main,header


def build():
    src=run.BUILD.parent/'column_sato_source'
    src.mkdir(parents=True,exist_ok=True)
    for n in ('Makefile','config.mk'):
        shutil.copy2(run.HERE/'openlb'/n,src/n)
    main,header=sources()
    (src/'column.cpp').write_text(main)
    (src/'exchange.h').write_text(header)
    return build_case(src,run.BUILD.parent/'column_sato',run.OUT/'build_sato')


if __name__=='__main__':
    build()
