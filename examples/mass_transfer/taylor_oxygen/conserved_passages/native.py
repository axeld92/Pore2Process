"""Build the isolated, instrumented OpenLB square-channel carrier."""
import argparse
import os
from pathlib import Path
from tempfile import mkdtemp
import subprocess

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from pore2process_demo.paths import ROOT
from ..whole_bubble import carrier as observer

HERE = Path(__file__).resolve().parent
BUILD = ROOT/'.local/taylor_oxygen/conserved_passages'
OUT = ROOT/'results/mass_transfer/taylor_oxygen/conserved_passages'
PROGRAM = BUILD/'conserved_carrier'


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f'The retained carrier changed at {old!r}')
    return source.replace(old, new)


def build(matched=False):
    directory = BUILD/'matched' if matched else BUILD
    previous = observer.BUILD/'build.json'
    if not previous.exists():
        observer.build()
    stamp = read_json(previous)
    source = observer.BUILD/'observed_carrier.h'
    if sha(source) != stamp['observed_header']:
        raise ValueError('The verified 3D carrier source changed')
    vendor = observer.original.verify_vendor()
    directory.mkdir(parents=True, exist_ok=True)
    header = source.read_text()
    header = replace_once(header,'static constexpr double nu=.045, reynolds=8.,',
                          'static inline double nu=.045;\n  static constexpr double reynolds=8.,')
    header = replace_once(header,'  setBouzidiBoundary(ns,geometry,2,duct);\n  setBouzidiPhaseField(phase,geometry,2,duct);','''
  phase_budget::StraightDuct exactDuct(n);
  const bool exactPhase=phase_budget::mode=="exact" || phase_budget::mode=="phase_only";
  const bool exactMomentum=phase_budget::mode=="exact" || phase_budget::mode=="momentum_only";
  setBouzidiBoundary(ns,geometry,2,exactMomentum ? exactDuct : duct);
  setBouzidiPhaseField(phase,geometry,2,exactPhase ? exactDuct : duct);''')
    header = replace_once(header, '  auto bulk=geometry.getMaterialIndicator(1);', '''
  phase_budget::wallLinks<Phase>(phase,n,"phase",exactPhase);
  phase_budget::wallLinks<Flow>(ns,n,"momentum",exactMomentum);
  auto bulk=geometry.getMaterialIndicator(1);''')
    header = replace_once(header,'phase.setParameter<OMEGA>(1./.8);',
                          'phase.setParameter<OMEGA>(1./(.5+.3*phase_budget::stepScale));')
    if matched:
        # Uniform forced liquid in this stock Liang/TRT combination receives
        # [1+(omega_odd-omega_even)/2] times the specified acceleration.
        header = replace_once(header,'(tau-.5)*(1.6-.5)',
                              '(tau-.5)*(1./(1./tau + 1./1.6 - 1./.635)-.5)')
    header = replace_once(header, '  for (int step=0;', '''
  phase_budget::Ledger<Phase,decltype(pb)> ledger(pb,n);
  phase_budget::PassageClock stop;
  for (int step=0;''')
    header = replace_once(header,'      throw std::runtime_error("Phase or lattice-speed limit exceeded");',
                          '''      throw std::runtime_error("Phase or lattice-speed limit exceeded");
    if (stop.complete(step,n,std::arg(moment)*nx/(2.*std::numbers::pi),observe.wants(step))) break;''')
    header = replace_once(header, '      phase.collideAndStream();\n      couple();', '''
      if (phase_budget::auditEvery && (step<=3 || step%phase_budget::auditEvery==0)) {
        ledger.advance(phase,couple,step);
      } else {
        phase.collideAndStream();
        couple();
      }''')
    (directory/'observed_carrier.h').write_text(header)
    main = (observer.BUILD/'main.cpp').read_text()
    main = replace_once(main, '#include "observed_carrier.h"', '#include "phase_budget.h"\n#include "observed_carrier.h"')
    main = replace_once(main, 'if (argc != 4)', 'if (argc != 8)')
    main = replace_once(main, '    carrier::run(grid);', '''
    phase_budget::mode=argv[4];
    phase_budget::auditEvery=std::stoi(argv[5]);
    phase_budget::stepScale=std::stoi(argv[6]);
    phase_budget::passages=std::stoi(argv[7]);
    carrier::Config::nu*=phase_budget::stepScale;
    carrier::run(grid);''')
    (directory/'main.cpp').write_text(main)
    commands = read_json(observer.original.BUILD/'build.json')['commands']
    compile_cmd, link = commands[-2:]
    obj = str(directory/'main.o')
    compile_cmd = [str(directory/'main.cpp') if s==str(observer.original.NATIVE/'main.cpp') else
                   obj if s==str(observer.original.BUILD/'main.o') else s for s in compile_cmd]
    compile_cmd[1:1] = ['-I'+str(HERE), '-I'+str(directory)]
    program=directory/PROGRAM.name
    link = [obj if s==str(observer.original.BUILD/'main.o') else
            str(program) if s==str(observer.original.BINARY) else s for s in link]
    subprocess.run(compile_cmd, check=True)
    subprocess.run(link, check=True)
    write_json(directory/'build.json', dict(binary=sha(program),original_header=sha(source),
               generated_header=sha(directory/'observed_carrier.h'),diagnostic=sha(HERE/'phase_budget.h'),
               builder=sha(Path(__file__)),vendor=vendor))


def launch(n,steps,every,mode,threads,audit,snapshots=(),scale=1,passages=0,matched=False):
    directory=BUILD/'matched' if matched else BUILD
    program=directory/PROGRAM.name
    stamp=read_json(directory/'build.json')
    if stamp['binary']!=sha(program) or stamp['diagnostic']!=sha(HERE/'phase_budget.h'):
        raise ValueError('Rebuild the instrumented carrier')
    OUT.mkdir(parents=True, exist_ok=True)
    if mode not in ('original','phase_only','momentum_only','exact') or not 1<=scale<=3:
        raise ValueError('Unknown wall condition or unsupported time step')
    folder=Path(mkdtemp(prefix=f'{mode}{n}x{scale}'+('-matched-' if matched else '-'),dir=OUT))
    snapshots=np.unique(np.asarray(snapshots,dtype=int))
    (folder/'observe.txt').write_text(''.join(f'{i}\n' for i in snapshots))
    args=[str(n),str(steps),str(every),mode,str(audit),str(scale),str(passages)]
    write_json(folder/'command.json',dict(n=n,mode=mode,steps=steps,threads=threads,audit_every=audit,
               time_step_scale=scale,requested_passages=passages,lattice_nu=.045*scale,
               lattice_reference_speed=.36*scale/n,phase_tau=.5+.3*scale,
               snapshots=snapshots.tolist(),arguments=args,native=stamp,matched_forcing_response=matched))
    print(folder,flush=True)
    with (folder/'native.log').open('w') as log:
        subprocess.run([str(program),*args],cwd=folder,env=dict(os.environ,OMP_NUM_THREADS=str(threads),
                       OMP_DYNAMIC='FALSE'),stdout=log,stderr=subprocess.STDOUT,check=True)
    return folder


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['build','audit','flow'])
    p.add_argument('--n',type=int,default=16)
    p.add_argument('--steps',type=int,default=160)
    p.add_argument('--threads',type=int,default=3)
    p.add_argument('--every',type=int,default=1)
    p.add_argument('--mode',choices=['original','phase_only','momentum_only','exact'],default='exact')
    p.add_argument('--scale',type=int,default=1)
    p.add_argument('--match-force',action='store_true',help='Retain the original stock TRT/Liang force response at a changed time step')
    p.add_argument('--passages',type=int,default=24)
    a=p.parse_args()
    if a.action=='build':
        build(a.match_force)
    elif a.action=='audit':
        launch(a.n,a.steps,a.every,a.mode,a.threads,a.every,scale=a.scale,matched=a.match_force)
    else:
        if a.passages<2: p.error('Use at least two passages')
        time_step=.36*a.scale/a.n**2
        # Resolve the startup as in the earlier case. Keep sampling the evolving field
        # throughout the run; the measured centroid controls the actual stopping time.
        end=1.875+9.5*a.passages+3
        times=np.unique(np.r_[observer.original.AGES,np.arange(2.25,9.376,.125),
                              np.arange(9.875,32.,.5),np.arange(32.375,end+1,1.)])
        ticks=np.rint(times/time_step).astype(int)
        launch(a.n,int(ticks[-1]),round(.05/time_step),a.mode,a.threads,round(1.0/time_step),
               ticks,scale=a.scale,passages=a.passages,matched=a.match_force)
