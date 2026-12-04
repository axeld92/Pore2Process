"""Instrument the actual 3D wetting rule and allow a complementary gas phase indicator."""
import numpy as np
from pore2process_demo.io import read_json, sha
from . import native


def attach(header,main,directory,arguments):
    replace=native.replace_once
    header=replace(header,'  coupling.setParameter<LiangPostProcessor::RHOS>({cfg.gasDensity,1.});','''
  const double rhoAtZero=phase_marker::gas ? 1. : cfg.gasDensity;
  const double rhoAtOne=phase_marker::gas ? cfg.gasDensity : 1.;
  coupling.setParameter<LiangPostProcessor::RHOS>({rhoAtZero,rhoAtOne});''')
    header=replace(header,'return {.5*(1.+std::tanh(2.*distance/cfg.width))};',
                   'return {phase_marker::liquid(.5*(1.+std::tanh(2.*distance/cfg.width)))};')
    header=replace(header,'contactAngle(std::numbers::pi/3)','contactAngle(phase_marker::angle())')
    header=replace(header,'  AnalyticalIdentity3D<double,double> density(gas+(one-gas)*phi);','''
  AnalyticalConst3D<double,double> atZero(rhoAtZero),atOne(rhoAtOne);
  AnalyticalIdentity3D<double,double> density(atZero+(atOne-atZero)*phi);''')
    header=replace(header,'  phase.setParameter<INTERFACE_WIDTH>(cfg.width);','''
  phase.setParameter<INTERFACE_WIDTH>(cfg.width);
  if (phase_marker::stockAngle) phase.setParameter<THETA>(phase_marker::angle());''')
    header=replace(header,'    phase.executePostProcessors(stage::PreCoupling());','''    phase.executePostProcessors(stage::PreCoupling());
    phase_marker::setPlanarStatistics(phase.getBlock(0),n,cfg.width);''')
    header=replace(header,'const double value=cell.computeRho();','const double value=phase_marker::liquid(cell.computeRho());')
    header=replace(header,'    std::ofstream field;','''    if (step==0 || observe.wants(step)) phase_marker::wallProbe(pb,n,step,cfg.width);
    std::ofstream field;''')
    main=replace(main,'#include "moving_observer.h"','#include "phase_marker.h"\n#include "moving_observer.h"')
    main=replace(main,f'argc != {arguments}',f'argc != {arguments+1}')
    main=replace(main,'    carrier::run(grid);','''
    const std::string setup=argv[argc-1];
    phase_marker::explicitAngle=setup=="stock-angle" || setup=="liquid" || setup=="gas";
    phase_marker::stockAngle=setup=="stock-angle";
    phase_marker::fixedLiquid=setup=="wet-gas";
    phase_marker::gas=setup=="gas" || phase_marker::fixedLiquid;
    carrier::run(grid);''')
    ledger=(native.HERE/'phase_budget.h').read_text()
    ledger=replace(ledger,'sum += 1.-block.get(x,y,z).computeRho();',
                   'sum += phase_marker::gasFraction(block.get(x,y,z).computeRho());')
    ledger=replace(ledger,'const double mass=expected-received;',
                   'const double mass=phase_marker::gas ? received-expected : expected-received;')
    (directory/'phase_budget.h').write_text(ledger)
    observer=(native.observer.original.NATIVE/'moving_observer.h').read_text()
    observer=replace(observer,'row{cell.computeRho(),u[0]','row{phase_marker::liquid(cell.computeRho()),u[0]')
    (directory/'moving_observer.h').write_text(observer)
    return header,main


def wall_faces(phi):
    """Liquid fraction at the last native fluid cell on each of the four physical faces."""
    return np.stack([phi[:,0,:],phi[:,-1,:],phi[:,:,0],phi[:,:,-1]])


def prescribed_liquid_ghost(p, width=4.):
    ratio=np.exp(4*np.cos(np.pi/3)/width)
    return np.where(p<=.005,0.,np.where(p>=.995,1.,ratio*p/(1-p+ratio*p)))


def measurements(probes,contact_flows):
    controls={}
    for kind,run in probes.items():
        folder=native.OUT/run['folder']
        rows=np.genfromtxt(folder/'wetting.csv',names=True,delimiter=',',ndmin=1)
        row=rows[0]
        command=read_json(folder/'command.json')
        hydro=(folder/'hydro.csv').read_text().splitlines()
        reached_end=len(hydro)>1 and int(hydro[-1].split(',')[0])==command['steps']
        if reached_end!=run['completed']:
            raise ValueError(f'Unexpected completion state for the {kind} wall probe')
        if not reached_end and 'Nonfinite phase or momentum field' not in (folder/'native.log').read_text():
            raise ValueError('The stock-angle failure did not reproduce at the wall')
        controls[kind]=dict(**run,initial={k:float(row[k]) for k in rows.dtype.names},
                n=read_json(folder/'command.json')['n'],
                max_finite_angle_error_over_probe=float(rows['max_angle_error'].max()),
                wall_trace_sha256=sha(folder/'wetting.csv'),log_sha256=sha(folder/'native.log'))
    def initial(kind):
        return np.fromfile(native.OUT/probes[kind]['folder']/'volume_0.bin','<f8').reshape(-1,4)
    delta=np.max(abs(initial('liquid')-initial('gas')),axis=0)
    observations={}
    for tag,source in contact_flows.items():
        folder=native.OUT/source
        c=read_json(folder/'command.json');n=c['n'];scale=c['time_step_scale']
        start=1.875; tick=round(start*n*n/(.36*scale))
        path=folder/f'volume_{tick}.bin'
        field=np.memmap(path,'<f8','r',shape=(4*n,n,n,4))
        liquid=wall_faces(field[...,0])
        ghost=prescribed_liquid_ghost(liquid)
        both=(liquid<.5)&(ghost<.5)
        observations[tag]=dict(flow=source,n=n,phase_setup=c['phase_setup'],step=tick,
                exposure_start_star_actual=tick*.36*scale/n**2,native_field_sha256=sha(path),
                min_near_wall_liquid_fraction=float(liquid.min()),
                face_samples=int(liquid.size),both_adjacent_nodes_gas=int(both.sum()),
                fully_gas_face_area_fraction=float(both.mean()),
                interpolated_wall_gas_fraction=float(((liquid+ghost)<1.).mean()))
    return dict(probes=controls,initial_public_field_max_difference=delta.tolist(),
                wall_contact_at_oxygen_start=observations)
