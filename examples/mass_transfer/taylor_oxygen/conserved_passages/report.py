"""Collect the measured wall, flow, scalar and mixing results for this case."""
import argparse
from pathlib import Path
import tomllib

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..repeated_passages import publish as previous
from . import diagnostics, native


HERE,OUT=native.HERE,native.OUT
REFERENCE=HERE/'reference'


def wall_controls(protocol):
    result={}
    for n in (16,32):
        result[str(n)]={mode:diagnostics.budget(OUT/name) for mode,name in protocol[f'wall_controls_{n}'].items()}
    return result


def flow(series,geometry=None):
    r=read_json(series/'passage.json')
    command=r['flow']
    info={key:r[key] for key in ('n','native_flow','passages','crossings_star','mean_bubble_speed_m_s',
         'gas_volume_H3_at_crossings','gas_change_from_initial','max_relative_native_phase_volume_drift',
         'max_native_lattice_mach','phase_range','source_command_sha256')}
    info.update(series_sha256=sha(series/'passage.json'),time_step_scale=command['time_step_scale'],
         matched_forcing_response=command.get('matched_forcing_response',False),native=command['native'],
         snapshots=len(r['frames']),geometry=geometry)
    return info


def old_replay(protocol):
    old_dir=previous.OUT/read_json(previous.HERE/'reference/summary.json')['native_flows']['moving_32']['source_directory']
    previous_serie=read_json(old_dir/'passage.json')
    reproduced=read_json(OUT/'series-original10/passage.json')
    path=OUT/protocol['flows']['original']
    duration=np.array(reproduced['crossings_star'])[[0,-1]]
    interval=duration*reproduced['n']**2/.36
    budget=diagnostics.budget(path,*interval)
    prior={row['step']:row['sha256'] for row in previous_serie['frames']}
    shared=[r for r in reproduced['frames'] if r['step'] in prior]
    matched=sum(prior[r['step']]==r['native_sha256'] for r in shared)
    if not shared or matched!=len(shared):
        raise ValueError('Native replay differs from the archived fields')
    budget.update(shared_native_fields=len(shared),byte_identical=matched,
                  archived_history_sha256=sha(old_dir/'hydro.csv'))
    return budget


def observations(tag):
    study=read_json(OUT/f'study-{tag}.json')
    grid=OUT/study['grid']
    measured=read_json(grid/'geometry.json')
    geom=previous.measure_grid(grid,read_json(grid/'series.json'))
    donors=measured['liquid_donor_checks']
    geom['empty_stencil_fraction']=sum(x['extended'] for x in donors)/sum(x['samples'] for x in donors)
    geom['max_nearest_wet_donor_lattice_cells']=max(x['max_nearest_cells'] for x in donors)
    geom['max_fourth_wet_donor_lattice_cells']=max(x['max_fourth_cells'] for x in donors)
    runs={mode:read_json(OUT/name/'summary.json') for mode,name in study['runs'].items()}
    for k,d in runs.items():
        if d['grid']!=grid.name or d['geometry_sha256']!=geom['geometry_sha256']:
            raise ValueError('An oxygen result refers to another flow grid')
        d['run_directory']=study['runs'][k]
    result=dict(flow=flow(OUT/study['series'],study['geometry']),grid=geom,runs=runs)
    if 'backward' in runs:
        result['independent_inventory']=previous.compare_inventories(runs['forward'],runs['backward'])
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--controls',action='store_true')
    a=p.parse_args()
    protocol=tomllib.loads((HERE/'protocol.toml').read_text())
    REFERENCE.mkdir(exist_ok=True)
    if a.controls:
        write_json(REFERENCE/'wall_controls.json',wall_controls(protocol))
        return
    studies={tag:observations(tag) for tag in ('coarse3','base6','matched6','coarse12','base24','matched24','coarse96','matched96')}
    report=dict(studies=studies,original_flow=flow(OUT/'series-original10'),original_replay=old_replay(protocol),
        unmatched_step_trial=flow(OUT/'series-unmatched3'),source_sha256={p.name:sha(p) for p in HERE.iterdir()
        if p.suffix in ('.py','.h')},wall_controls_sha256=sha(REFERENCE/'wall_controls.json'),
        protocol_sha256=sha(HERE/'protocol.toml'))
    write_json(REFERENCE/'summary.json',report)


if __name__=='__main__':
    main()
