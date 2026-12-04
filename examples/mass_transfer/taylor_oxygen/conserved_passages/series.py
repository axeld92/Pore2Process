"""Retain measured crossings and velocity snapshots for the corrected flow."""
import argparse
from io import BytesIO
import os
from pathlib import Path
import tempfile
from time import sleep

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..repeated_passages import carrier as crossings
from . import fitted, native


def ready_history(folder, n, scale, count):
    """A live history is ready after two complete observations beyond the crossing."""
    path=folder/'hydro.csv'
    if not path.exists(): return None
    content = path.read_bytes()
    if content.count(b'\n')<2: return None
    history = np.genfromtxt(BytesIO(content[:content.rfind(b'\n')+1]), delimiter=',', names=True, ndmin=1)
    if len(history)<2 or history['step'][-1]*.36*scale/n**2<=crossings.first.START:
        return None
    reference_clock = history.copy()
    reference_clock['step'] *= scale
    try:
        ends = crossings.crossings(n, reference_clock, count)
    except ValueError as exc:
        if 'has not covered' in str(exc):
            return None
        raise
    steps = np.loadtxt(folder/'observe.txt', dtype=int, ndmin=1)
    times = steps*(.36*scale/n**2)
    last = np.searchsorted(times, ends[-1]) + 1
    if last>=len(steps) or history['step'][-1]<steps[last]:
        return None
    for name,size in [('volume',4*n**3*4*8),('slice',4*n*n*4*4*8)]:
        path=folder/f'{name}_{steps[last]}.bin'
        if not path.exists() or path.stat().st_size!=size:
            return None
    return history,reference_clock,ends,steps[:last+1],times[:last+1]


def catalogue(folder, output, count, wait=False):
    """Make a snapshot of this continuous run, including two observations beyond the requested crossing."""
    folder, output = folder.resolve(), output.resolve()
    command = read_json(folder/'command.json')
    n, scale = command['n'], command['time_step_scale']
    while (ready:=ready_history(folder,n,scale,count)) is None:
        if not wait or (folder/'termination.json').exists():
            raise ValueError('The native crossing and its two terminal observations are not complete')
        sleep(25)
    history,reference_clock,ends,steps,times=ready
    output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix='catalog-', dir=output.parent) as temporary:
        stage = Path(temporary)/'series'
        stage.mkdir()
        frames = []
        for step, t in zip(steps, times, strict=True):
            source = folder/f'volume_{step}.bin'
            slab = folder/f'slice_{step}.bin'
            raw = np.memmap(source, '<f8', mode='r', shape=(4*n,n,n,4))
            independent = np.fromfile(slab, '<f8').reshape(4*n,n,4,4)
            if not np.array_equal(raw[:,:,n//2-2:n//2+2], independent):
                raise ValueError('Native 3D field and independent central planes differ')
            row, = history[history['step']==step]
            gas = (1.-raw[...,0]).sum()
            if not np.isclose(gas,row['gas_volume'],rtol=2e-11,atol=1e-8):
                raise ValueError('The direct native gas inventory differs from the history')
            digest = sha(source)
            file = os.path.relpath(source, output)
            used_digest = digest
            if scale != 1:
                # The established transport reader expects lattice velocity relative
                # to the original dt. Preserve all four native components in the source.
                field = np.array(raw)
                field[...,1:] /= scale
                file = f'velocity_{step}.bin'
                field.tofile(stage/file)
                used_digest = sha(stage/file)
            frames.append(dict(step=int(step), t_star=float(t), centre_x_lu=float(row['centre_x']),
                               gas_cells=float(gas), file=file, sha256=used_digest,
                               native_sha256=digest, meridian_sha256=sha(slab)))
        time = reference_clock['step']*.36/n**2
        window = (time>=ends[0]) & (time<=ends[-1])
        volume_at_start = np.interp(ends[0], time, history['gas_volume'])
        ratios = np.r_[history['gas_volume'][window], np.interp(ends,time,history['gas_volume'])]/volume_at_start
        record = dict(n=n, frames=frames, start_star=float(ends[0]), end_star=float(ends[-1]),
                      crossings_star=ends.tolist(), passages=count, native_flow=folder.name,
                      source_command_sha256=sha(folder/'command.json'), flow=command,
                      gas_volume_H3_at_crossings=(np.interp(ends,time,history['gas_volume'])/n**3).tolist(),
                      max_relative_native_phase_volume_drift=float(np.max(np.abs(ratios-1))),
                      gas_change_from_initial=float(np.interp(ends[-1],time,history['gas_volume'])/
                                                    history['gas_volume'][0]-1),
                      mean_bubble_speed_m_s=(4*crossings.first.U0/np.diff(ends)).tolist(),
                      max_native_lattice_mach=float(np.sqrt(3)*np.max(history['max_speed'][window])),
                      phase_range=[float(history['min_phi'][window].min()),float(history['max_phi'][window].max())])
        write_json(stage/'passage.json', record)
        stage.rename(output)
    print(output, flush=True)
    return record


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['catalogue','grid'])
    p.add_argument('source',type=Path); p.add_argument('output',type=Path)
    p.add_argument('--passages',type=int,default=96); p.add_argument('--m',type=int,default=24)
    p.add_argument('--radial',type=int,default=32); p.add_argument('--stride',type=int,default=1)
    p.add_argument('--wait',action='store_true',help='Wait for complete observations from a running carrier')
    a=p.parse_args()
    if a.action=='catalogue':
        catalogue(a.source,a.output,a.passages,a.wait)
    else:
        fitted.moving(a.source,a.output,a.m,a.radial,a.stride)
