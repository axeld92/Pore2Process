"""Observe the complete periodic OpenLB bubble at the times of the meridian study."""
import argparse
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from pore2process_demo.paths import ROOT
from ..moving_film import carrier as original


HERE = Path(__file__).resolve().parent
BUILD = ROOT/'.local/taylor_oxygen/whole_bubble'
RUNS = ROOT/'results/mass_transfer/taylor_oxygen/whole_bubble'
PROGRAM = BUILD/'volume_carrier'


def build():
    stamp_path = original.BUILD/'build.json'
    if not stamp_path.exists() or read_json(stamp_path)['sources'] != original.sources():
        original.build()
    stamp = read_json(stamp_path)
    original.verify_vendor()
    BUILD.mkdir(parents=True, exist_ok=True)
    header = original.observed_source()
    for old, new in (
        ('if (step==cfg.steps) field.open("hydro.bin",std::ios::binary);',
         'if (observe.wants(step)) field.open("volume_"+std::to_string(step)+".bin",std::ios::binary);'),
        ('if (step==cfg.steps) {', 'if (observe.wants(step)) {'),
    ):
        if header.count(old) != 1:
            raise ValueError('The original OpenLB observation loop changed')
        header = header.replace(old, new)
    (BUILD/'observed_carrier.h').write_text(header)
    (BUILD/'main.cpp').write_bytes((original.NATIVE/'main.cpp').read_bytes())
    compile_cmd, link = stamp['commands'][-2:]
    target = str(BUILD/'main.o')
    compile_cmd = [str(BUILD/'main.cpp') if arg == str(original.NATIVE/'main.cpp') else
                   target if arg == str(original.BUILD/'main.o') else arg for arg in compile_cmd]
    link = [target if arg == str(original.BUILD/'main.o') else
            str(PROGRAM) if arg == str(original.BINARY) else arg for arg in link]
    subprocess.run(compile_cmd, check=True)
    subprocess.run(link, check=True)
    write_json(BUILD/'build.json', dict(observed_header=sha(BUILD/'observed_carrier.h'), binary=sha(PROGRAM),
                                       carrier=sha(original.ORIGINAL), source=sha(Path(__file__)), vendor=original.verify_vendor()))


def run(n, threads):
    stamp = read_json(BUILD/'build.json')
    if stamp['source'] != sha(Path(__file__)) or stamp['binary'] != sha(PROGRAM) or stamp['carrier'] != sha(original.ORIGINAL):
        raise ValueError('Rebuild the full-volume observer')
    reference = read_json(original.NATIVE/f'reference/series_n{n}.json')
    RUNS.mkdir(parents=True, exist_ok=True)
    folder = Path(mkdtemp(prefix=f'n{n}-', dir=RUNS))
    steps = np.rint(original.AGES*n*n/.36).astype(int)
    (folder/'observe.txt').write_text(''.join(f'{s}\n' for s in steps))
    print(folder, flush=True)
    with (folder/'native.log').open('w') as log:
        subprocess.run([str(PROGRAM), str(n), str(steps[-1]), str(max(1, round(.025*n*n/.36)))],
                       cwd=folder, env=dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC='FALSE'),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    hist = np.genfromtxt(folder/'hydro.csv', delimiter=',', names=True)
    frames = []
    for step, saved in zip(steps, reference['frames'], strict=True):
        file = folder/f'volume_{step}.bin'
        slice_hash = sha(folder/f'slice_{step}.bin')
        if file.stat().st_size != 4*n**3*4*8 or slice_hash != saved['sha256']:
            raise ValueError('The full-volume replay differs from the archived central planes')
        field = np.memmap(file, dtype='<f8', mode='r', shape=(4*n, n, n, 4))
        slice_raw = np.fromfile(folder/f'slice_{step}.bin', dtype='<f8').reshape(4*n, n, 4, 4)
        if not np.array_equal(field[:, :, n//2-2:n//2+2], slice_raw):
            raise ValueError('Full field and independent meridian observer differ')
        row, = hist[hist['step'] == step]
        frames.append(dict(step=int(step), t_star=step*.36/n**2, centre_x_lu=float(row['centre_x']),
                           gas_cells=float(row['gas_volume']), file=file.name, sha256=sha(file), meridian_sha256=slice_hash))
    write_json(folder/'volumes.json', dict(n=n, carrier=stamp, frames=frames, threads=threads))
    print(f'Verified {len(frames)} whole-bubble fields at N={n}', flush=True)
    return folder


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('build', 'run'))
    parser.add_argument('--n', type=int, choices=(40, 64, 88), default=40)
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    build() if args.action == 'build' else run(args.n, args.threads)
