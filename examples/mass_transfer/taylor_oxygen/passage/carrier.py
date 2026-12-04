"""Follow the OpenLB gas centroid for one channel period after oxygen exposure starts."""
import argparse
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..whole_bubble import carrier as observer
from ..moving_film.oxygen_study import H, U0
from ..moving_film.kinematics import WINDOW


HERE = Path(__file__).resolve().parent
OUT = observer.RUNS.parent/'passage'
START = WINDOW[0]


def launch(n, threads, end_star=10.875):
    build = observer.BUILD/'build.json'
    if not build.is_file() or read_json(build)['binary'] != sha(observer.PROGRAM):
        observer.build()
    stamp = read_json(build)
    if stamp['source'] != sha(Path(observer.__file__)) or stamp['carrier'] != sha(observer.original.ORIGINAL):
        raise ValueError('Rebuild the OpenLB full-volume observer')
    OUT.mkdir(parents=True, exist_ok=True)
    folder = Path(mkdtemp(prefix=f'flow{n}-', dir=OUT))
    times = np.unique(np.r_[observer.original.AGES, np.arange(START+.375, end_star+.001, .125)])
    steps = np.rint(times*n*n/.36).astype(int)
    (folder/'observe.txt').write_text(''.join(f'{step}\n' for step in steps))
    print(folder, flush=True)
    with (folder/'native.log').open('w') as log:
        subprocess.run([str(observer.PROGRAM), str(n), str(steps[-1]), str(round(.025*n*n/.36))],
                       cwd=folder, env=dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC='FALSE'),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    finish(folder, n, stamp)


def finish(folder, n, stamp):
    steps = np.loadtxt(folder/'observe.txt', dtype=int)
    hist = np.genfromtxt(folder/'hydro.csv', delimiter=',', names=True)
    hist_t = hist['step']*.36/n**2
    centres = np.unwrap(hist['centre_x']*np.pi/(2*n))*2*n/np.pi
    if np.any(np.diff(centres[hist_t>=START-.04]) <= 0):
        raise ValueError('Gas centroid is not advancing through the channel period')
    x0 = np.interp(START, hist_t, centres)
    if centres[-1] <= x0+4*n:
        raise ValueError('The carrier history does not span one bubble passage')
    active=hist_t>=START-.04
    end = float(np.interp(x0+4*n, centres[active], hist_t[active]))
    rows = []
    original = observer.original.NATIVE/f'reference/series_n{n}.json'
    known = {r['step']:r['sha256'] for r in read_json(original)['frames']} if original.exists() else {}
    for step in steps:
        path = folder/f'volume_{step}.bin'
        raw = np.memmap(path, mode='r', dtype='<f8', shape=(4*n,n,n,4))
        plane = folder/f'slice_{step}.bin'
        native = np.fromfile(plane, dtype='<f8').reshape(4*n,n,4,4)
        if not np.array_equal(raw[:,:,n//2-2:n//2+2], native) or (step in known and sha(plane) != known[step]):
            raise ValueError('OpenLB volume and archived central planes disagree')
        i = int(np.searchsorted(hist['step'],step))
        rows.append(dict(step=int(step), t_star=float(hist_t[i]), centre_x_lu=float(centres[i]),
                         gas_cells=float(hist['gas_volume'][i]), file=path.name, sha256=sha(path)))
        if len(rows)>2 and rows[-2]['t_star']>end+.125:
            break
    write_json(folder/'passage.json', dict(n=n, frames=rows, start_star=START, end_star=end,
        passage_s=(end-START)*H/U0, travelled_widths=4., start_x_lu=x0, history_sha256=sha(folder/'hydro.csv'),
        original_carrier_sha256=stamp['carrier'], observer_sha256=stamp['observed_header']))
    print(f"Completed N={n} passage at {(end-START)*H/U0*1e3:.5f} ms", flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, required=True)
    parser.add_argument('--threads', type=int, default=6)
    args = parser.parse_args()
    launch(args.n, args.threads)
