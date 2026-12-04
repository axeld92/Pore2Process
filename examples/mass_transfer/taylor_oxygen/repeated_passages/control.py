"""Check consecutive uptake intervals against diffusion outside a rotating sphere."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, write_json, sha
from ..passage.benchmark import sphere
from .carrier import first
from .transport import TIME_UNIT


def prepare(folder,intervals=8):
    sphere(folder,m=28,levels=36)
    t=np.arange(intervals+1)*.25
    lines=(folder/'grid.txt').read_text().splitlines()
    (folder/'grid.txt').write_text(f'28 36 2 0 {t[-1]}\n{lines[1]}\n0 {t[-1]}\n')
    meta=read_json(folder/'geometry.json')
    eps=meta['liquid_fraction']; radius=.30*first.H
    dt=2.e-9*t*TIME_UNIT
    inventory=4*np.pi*radius**2*(2*np.sqrt(dt/np.pi)+dt/radius)/(4*first.H**3)
    s=1.-inventory/eps
    k=eps*np.log(s[:-1]/s[1:])/(np.diff(t)*TIME_UNIT)
    meta.update(end_star=t[-1],passage_s=t[-1]*TIME_UNIT)
    meta['prepared_sha256']['grid.txt']=sha(folder/'grid.txt')
    write_json(folder/'geometry.json',meta)
    write_json(folder/'series.json',dict(flow_model='manufactured rotating sphere',crossings_star=t.tolist(),
               analytic_interval_kLa=k.tolist(),analytic_bulk_saturation=(1-s[1:]).tolist()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('grid',type=Path)
    a=p.parse_args(); prepare(a.grid)
