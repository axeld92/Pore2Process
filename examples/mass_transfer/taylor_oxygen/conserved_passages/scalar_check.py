"""Repeat the no-reset solution on a coarser oxygen grid and observation cadence."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from pore2process_demo.io import read_json,write_json
from . import fitted,oxygen


def run(series,count):
    record=read_json(series/'passage.json')
    if record['passages']!=count: raise ValueError('Select the complete native exposure for this control')
    name=series.name.removeprefix('series-')
    grid=series.parent/('grid-'+name+'-scalar-check')
    if grid.is_dir() and record['flow'].get('phase_setup')=='wet-gas' and not read_json(grid/'geometry.json').get('exterior_liquid_only'):
        grid=grid.with_name(grid.name+'-exterior')
    m=22 if record['n']==32 else 18
    if not grid.exists():
        with TemporaryDirectory(dir=series.parent,prefix='scalar-check-') as tmp:
            work=Path(tmp)/'grid'
            fitted.moving(series,work,m,28,stride=2)
            work.rename(grid)
    folder=oxygen.solve(grid,'forward',count,25,16,7.,891809,4)
    write_json(series.parent/(name+'-scalar-check.json'),dict(grid=grid.name,run=folder.name))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('series',type=Path);p.add_argument('--count',type=int,required=True)
    a=p.parse_args();run(a.series,a.count)
