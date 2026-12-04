"""Run the oxygen comparisons at consecutive horizons of one native flow."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from pore2process_demo.io import read_json, write_json
from . import diagnostics, oxygen, series


def case(source, label, count):
    source=source.resolve()
    base=source.parent
    tag=f'{label}{count}'
    observed=base/('series-'+tag)
    if not observed.exists():
        series.catalogue(source,observed,count,wait=True)
    record=read_json(observed/'passage.json')
    if record['native_flow']!=source.name or record['passages']!=count:
        raise ValueError('Existing series differs from requested flow or horizon')
    if label=='original':
        return
    grid=base/('grid-'+tag)
    coarse=label=='coarse'
    m,nr=(22,32) if coarse else (28,36)
    if not grid.exists():
        with TemporaryDirectory(dir=base,prefix='fitting-'+tag+'-') as tmp:
            fitted=Path(tmp)/'grid'
            series.fitted.moving(observed,fitted,m,nr)
            fitted.rename(grid)
    output=base/('study-'+tag+'.json')
    summary=read_json(output) if output.exists() else dict(source=source.name,series=observed.name,grid=grid.name,runs={})
    if 'geometry' not in summary:
        summary['geometry']=diagnostics.geometry(observed)
        write_json(output,summary)
    modes=['forward']
    if count>=12:
        modes+=['backward']
    if count>=24:
        modes+=['nodiff']
    if label=='matched' and count==24:
        # The longer run supplies independent inventory and zero-diffusivity controls.
        modes=['forward']
    seed_base={'base':410000,'coarse':430000,'matched':460000}[label]+count
    for i,mode in enumerate(modes):
        if mode in summary['runs']:
            continue
        if mode=='forward':
            settings=(28,20,4.) if count>=12 else (24,14,5.)
        elif mode=='backward':
            settings=(24,16,5.)
        else:
            settings=(18,10,5.)
        run=oxygen.solve(grid,mode,count,*settings,seed_base+i*1019,4)
        summary['runs'][mode]=run.name
        write_json(output,summary)
    print(output,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('label',choices=['base','coarse','matched','original'])
    p.add_argument('counts',nargs='+',type=int)
    a=p.parse_args()
    for horizon in a.counts:
        case(a.source,a.label,horizon)
