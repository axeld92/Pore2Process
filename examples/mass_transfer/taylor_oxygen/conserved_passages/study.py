"""Run the oxygen comparisons at consecutive horizons of one native flow."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from tempfile import TemporaryDirectory

from pore2process_demo.io import read_json, write_json
from . import diagnostics, oxygen, series

SEEDS={'base':410000,'coarse':430000,'matched':460000,'long':490000,'wetgas':520000,'originalstep':550000,
       'wetgasfine':580000,'wetgaswidth':610000}

def case(source, label, count, only_modes=None):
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
    coarse=record['n']<32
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
    finer_width_check=label=='wetgaswidth' and count==6
    if count>=12 or finer_width_check:
        modes+=['backward']
    if count>=24 or finer_width_check:
        modes+=['nodiff']
    seed_base=SEEDS[label]+count
    if only_modes is not None and not set(only_modes)<=set(modes):
        raise ValueError('The requested diagnostic is not part of this passage horizon')
    pending=[(i,mode) for i,mode in enumerate(modes) if mode not in summary['runs']
             and (only_modes is None or mode in only_modes)]
    if pending:
        # Each native process reads the same immutable flow and writes its own trajectories.
        # Short horizons share the machine with the carrier. At the long endpoint the
        # independent inventory and zero-diffusivity calculations can run concurrently.
        workers=len(pending) if count>=96 else 1
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures={}
            for i,mode in pending:
                settings={'forward':(28,20,4.) if count>=12 else (24,14,5.),
                          'backward':(24,16,5.),'nodiff':(18,10,5.)}[mode]
                future=pool.submit(oxygen.solve,grid,mode,count,*settings,seed_base+i*1019,4)
                futures[future]=mode
            for future in as_completed(futures):
                summary['runs'][futures[future]]=future.result().name
                write_json(output,summary)
    print(output,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('label',choices=[*SEEDS,'original'])
    p.add_argument('counts',nargs='+',type=int)
    p.add_argument('--modes',nargs='+',choices=['forward','backward','nodiff'],
                   help='Calculate selected diagnostics at an interim horizon')
    a=p.parse_args()
    for horizon in a.counts:
        case(a.source,a.label,horizon,a.modes)
