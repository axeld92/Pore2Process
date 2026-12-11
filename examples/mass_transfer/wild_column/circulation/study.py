"""Rebuild the independent hydraulic checks and retain numerical failures explicitly."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tomllib

from . import check,flow_map,mrt,plot,report,run,sato


def block(names,workers,allow_stops=False):
    def go(name):
        try:
            run.execute(name)
        except RuntimeError:
            log=(run.OUT/name/'run.log').read_text()
            if not allow_stops or 'Unstable liquid at' not in log:
                raise
            print(name,log.strip().splitlines()[-1],flush=True)
    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(go,names))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite',choices=('main','full'),default='main')
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--dest',type=Path,default=run.OUT/'verified')
    opt=parser.parse_args();spec=tomllib.loads((run.HERE/'suite.toml').read_text())
    run.build_case(run.HERE/'openlb',run.BUILD,run.OUT/'build')
    sato.build()
    block(spec['main'],opt.workers)
    block(spec['dependent'],opt.workers)
    if opt.suite=='full':
        mrt.build()
        block(spec['extra'],opt.workers)
        block(spec['numerical_stops'],opt.workers,allow_stops=True)
    groups=('main','dependent','extra','numerical_stops') if opt.suite=='full' else ('main','dependent')
    report.analyze(run.OUT,opt.dest,{n for key in groups for n in spec[key]})
    print(check.audit(opt.dest));plot.draw(opt.dest);flow_map.draw(opt.dest)


if __name__=='__main__':
    main()
