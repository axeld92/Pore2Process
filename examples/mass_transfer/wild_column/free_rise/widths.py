"""Vary the flow reconstruction radius with both oxygen estimators held fixed."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from . import matching,oxygen

def work(name,H,threads=2):
    tag=f'width{round(H*100):02d}';matching.build(name,H,tag)
    for key,m,t,n,seed in [('flux',0,(0,4),4000,835034),('inventory',1,(4,4),12000,835035),('late',0,(3,4),3800,835036)]:
        oxygen.sample(name,tag+'_'+key,m,t,n,.014,.11,.15,tag,threads,seed)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('names',nargs='+');a=p.parse_args()
    with ThreadPoolExecutor(2) as ex:list(ex.map(lambda item:work(*item),[(name,h) for name in a.names for h in (.16,.29)]))
