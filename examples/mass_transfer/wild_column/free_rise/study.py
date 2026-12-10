"""Reproduce matched oxygen samples and independent analytical controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from . import oxygen,matching,run

PAIR=('v_side_6','v_inline_6','v_stagger_6')
MAIN=[
 ('matched_flux',0,(0,4),3600,.014,.11,814040),
 ('matched_inventory',1,(4,4),12000,.014,.11,815052),
 ('matched_late',0,(3,4),3400,.014,.11,814040),
 ('matched_inventory3',1,(3,3),16000,.014,.11,815893),
 ('matched_advection',2,(4,4),1500,.014,.11,817022),
 ('matched_early',0,(2,3),2800,.014,.11,815620)]
SENS=[
 ('matched_halfdt',0,(3,4),5000,.007,.11,811107),
 ('matched_smallgap',0,(3,4),5000,.014,.075,811208),
 ('matched_half_both',0,(3,4),6000,.007,.075,811309),
 ('matched_fineflux',0,(0,4),6000,.007,.075,811413),
 ('matched_fineinventory',1,(4,4),14000,.007,.075,811517)]
PRECISION=[
 ('precise_flux',0,(0,4),11000,.014,.11,854009),
 ('precise_inventory',1,(4,4),50000,.014,.11,854183),
 ('precise_inventory3',1,(3,3),50000,.014,.11,854317)]
CONTROL=[
 ('exact',0,(3,4),8500,.025,.15,814162),
 ('zero_all',0,(0,4),6500,.016,.13,814039),
 ('zero_inv',1,(4,4),16000,.016,.13,814039)]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stage',choices=['main','sensitivity','short','precision','controls','maps'])
    p.add_argument('names',nargs='*');p.add_argument('--workers',type=int,default=2);p.add_argument('--threads',type=int,default=2)
    a=p.parse_args(); names=a.names or (['control_static','control_translation'] if a.stage=='controls' else PAIR)
    if a.stage=='maps':
        for c in names:print(matching.build(c),flush=True)
        return
    if a.stage!='controls':
        for c in names:matching.build(c)
    tasks={'main':MAIN,'sensitivity':SENS,'precision':PRECISION,'short':[MAIN[0],MAIN[1],MAIN[2]],'controls':CONTROL}[a.stage]
    def one(t):
        c,(k,m,w,n,dt,g,seed)=t
        return oxygen.sample(c,k,m,w,n,dt,g,.15,'matched' if a.stage!='controls' else 'main',a.threads,seed)
    with ThreadPoolExecutor(a.workers) as ex:list(ex.map(one,[(c,j) for c in names for j in tasks]))
if __name__=='__main__':main()
