"""Audit archived Brownian samples, units and flow/oxygen controls."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from . import run,results

def audit(folder):
    s=json.loads((folder/'summary.json').read_text());blob=(folder/'counts.json.gz').read_bytes()
    if hashlib.sha256(blob).hexdigest()!=s['counts_sha256']:raise ValueError('Native particle counts checksum mismatch')
    book=json.loads(gzip.decompress(blob));maxz=0.
    for name,group in {**s['controls'],**s['oxygen']}.items():
        if name in s['controls']:
            volume=27-math.pi/6;items={k:group[k] for k in ('exact','zero_all','zero_inv')}
        else:
            c=run.case(name);volume=c['width']**3-sum(4*math.pi*z[3]**3/3 for z in c['centres'])
            items=group['samples']
        for key,v in items.items():
            raw=book[name+'/'+key];m=raw['inputs'];a=np.asarray(raw['rows'])
            if a.shape!=(m['reps'],8) or not np.array_equal(a[:,0],np.arange(m['reps'])) or np.any(a[:,1]+a[:,2]!=m['paths']) or np.any(a[:,3]>a[:,1]):
                raise ValueError('Broken native particle counts for '+name+'/'+key)
            f=(a[:,7]/(volume*results.TG)) if m['mode']==0 else a[:,3]/a[:,1]
            if not math.isclose(f.mean(),v['mean'],rel_tol=1e-10,abs_tol=1e-13) or abs(f.std(ddof=1)/math.sqrt(len(f))-v['se'])>1e-11:raise ValueError('Counts and rates differ')
            if int(a[:,4].sum())!=v['swept'] or int(a[:,3].sum())!=v['hits']:raise ValueError('Inconsistent gas-hit totals')
        if name in s['oxygen']:
            short=name=='v_mixshort_6';f=items['mix_flux' if short else 'matched_flux'];inv=items['mix_inventory' if short else 'matched_inventory']
            t=s['flow'][name]['end_s'];b=results.budget(f,inv,t)
            if max(abs(group['budget'][k]-v) for k,v in b.items())>1e-10:raise ValueError('Inconsistent oxygen inventory')
            for tag,fp,ip in [('higher_statistics_budget','precise_flux','precise_inventory'),('refined_oxygen_budget','matched_fineflux','matched_fineinventory'),
                              ('width16_budget','width16_flux','width16_inventory'),('width29_budget','width29_flux','width29_inventory'),
                              ('original_budget','all_flux','inventory')]:
                if tag in group:
                    ref=results.budget(items[fp],items[ip],t)
                    if tag!='original_budget':maxz=max(maxz,abs(ref['difference_standard_errors']))
                    if max(abs(ref[k]-group[tag][k]) for k in ref)>1e-10:raise ValueError('Broken independent budget '+name+'/'+tag)
            maxz=max(maxz,abs(b['difference_standard_errors']))
            if group['matching']['max_face_divergence']>1e-12 or group['matching']['max_overlap_fraction']>0:raise ValueError('Invalid flow reconstruction domain')
    exact=s['analytical']
    for n in s['controls']:
        vals=s['controls'][n]
        for k,e in [('exact','finite_gap_late_rate'),('zero_all','finite_gap_all_rate'),('zero_inv','true_inventory_end')]:
            if abs(vals[k]['mean']-exact[e])>4*vals[k]['se']:raise ValueError('Analytical oxygen control failed')
    return dict(number_of_particle_experiments=len(book),largest_budget_difference_in_sampling_se=maxz,
                largest_pair_gas_volume_drift=max(s['flow'][n]['max_relative_gas_volume_change'] for n in results.PAIRS),
                accepted_as_column_prediction=False)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',nargs='?',type=Path,default=run.HERE/'reference')
    print(json.dumps(audit(p.parse_args().folder),indent=2))
