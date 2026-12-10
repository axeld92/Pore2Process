"""Plot independently counted oxygen and spatial refinement from the archived summary."""
import argparse
import json
from pathlib import Path
from . import run

def draw(data,target):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import numpy as np
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#c1c8ca','axes.labelcolor':'#28383c','xtick.color':'#37494d','ytick.color':'#37494d'})
    fig,(a,b)=plt.subplots(1,2,figsize=(10.6,4.7),gridspec_kw={'wspace':.39})
    fig.patch.set_facecolor('white');fig.subplots_adjust(top=.77,bottom=.29,left=.123,right=.97)
    fig.text(.067,.94,'Oxygen uptake in the high-aeration water case',fontsize=16.5,weight='bold',color='#162e33')
    fig.text(.067,.865,'Three initially different bubble pairs at the same gas holdup. The simulation follows the first 52 ms after release.',color='#485b5d',fontsize=9.4)
    kinds=['side','inline','stagger'];names=['Side by side','In line','Staggered'];colors=['#087d84','#b05b23','#695695']
    ref=data['held_out_high_kLa_per_s']
    a.axvline(ref,color='#37494d',lw=1,ls='--');b.axhline(ref,color='#37494d',lw=1,ls='--')
    a.set_title('Two counts over the full 52 ms',loc='left',weight='bold',pad=10);b.set_title('Uptake during the final 13 ms',loc='left',weight='bold',pad=10)
    # The archived standard error is estimated from 16 independent replicates.
    t15=2.13144954556
    for i,(k,label,col) in enumerate(zip(kinds,names,colors)):
        row=data['oxygen'][f'v_{k}_n80'];v=row['higher_statistics_budget'];y=2-i
        for dy,key,marker in [(.095,'surface','o'),(-.095,'inventory','D')]:
            a.errorbar(v[key+'_effective_kLa_per_s'],y+dy,xerr=t15*v[key+'_kLa_sampling_se'],fmt=marker,
                       color=col,mfc=col if key=='surface' else 'white',capsize=2.5,ms=5.6,lw=1.4)
        xx=[];yy=[]
        for g in ('5','6','n80'):
            n=f'v_{k}_{g}';s=data['oxygen'][n]['samples']['matched_late']
            xx.append(data['flow'][n]['cells_per_diameter']);yy.append(s['mean'])
        b.plot(xx,yy,marker=['o','s','^'][i],ms=5,lw=1.5,label=label,color=col)
    a.set_xlim(.055,.11);a.set_ylim(-.6,2.6);a.set_yticks([2,1,0],names)
    a.set_xlabel('Effective $k_La$ (s$^{-1}$)');a.grid(axis='x',color='#eceff0');a.set_axisbelow(True)
    a.legend(handles=[Line2D([],[],marker='o',linestyle='none',color='#384a50',label='Bubble surface'),
                      Line2D([],[],marker='D',linestyle='none',mfc='white',color='#384a50',label='Liquid inventory')],
             ncols=2,loc='lower center',bbox_to_anchor=(.49,-.44),frameon=False,fontsize=8)
    b.legend(loc='lower center',bbox_to_anchor=(.48,-.44),ncols=3,frameon=False,fontsize=8,handlelength=1.2,columnspacing=.85)
    b.set_xlabel('Flow cells per bubble diameter');b.set_ylabel('Surface uptake / initial driving force (s$^{-1}$)')
    b.set_ylim(.045,.11);b.grid(axis='y',color='#eceff0');b.set_axisbelow(True)
    for ax in (a,b):ax.tick_params(length=3)
    b.text(10,.1028,'Wild column measurement',fontsize=8,color='#37494d')
    fig.text(.067,.025,'Dashed line shows Wild et al.’s column measurement. Bars show approximate 95% sampling intervals from 16 independent replicates.',fontsize=8.1,color='#4c6061')
    fig.savefig(target,dpi=180,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',nargs='?',type=Path,default=run.HERE/'reference')
    a=p.parse_args();draw(json.loads((a.folder/'summary.json').read_text()),a.folder/'uptake.png')
