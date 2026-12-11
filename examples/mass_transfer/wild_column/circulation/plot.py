"""Plot the published high-rate point and the archived native flow results."""
import argparse
import gzip
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from . import report


def draw(folder=report.REF, output=None):
    folder=Path(folder);s=json.loads((folder/'summary.json').read_text())
    records=json.loads(gzip.decompress((folder/'records.json.gz').read_bytes()))
    m=s['cases']; obs=100*s['observation']['gas_fraction']
    blue='#126583'; teal='#147c69'; rust='#ad4627'; ink='#182f38'; gray='#4c626b'
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,'text.color':ink}):
        fig,ax=plt.subplots(1,3,figsize=(12.5,4.1),width_ratios=[1.2,1.03,1.08])
        fig.subplots_adjust(left=.057,right=.983,bottom=.23,top=.73,wspace=.37)
        fig.text(.057,.938,'How much air stays in the water?',weight='bold',fontsize=19)
        fig.text(.057,.863,'Wild’s 30 mm column   ·   60 mL water   ·   0.59 cm/s superficial air velocity',color=gray,fontsize=10.6)
        for a,title in zip(ax,('A   Gas inventory','B   Liquid circulation','C   Bubble drag')):
            a.set_title(title,loc='left',weight='bold',fontsize=11,pad=9)
            a.grid(axis='y',color='#dbe3e4',lw=.7,zorder=0);a.set_axisbelow(True)
            a.spines[['left','bottom']].set_color('#9baeb2')
        for name,col,lw,lab in [('primary_sato_extended_n18',teal,1.4,'Extra wake mixing'),(report.PRIMARY,blue,1.4,'Primary model')]:
            r=records[name];h=report.array_dict(r['history']);vol=r['identity']['case']['liquid']
            ax[0].plot(h['time_s'],100*h['gas_m3']/(vol+h['gas_m3']),lw=lw,color=col,label=lab)
        ax[0].axhline(obs,color=rust,ls='--',lw=1.5)
        ax[0].text(47,obs+.09,'Wild, Fig. 7',ha='right',color=rust,fontsize=9)
        ax[0].set(xlabel='Time after aeration starts (s)',ylabel='Gas holdup (%)',xlim=(0,48),ylim=(0,3.05));ax[0].legend(loc='lower right',frameon=False,fontsize=8)
        ax[1].axhline(0,color='#647c83',lw=.8)
        for n,col,marker in [(12,'#7a99a3','^'),(18,blue,'o'),(24,'#548d73','s')]:
            a=np.asarray(records[f'primary_long_n{n}']['middle_height_profile'])
            ax[1].plot(a[:,0],a[:,1]*100,lw=1.2,ms=3.9,color=col,marker=marker,label=f'{n} cells')
        ax[1].set(xlabel='Radius / column radius',ylabel='Axial water velocity (cm/s)',xlim=(0,1),xticks=[0,.5,1])
        ax[1].legend(loc='lower left',fontsize=8,frameon=False)
        scenarios=[('primary_sato_extended_n18','Isolated\nclean'),('clean_sato_long_n18','Published\nmobile'),('immobile_sato_long_n18','Published\nimmobile')]
        vals=[100*m[n]['gas_fraction'] for n,_ in scenarios];y=np.arange(3)
        ax[2].bar(y,vals,color=[blue,teal,'#719b8b'],width=.56,zorder=2)
        ax[2].axhline(obs,color=rust,ls='--',lw=1.5,zorder=3);ax[2].text(-.4,obs+.09,'Wild 2.69%',color=rust,fontsize=9)
        for i,v in enumerate(vals):ax[2].text(i,v+.06,f'{v:.2f}%',ha='center',fontsize=9,weight='bold')
        ax[2].set(ylabel='Gas holdup (%)',xticks=y,xticklabels=[lab for _,lab in scenarios],ylim=(0,3.55))
        ax[2].tick_params(axis='x',labelsize=9)
        fig.text(.057,.031,'B shows time averages at mid-height. C uses the same 1.67 mm diameter and wake-mixing model in all three runs.',fontsize=9,color=gray)
        path=Path(output) if output else folder/'column.png'
        fig.savefig(path,dpi=156,facecolor='white');plt.close(fig)
        return path


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',nargs='?',type=Path,default=report.REF);p.add_argument('--output',type=Path)
    o=p.parse_args();print(draw(o.folder,o.output))
