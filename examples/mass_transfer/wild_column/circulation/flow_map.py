"""Draw an azimuthal cross-section from measured-in-simulation velocity components."""
import argparse
import gzip
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from . import report


def draw(folder=report.REF):
    folder=Path(folder);m=json.loads((folder/'summary.json').read_text())
    raw=json.loads(gzip.decompress((folder/'records.json.gz').read_bytes()))[report.PRIMARY]
    q=raw['identity']['case']
    profile=np.array(raw['rz_profile']);stats=m['cases'][report.PRIMARY]
    height_mm=1e3*(q['liquid']/(np.pi*(q['column']/2)**2)+stats['expansion_m'])
    radius_mm=q['column']*500;z=np.arange(.1,1,.2);r=(np.arange(8)+.5)/8
    w=np.full((5,8),np.nan);u=w.copy()
    for zz,rr,wz,ur,alpha in profile:
        i,j=int(zz*5),int(rr*8);w[i,j]=100*wz;u[i,j]=100*ur
    cols=['#876f54','#146882','#58836d']
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False}):
        fig=plt.figure(figsize=(8.6,4.7));gs=fig.add_gridspec(1,3,width_ratios=[.95,.09,1.65],left=.085,right=.97,bottom=.18,top=.78,wspace=.47)
        ax=fig.add_subplot(gs[0]);cax=fig.add_subplot(gs[1]);b=fig.add_subplot(gs[2])
        fig.text(.075,.937,'Water rises inside the column and returns along the wall',fontsize=16,weight='bold',color='#193641')
        fig.text(.075,.862,'Primary run   ·   velocities averaged from 6 to 24 s   ·   18 water cells across the diameter',color='#46626d')
        WM=np.c_[w[:,::-1],w];UM=np.c_[-u[:,::-1],u]
        x=np.r_[-r[::-1],r]*radius_mm;Z=z*height_mm
        c=ax.pcolormesh(np.linspace(-radius_mm,radius_mm,17),np.linspace(0,height_mm,6),WM,
                        cmap='RdBu_r',norm=TwoSlopeNorm(0,-3.2,3.2),rasterized=True)
        ax.quiver(x,Z,UM,WM,angles='xy',scale_units='xy',scale=.32,width=.011,color='#202b32',pivot='middle')
        ax.axvline(0,ls=':',lw=.7,color='#707c82')
        ax.set(aspect='equal',xlabel='Distance from axis (mm)',ylabel='Height above plate (mm)',xticks=[-15,0,15],yticks=[0,20,40,60,80])
        for sp in ax.spines.values():sp.set_visible(True);sp.set_color('#748b94')
        cb=fig.colorbar(c,cax=cax,extend='both',ticks=[-3,-2,-1,0,1,2,3]);cax.set_title('cm/s',fontsize=9,pad=6)
        b.grid(axis='y',color='#dbe3e4',lw=.7)
        b.axhline(0,ls='-',lw=.8,color='#7d878b')
        for i,col,label in [(0,cols[0],'Lower fifth'),(2,cols[1],'Middle fifth'),(4,cols[2],'Upper fifth')]:
            b.plot(r,w[i,:],color=col,label=label,lw=1.7,marker='o',ms=4)
        b.set(xlabel='Radius / column radius',ylabel='Vertical water velocity (cm/s)',xlim=(0,1),xticks=[0,.25,.5,.75,1],ylim=(-3.3,3.3))
        b.legend(frameon=False,ncol=1,fontsize=9,loc='lower left')
        fig.text(.075,.047,'Arrows show the simulated mean radial and vertical motion. Both sides are mirrored from the same azimuthal average.',fontsize=8.4,color='#46626d')
        path=folder/'circulation.png';fig.savefig(path,dpi=155,facecolor='white');plt.close(fig);return path


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path,nargs='?',default=report.REF)
    print(draw(p.parse_args().folder))
