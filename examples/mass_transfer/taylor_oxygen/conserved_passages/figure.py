"""Plot measured gas volume, native contours and oxygen uptake in the evolving flow."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from pore2process_demo.io import read_json
from .report import REFERENCE


def draw(report,filename):
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    gas,surface,rates,blocks=axes.ravel()
    teal,brown='#146883','#a35730'
    bluegray='#657492'
    studies=report['studies']
    long=studies[report['long_record']]
    baseline=studies['base24']
    accelerated=studies[report['step_sensitivity']]
    original_marker=studies[report['original_liquid_marker']]
    def volume(flow,style,color,label):
        values=np.asarray(flow['gas_volume_H3_at_crossings'][:11])
        gas.plot(np.arange(len(values)),100*(values/values[0]-1.),style,color=color,lw=2,ms=4,label=label)
    volume(report['original_flow'],'s-',brown,'Original wall distance')
    volume(baseline['flow'],'o-',teal,'Exact wall distance')
    gas.set(title='Gas volume on the 32-cell flow grid',xlabel='Complete passages',ylabel='Change since first exposure (%)',
            xticks=[0,2,4,6,8,10])
    for case,color,shape,label in ((long,teal,'o','Gas indicator, original step'),
                                    (original_marker,bluegray,'^','Liquid indicator, original step'),
                                    (accelerated,brown,'s','Liquid indicator, longer step')):
        geom=case['flow']['geometry']['at_crossings']
        area=100*np.array(geom['secondary_area_fraction'])
        surface.plot(np.arange(len(area)),area,lw=1.3,color=color,label=label)
        groups=case['runs']['forward']['result']['grouped_history']
        x=[(g['first']+g['last'])/2 for g in groups]
        y=[g['kLa_cell_s_inv']['mean'] for g in groups]
        e=[g['kLa_cell_s_inv']['halfwidth'] for g in groups]
        rates.errorbar(x,y,e,color=color,fmt=shape+'-',lw=1.3,ms=3.5,capsize=2,label=label)
    surface.set(title='Interface area outside the main contour',xlabel='Complete passages',ylabel='Share of native interface area (%)')
    rates.set(title='Uptake through the connected bubble',xlabel='Passage at centre of averaging window',
              ylabel=r'$k_La$ per total volume (s⁻¹)')
    late=long['runs']['forward']['result']['late']
    for result,offset,marker,color,label in ((late,-.15,'o',teal,'Gas indicator, original step'),
              (original_marker['runs']['forward']['result']['late'],0.,'^',bluegray,'Liquid indicator, original step'),
              (accelerated['runs']['forward']['result']['late'],.15,'s',brown,'Liquid indicator, longer step')):
        means=[v['mean'] for v in result['block_kla']]
        errors=[v['halfwidth'] for v in result['block_kla']]
        blocks.errorbar(np.arange(3)+offset,means,errors,color=color,fmt=marker,ms=5,capsize=4,label=label)
    blocks.set(title='Uptake over the final three blocks',xticks=np.arange(3),
               xticklabels=[f'{i}–{j}' for i,j in late['passage_ranges']],xlim=(-.5,2.5),
               xlabel='Passages in block',ylabel=r'$k_La$ per total volume (s⁻¹)')
    for ax in (surface,rates): ax.set_xticks([0,24,48,72,96])
    for ax in axes.ravel():
        ax.grid(axis='y',alpha=.20)
        ax.spines[['top','right']].set_visible(False)
        ax.title.set_fontsize(11)
        ax.legend(frameon=False,fontsize=8)
    fig.savefig(filename,dpi=175)
    plt.close(fig)


if __name__=='__main__':
    draw(read_json(REFERENCE/'summary.json'),REFERENCE/'evolving_passages.png')
