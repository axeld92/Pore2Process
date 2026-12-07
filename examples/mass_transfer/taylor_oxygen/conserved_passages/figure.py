"""Plot measured gas volume, native contours and oxygen uptake in the evolving flow."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from pore2process_demo.io import read_json, sha
from .report import REFERENCE


def draw(report,filename):
    import pyvista as pv

    fig=plt.figure(figsize=(10.4,9.6),layout='constrained')
    panels=fig.add_gridspec(4,2,height_ratios=(1,1,.09,.9))
    gas,surface,rates,blocks=[fig.add_subplot(panels[i,j]) for i in range(2) for j in range(2)]
    legend=fig.add_subplot(panels[2,:])
    section=fig.add_subplot(panels[3,:])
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
    surface.set(title='Area of smaller phase interfaces',xlabel='Complete passages',ylabel='Share of total interface area (%)')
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
    for ax in (gas,surface,rates,blocks):
        ax.grid(axis='y',alpha=.20)
        ax.spines[['top','right']].set_visible(False)
        ax.title.set_fontsize(11)
    gas.legend(frameon=False,fontsize=8)
    handles,labels=rates.get_legend_handles_labels()
    legend.set_axis_off()
    legend.legend(handles,labels,loc='center',ncol=3,frameon=False,fontsize=8.5)
    field=REFERENCE/'oxygen_after_96_passages.vti'
    if sha(field)!=report['oxygen_field']['sha256']:
        raise ValueError('The plotted oxygen section must come from the reported 96-passage field')
    mesh=pv.read(field)
    shape=np.asarray(mesh.dimensions)-1
    centre=shape[2]//2
    water,mass=[np.asarray(mesh.cell_data[name]).reshape(shape,order='F')[:,:,centre-1:centre+1].sum(2)
                for name in ('liquid_volume_over_whole_cell','volume_weighted_oxygen_over_whole_cell')]
    saturation=np.divide(mass,water,out=np.full_like(mass,np.nan),where=water>0.)
    x,y=[mesh.origin[d]+np.arange(shape[d]+1)*mesh.spacing[d] for d in (0,1)]
    cmap=plt.colormaps['viridis'].copy()
    cmap.set_bad('#e5e5e5')
    image=section.pcolormesh(x,y,saturation.T,cmap=cmap,vmin=0.,vmax=1.,shading='flat')
    section.set(aspect='equal',xlabel='Axial distance from bubble centre (µm)',ylabel='Transverse distance (µm)',
                title=f'Oxygen in the central {2*mesh.spacing[2]:g} µm of the channel after 96 passages')
    section.title.set_fontsize(11)
    fig.colorbar(image,ax=section,label='Fraction of oxygen saturation',shrink=.82,pad=.025)
    fig.savefig(filename,dpi=175)
    plt.close(fig)


if __name__=='__main__':
    draw(read_json(REFERENCE/'summary.json'),REFERENCE/'evolving_passages.png')
