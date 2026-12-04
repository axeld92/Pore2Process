import numpy as np
import pyvista as pv
import pytest

from pore2process_demo.io import read_json, sha
from examples.mass_transfer.taylor_oxygen.passage import grid, pockets
from examples.mass_transfer.taylor_oxygen.passage.carrier import HERE
from examples.mass_transfer.taylor_oxygen.whole_bubble.surface import Frame


def test_closed_charts_preserve_volume_area_and_moving_flux(tmp_path):
    box=grid.Box(6)
    g=np.full(len(box.nodes),.125)
    assert box.base @ g[box.corners].mean(1)==pytest.approx(.5)
    assert box.area(g)==pytest.approx(4.5)
    ends=g+.01*box.nodes[:,0]
    edges=np.array([0.,.15,.55,1.])
    q=np.zeros((len(box.edges),len(edges)-1))
    faces=q,np.ones_like(q),np.zeros(box.nc)
    out=tmp_path/'flow.bin'
    grid.write_interval(out,box,g,ends,.4,edges,faces,faces)
    flux=np.fromfile(out,'<f4').reshape(box.nc,len(edges)-1,6)
    local=flux[:,:,1]-flux[:,:,0]+flux[:,:,3]-flux[:,:,2]+(flux[:,:,5]-flux[:,:,4])/np.diff(edges)
    target=(ends-g)[box.corners].mean(1)/.4
    # Face fluxes are stored in single precision, including the nearly cancelling side fluxes.
    roundoff=4*np.finfo(flux.dtype).eps*(np.max(abs(flux[:,:,:4]))+np.max(abs(flux[:,:,4:]))/min(np.diff(edges)))
    np.testing.assert_allclose(local,np.broadcast_to(target[:,None],local.shape),atol=roundoff)
    np.testing.assert_allclose(flux[:,0,4],0.)
    np.testing.assert_allclose(flux[:,-1,5],0.,atol=1e-10)


def test_pocket_sensitivity_preserves_primary_geometry_and_liquid_donors(tmp_path):
    n=24
    x=(np.arange(4*n)-2*n)/n
    y=(np.arange(n)+.5)/n-.5
    xx,yy,zz=np.meshgrid(x,y,y,indexing='ij')
    main=np.sqrt(xx**2+yy**2+zz**2)-.31
    extra=np.sqrt((xx-1.15)**2+yy**2+zz**2)-.11
    phi=np.clip(.5+5*np.minimum(main,extra),0.,1.)
    field=np.empty((*phi.shape,4),'<f8')
    field[...,0]=phi
    field[...,1:]=np.where((phi>.5)[...,None],[.1,.2,.3],[100.,100.,100.])*(.36/n)
    path=tmp_path/'native.bin'; field.tofile(path)
    frame=Frame(path,n,2*n,0.); sensitivity=tmp_path/'pocket.bin'
    stats=pockets.isolate(frame,sensitivity)
    assert stats['secondary_components_cut_at_periodic_seam']==1
    assert stats['secondary_area_fraction']>.06
    np.testing.assert_array_equal(frame.phi[xx<.7],phi[xx<.7])
    np.testing.assert_array_equal(frame.vel[phi>.5],field[...,1:][phi>.5]/(.36/n))
    np.testing.assert_allclose(frame.vel[extra<0],np.broadcast_to([.1,.2,.3],frame.vel[extra<0].shape))
    pocket=np.fromfile(sensitivity,'<f4').reshape(phi.shape)
    assert np.min(pocket[xx<.7])>0 and np.min(pocket)<0


def test_published_analytical_controls_and_short_window():
    rec=read_json(HERE/'reference/summary.json'); runs=rec['runs']
    for row in rec['controls']['controls']:
        np.testing.assert_array_less(abs(np.asarray(row['measured'])-row['analytic']),4*np.asarray(row['standard_errors']))
    for axis in ('sphere_forward','sphere_backward'):
        run=runs[axis]; exact=rec['grids'][run['grid_digest']]['exact_cumulative_kLa_s_inv'][-1]
        val=run['result']['kLa_total_s_inv']
        assert abs(val['mean']-exact)<val['mc95_halfwidth']
    early=runs['early_fine']['result']['early_kLa_total_s_inv']
    assert abs(early['mean']-rec['earlier_kLa_total_s_inv'])<early['mc95_halfwidth']


def test_whole_passage_budget_field_and_slug():
    rec=read_json(HERE/'reference/summary.json'); runs=rec['runs']
    f,b=[runs[k]['result'] for k in ('passage_forward','passage_backward')]
    g=rec['grids'][runs['passage_forward']['grid_digest']]
    assert .005<g['passage_s']<.006
    for r in (f,b):
        kla=r['kLa_total_s_inv']; eps=r['physical_liquid_fraction']
        assert 2.5<kla['mean']<3.5
        assert r['kLa_liquid_s_inv']['mean']*eps==pytest.approx(kla['mean'])
        assert 1-np.exp(-kla['mean']*g['passage_s']/eps)==pytest.approx(r['liquid_saturation']['mean'],abs=1e-5)
    assert abs(f['kLa_total_s_inv']['mean']-b['kLa_total_s_inv']['mean'])<np.hypot(f['kLa_total_s_inv']['mc95_halfwidth'],b['kLa_total_s_inv']['mc95_halfwidth'])
    coarse=runs['passage_coarser_transport']['result']['kLa_total_s_inv']
    assert abs(f['kLa_total_s_inv']['mean']-coarse['mean'])<np.hypot(f['kLa_total_s_inv']['mc95_halfwidth'],coarse['mc95_halfwidth'])
    control=runs['no_diffusion']['result']
    assert control['gas_hits']==0 and control['axial_uniform_tracer_total_variation']<.015
    assert runs['pockets_zero_D']['result']['kLa_total_s_inv']['mean']>0
    assert .25<b['slug_oxygen_fraction']['mean']<.8
    assert 0<b['slug_liquid_saturation']['mean']<b['liquid_saturation']['mean']
    assert sum(v['mean'] for v in b['origins_of_slug_oxygen'].values())==pytest.approx(1.)
    out=HERE/'reference/oxygen_field.vti'
    assert sha(out)==rec['field']['sha256']
    data=pv.read(out).cell_data
    c=data['oxygen_C_over_Csat']; volume=data['liquid_volume_over_whole_cell']
    assert np.nanmin(c)>=0 and np.nanmax(c)<=1
    assert np.nansum(c*volume)/g['liquid_fraction']==pytest.approx(b['liquid_saturation']['mean'])
    assert rec['source_sha256']=={p.name:sha(p) for p in HERE.iterdir() if p.suffix in ('.py','.cpp','.h')}
