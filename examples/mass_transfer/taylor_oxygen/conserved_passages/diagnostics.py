"""Independent native population, geometry and velocity checks."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json

LINKS=('bulk','periodic','face','corner','periodic_wall')


def budget(folder, start=None, end=None):
    """Close each instrumented step and integrate its sampled wall leakage over a specified interval."""
    command=read_json(folder/'command.json')
    hydro=np.genfromtxt(folder/'hydro.csv',names=True,delimiter=',',ndmin=1)
    rows=np.genfromtxt(folder/'phase_budget.csv',names=True,delimiter=',',ndmin=1)
    # CSV stores the phase change with the sign of the inferred gas volume, sum(1-phi).
    delta=np.array([rows['delta_'+k] for k in LINKS])
    abs_delta=np.array([rows['abs_'+k] for k in LINKS])
    change=rows['gas_after_stream']-rows['gas_after_collision']
    result=dict(n=command['n'],mode=command['mode'],step_scale=command['time_step_scale'],
                first_step=int(rows['step'][0]),last_step=int(rows['step'][-1]),sampled_steps=len(rows),
                max_collision_change_cells=float(np.max(abs(rows['gas_after_collision']-rows['gas_before']))),
                max_coupling_change_cells=float(np.max(abs(rows['gas_after_coupling']-rows['gas_after_stream']))),
                max_step_budget_residual_cells=float(np.max(abs(change-delta.sum(axis=0)))),
                max_absolute_link_error_cells={k:float(v.max()) for k,v in zip(LINKS,abs_delta,strict=True)},
                hydro_sha256=sha(folder/'hydro.csv'),ledger_sha256=sha(folder/'phase_budget.csv'))
    for name in ('phase','momentum'):
        q=np.genfromtxt(folder/(name+'_links.csv'),names=True,delimiter=',',ndmin=1)
        result[name+'_links']={k:{field:float(r[field]) for field in q.dtype.names if field!='class'}
                               for k,r in zip(LINKS,q,strict=True)}
    steps=hydro['step']
    start=steps[0] if start is None else start
    end=steps[-1] if end is None else end
    if not steps[0]<=start<end<=steps[-1]: raise ValueError('Budget lies outside native history')
    initial,final=np.interp([start,end],steps,hydro['gas_volume'])
    # A ledger labelled i describes the transition from i-1 to i. The
    # midpoint representation integrates every recorded step exactly when
    # the trace is dense and interpolates sparse traces between audits.
    def integrated(keep):
        mid=rows['step'][keep]-.5
        times=np.r_[start,mid[(mid>start)&(mid<end)],end]
        return [float(np.trapezoid(np.interp(times,mid,v[keep]),times)) for v in delta]
    areas=integrated(slice(None))
    result.update(start_native_step=float(start),end_native_step=float(end),initial_gas_cells=float(initial),
                  final_gas_cells=float(final),observed_gas_gain_cells=float(final-initial),
                  relative_gas_gain=float(final/initial-1),integrated_sampled_gains_cells=dict(zip(LINKS,areas,strict=True)),
                  total_integrated_using_alternate_samples_cells=float(sum(integrated(slice(None,None,2)))))
    return result


def surface_metrics(phi,centre,n):
    """Measure the unscaled native half-phase contour after joining the axial periodic seam."""
    import pyvista as pv
    closest=round(centre)
    phase=np.roll(phi,2*n-closest,axis=0)
    image=pv.ImageData(dimensions=phase.shape,spacing=(1/n,)*3,
                       origin=((-2*n-(centre-closest))/n,.5/n-.5,.5/n-.5))
    image.point_data['phase']=phase.ravel(order='F')
    contours=image.contour([.5],scalars='phase',method='flying_edges').connectivity()
    ids=contours.cell_data['RegionId']
    area=np.bincount(ids,weights=contours.compute_cell_sizes(length=False,volume=False).cell_data['Area'])
    largest=int(np.argmax(area))
    primary=contours.extract_cells(ids==largest).extract_surface(algorithm='dataset_surface').triangulate()
    if primary.n_open_edges:
        raise ValueError('The primary native bubble surface is open')
    # Integrate oriented tetrahedra as a separate volume and first-moment check.
    triangles=primary.points[primary.regular_faces].astype(float)
    a,b,c=triangles.transpose(1,0,2)
    signed=(a*np.cross(b,c)).sum(1)/6
    volume=float(abs(signed.sum()))
    if not np.isclose(volume,primary.volume,rtol=1e-6):
        raise ValueError('Independent native surface integrals disagree')
    offset=float(signed@triangles[:,:,0].sum(1)/(4*signed.sum()))
    film=.5-np.max(abs(primary.points[:,1:]))
    return dict(primary_volume_H3=volume,primary_area_H2=float(area[largest]),
                secondary_area_fraction=float(1-area[largest]/area.sum()),primary_centroid_offset_H=offset,
                minimum_film_H=float(film),primary_length_H=float(np.ptp(primary.points[:,0])))


def geometry(series):
    record=read_json(series/'passage.json');n=record['n'];rows=record['frames']
    time=np.array([r['t_star'] for r in rows])
    stops=np.asarray(record['crossings_star'])
    metrics=[]
    for row in rows:
        field=np.memmap(series/row['file'],'<f8',mode='r',shape=(4*n,n,n,4))
        metrics.append(surface_metrics(field[...,0],row['centre_x_lu'],n))
    values={k:np.array([entry[k] for entry in metrics]) for k in metrics[0]}
    mask=(time>=stops[0])&(time<=stops[-1])
    crossing={k:np.interp(stops,time,v).tolist() for k,v in values.items()}
    ranges={k:[float(v[mask].min()),float(v[mask].max())] for k,v in values.items()}
    native_x=np.unwrap(np.array([r['centre_x_lu'] for r in rows])*np.pi/(2*n))*2/np.pi
    primary_x=np.interp(stops,time,native_x+values['primary_centroid_offset_H'])
    return dict(at_crossings=crossing,ranges=ranges,
                max_connected_period_error=float(np.max(abs(np.diff(primary_x)/4-1))),
                end_connected_sharp_volume_relative_change=crossing['primary_volume_H3'][-1]/crossing['primary_volume_H3'][0]-1)


def largest_phase_mask(image, shape, gas):
    """Return the face-connected native nodes of the largest gas or liquid region."""
    import pyvista as pv
    from vtkmodules.vtkImagingMorphological import vtkImageConnectivityFilter

    mask=vtkImageConnectivityFilter()
    mask.SetInputData(image)
    mask.SetScalarRange(*((-1e30,.5) if gas else (np.nextafter(.5,1.),1e30)))
    mask.SetExtractionModeToLargestRegion()
    mask.Update()
    return pv.wrap(mask.GetOutput()).active_scalars.reshape(shape,order='F')>0


def secondary_phases(source):
    """Measure detached gas outside the main bubble and isolated liquid within the periodic cell."""
    import pyvista as pv
    record=read_json(source/'passage.json')
    n=record['n']
    frames=[]
    for row in record['frames']:
        if not record['start_star']<=row['t_star']<=record['end_star']: continue
        raw=np.memmap(source/row['file'],'<f8','r',shape=(4*n,n,n,4))
        phi=np.roll(raw[...,0],2*n-round(row['centre_x_lu']),axis=0)
        image=pv.ImageData(dimensions=phi.shape)
        image.point_data['phase']=phi.ravel(order='F')
        counts=[]
        for gas in (True,False):
            phase=phi<=.5 if gas else phi>.5
            largest=largest_phase_mask(image,phi.shape,gas)
            counts.append(int(np.count_nonzero(phase & ~largest)))
        frames.append((row['t_star'],*counts))
    counts=np.asarray(frames)
    return dict(flow=record['native_flow'],n=n,frames=len(counts),passages=record['passages'],
                max_detached_gas_cells=int(counts[:,1].max()),max_isolated_liquid_cells=int(counts[:,2].max()),
                frames_with_detached_gas=int(np.count_nonzero(counts[:,1])),
                frames_with_isolated_liquid=int(np.count_nonzero(counts[:,2])))



if __name__=='__main__':
    measurements = {'budget': budget, 'geometry': geometry, 'topology': secondary_phases}
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=measurements)
    p.add_argument('folder',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    write_json(a.output, measurements[a.action](a.folder))
