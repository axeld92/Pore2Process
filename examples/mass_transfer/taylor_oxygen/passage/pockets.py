"""Separate the connected Taylor bubble from detached half-phase contours."""
import numpy as np
import pyvista as pv
from vtkmodules.vtkImagingMorphological import vtkImageConnectivityFilter


def neighbours(values):
    for d in range(3):
        for step in (-1, 1):
            adjacent=np.roll(values,step,axis=d)
            if d:
                ix=[slice(None)]*values.ndim
                ix[d]=0 if step==1 else -1
                adjacent[tuple(ix)]=values[tuple(ix)]
            yield adjacent


def isolate(frame, pocket_file=None):
    """Preserve every liquid donor and the primary contour. Extend liquid velocity across detached pockets."""
    phi=frame.phi
    native=pv.ImageData(dimensions=phi.shape,spacing=(1/frame.n,)*3)
    native.point_data['phase']=phi.ravel(order='F')
    mask=vtkImageConnectivityFilter()
    mask.SetInputData(native)
    mask.SetScalarRange(-1e30,.5)
    mask.SetExtractionModeToLargestRegion()
    mask.Update()
    main=pv.wrap(mask.GetOutput()).active_scalars.reshape(phi.shape,order='F')>0
    if not main[2*frame.n,frame.n//2,frame.n//2]:
        raise ValueError('The centred bubble is not the principal connected gas phase')
    extra=(phi<=.5)&~main
    # For the sensitivity calculation retain native phase around every detached pocket.
    # Remove the primary contour and a two-cell halo, which lies inside the liquid in this field.
    if pocket_file is not None:
        halo=main.copy()
        for _ in range(2):
            halo |= np.logical_or.reduce(list(neighbours(halo)))
        if np.any(halo & extra):
            raise ValueError('A detached pocket touches the main interface halo')
        field=np.where(halo,.25,np.minimum(phi-.5,.25))
        # Common Cartesian x centres in the translating frame. y and z stay cell-centred.
        shift=(-2.-frame.start[0])*frame.n
        lo=int(np.floor(shift)); f=shift-lo
        field=((1.-f)*np.roll(field,-lo,axis=0)+f*np.roll(field,-lo-1,axis=0))
        field.astype('<f4').tofile(pocket_file)
    surface=native.contour([.5],scalars='phase',method='flying_edges').connectivity()
    ids=surface.cell_data['RegionId']
    areas=np.bincount(ids,weights=surface.compute_cell_sizes(length=False,volume=False).cell_data['Area'])
    primary=float(max(areas))
    stats=dict(main_area_H2=primary,secondary_area_H2=float(areas.sum()-primary),
               secondary_area_fraction=float(1-primary/areas.sum()),secondary_gas_cells=int(extra.sum()),
               secondary_components_cut_at_periodic_seam=int(len(areas)-1))
    if np.any(extra):
        valid=phi>.5
        while np.any(extra & ~valid):
            count=np.add.reduce([x.astype('u1') for x in neighbours(valid)])
            fill=extra & ~valid & (count>0)
            if not np.any(fill):
                raise ValueError('Liquid velocity could not be extended through a detached pocket')
            for d in range(3):
                values=np.add.reduce(list(neighbours(np.where(valid,frame.vel[...,d],0.))))
                frame.vel[...,d][fill]=values[fill]/count[fill]
            valid[fill]=True
        frame.phi=np.where(extra,.75,phi)
        frame.grad=np.stack(np.gradient(frame.phi,1/frame.n,edge_order=2),axis=-1)
        frame.cross_section=(1-frame.phi).sum(axis=(1,2))/frame.n**2
    return stats
