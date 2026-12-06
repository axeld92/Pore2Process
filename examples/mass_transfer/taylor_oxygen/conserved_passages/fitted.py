"""Fit a conservative oxygen grid using velocity samples from native liquid cells."""
from itertools import product
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..passage import grid
from ..passage.pockets import isolate
from ..repeated_passages.prepare import principal_motion
from ..whole_bubble.surface import Frame, Timeline, unit
from .diagnostics import largest_phase_mask


def exterior_liquid(frame):
    """Trace only the surface bordering the connected slug, preserving its native interpolation."""
    import pyvista as pv

    phi=frame.phi
    image=pv.ImageData(dimensions=phi.shape)
    image.point_data['phase']=phi.ravel(order='F')
    exterior=largest_phase_mask(image,phi.shape,gas=False)
    if not (exterior[0].all() and exterior[-1].all()):
        raise ValueError('The periodic cross-sections bounding the centred bubble must lie in the liquid slug')
    enclosed=(phi>.5)&~exterior
    nodes=np.argwhere(enclosed)
    if len(nodes):
        # Two nodes in a common trilinear interpolation cell differ by at most one on each axis.
        offsets=np.array(list(product((-1,0,1),repeat=3)))
        adjacent=nodes[:,None]+offsets
        adjacent[...,0]%=phi.shape[0]
        adjacent[...,1:]=np.clip(adjacent[...,1:],0,np.array(phi.shape[1:])-1)
        if exterior[tuple(adjacent.transpose(2,0,1))].any():
            raise ValueError('An enclosed liquid node shares an interpolation cell with the exterior liquid')
        # Reflect only the enclosed liquid values across the half-phase threshold for ray tracing.
        # The measured gradient, velocity and cross-section are retained, as are all exterior stencils.
        frame.phi=np.where(enclosed,1.-phi,phi)
    return exterior,len(nodes)


class LiquidVelocity:
    def __init__(self,frame,liquid):
        self.frame=frame
        self.liquid=liquid
        self.samples=0
        self.extended=0
        self.max_nearest=0.
        self.max_fourth=0.

    def neighbours(self,points):
        """For an empty interpolation stencil use its four closest actual liquid nodes."""
        f=self.frame
        shape=np.array(self.liquid.shape)
        centres=np.rint(points).astype(int)
        values=np.empty((len(points),3))
        work=np.arange(len(points))
        radius=2
        while len(work):
            # Every as-yet unexamined node is at least radius+0.5 away in one direction.
            offsets=np.array(list(product(range(-radius,radius+1),repeat=3)))
            remaining=[]
            for group in np.array_split(work,max(1,(len(work)+63)//64)):
                nodes=centres[group,None,:]+offsets
                distances=((nodes-points[group,None,:])**2).sum(axis=2)
                valid=((nodes[...,1:]>=0)&(nodes[...,1:]<shape[1:])).all(2)
                nodes[:,:,0]%=shape[0]
                nodes[:,:,1:]=np.clip(nodes[:,:,1:],0,shape[1:]-1)
                valid &= self.liquid[tuple(nodes.transpose(2,0,1))]
                distances[~valid]=np.inf
                four=np.argpartition(distances,3,axis=1)[:,:4]
                d2=np.take_along_axis(distances,four,axis=1)
                known=d2.max(1)<(radius+.5)**2
                if np.any(known):
                    selected=np.take_along_axis(nodes,four[:,:,None],axis=1)[known]
                    weight=1./d2[known]
                    values[group[known]]=(weight[:,:,None]*f.vel[tuple(selected.transpose(2,0,1))]).sum(1)/weight.sum(1)[:,None]
                    self.max_nearest=max(self.max_nearest,float(np.sqrt(d2[known].min(1).max())))
                    self.max_fourth=max(self.max_fourth,float(np.sqrt(d2[known].max())))
                remaining.extend(group[~known])
            work=np.array(remaining,dtype=int)
            radius+=1
            if len(work) and radius>self.frame.n:
                raise ValueError('No local native liquid surrounds the fitted probe')
        return values

    def __call__(self,p,ub):
        f=self.frame
        shape=np.array(self.liquid.shape)
        pos=(p-f.start)*f.n
        pos[:,0]%=shape[0]
        pos[:,1:]=np.clip(pos[:,1:],0,shape[1:]-1)
        base=pos.astype(int)
        base[:,1:]=np.minimum(base[:,1:],shape[1:]-2)
        part=pos-base
        support=np.zeros(len(p))
        velocity=np.zeros_like(p)
        for i,j,k in np.ndindex(2,2,2):
            ids=((base[:,0]+i)%shape[0],base[:,1]+j,base[:,2]+k)
            w=((part[:,0] if i else 1-part[:,0])*(part[:,1] if j else 1-part[:,1])*
               (part[:,2] if k else 1-part[:,2]))*self.liquid[ids]
            support+=w
            velocity+=w[:,None]*f.vel[ids]
        wet=support>=1e-12
        velocity[wet]/=support[wet,None]
        self.samples+=len(p)
        self.extended+=int((~wet).sum())
        if not wet.all():
            velocity[~wet]=self.neighbours(pos[~wet])
        wall=np.clip((.5-abs(p[:,1:]))*(2*f.n),0,1).prod(axis=1)
        velocity[:,0]+=ub
        velocity*=wall[:,None]
        velocity[:,0]-=ub
        return velocity


def physical_faces(frame,velocity,ub,box,g,gt,edges,audit_rays=False):
    mid=box.edge_mid
    g,gt=(a[box.edges].mean(1) for a in (g,gt))
    lam=np.cbrt(g)
    timeline=Timeline(np.array([0.,1.]),[frame,frame])
    # Measure each edge's native intersection on its own ray. Faceting and the
    # sharp-volume normalization can shift the fitted interface inside or outside it.
    surface=timeline.radial(0.,unit(mid),audit=audit_rays)
    _,normal,_=timeline.at(0.,surface,'normal')
    mismatch=((mid*(gt/(3*lam**2))[:,None]-velocity(surface,ub))*normal).sum(1)
    radii=np.cbrt(g[:,None]+(1-g[:,None])*edges)
    area_scale=.5*np.diff(radii**2,axis=1)
    probes=.5*(radii[:,:-1]+radii[:,1:])
    distance=np.maximum(0.,(probes-lam[:,None])*(mid*normal).sum(1)[:,None])
    q=np.empty_like(probes)
    for k in range(q.shape[1]):
        u=velocity(mid*probes[:,k,None],ub)
        u+=normal*(mismatch*np.exp(-distance[:,k]*frame.n))[:,None]
        q[:,k]=(u*box.side_vector).sum(1)*area_scale[:,k]
    area=np.linalg.norm(box.side_vector,axis=1)[:,None]*area_scale
    weights=area/box.width[:,None]*(distance/(distance+1/frame.n))**2
    end=velocity(box.center[:box.axial_size],ub)[:,0]/box.m**2
    outside=np.zeros(box.nc)
    outside[:2*box.axial_size]=np.r_[-end,end]
    return q,weights,outside


def moving(source,output,m,nr,stride=1):
    history=read_json(source/'passage.json')
    exterior_only=history.get('flow',{}).get('phase_setup')=='wet-gas'
    rows=history['frames'][::stride]
    if rows[-1]!=history['frames'][-1]: rows=rows+[history['frames'][-1]]
    n=history['n']
    times=np.array([r['t_star'] for r in rows])
    centres=np.unwrap(np.array([r['centre_x_lu'] for r in rows])*np.pi/(2*n))*2*n/np.pi
    speed=np.gradient(centres/n,times,edge_order=2)
    box=grid.Box(m)
    edges=np.linspace(0.,1.,nr+1)**2.25
    output.mkdir(parents=True)
    radii=[]; limits=[]; pockets=[]
    for i,row in enumerate(rows):
        path=source/row['file']
        if sha(path)!=row['sha256']: raise ValueError('A native velocity snapshot changed')
        frame=Frame(path,n,centres[i],speed[i])
        stats=isolate(frame)
        if exterior_only:
            _,stats['enclosed_liquid_cells']=exterior_liquid(frame)
        pockets.append(dict(t_star=times[i],**stats))
        radii.append(grid.directions(frame,box,exterior_only or i==0))
        limits.append(Timeline(np.array([0.,1.]),[frame,frame]).body_cut(0.,.90))
    gas=np.array([box.base@g[box.corners].mean(1) for g in radii])
    start,end=history['start_star'],history['end_star']
    reference=np.interp(start,times,gas)
    radii=np.asarray(radii)*(reference/gas)[:,None]
    if np.min(radii)<=0. or np.max(radii)>=1.: raise ValueError('The fitted main interface crosses a wall')
    derivative=np.gradient(radii,times,axis=0,edge_order=2)
    areas=np.array([box.area(g) for g in radii])
    radii[:,box.corners].astype('<f8').tofile(output/'gas.bin')
    axial=np.cbrt(radii)*box.nodes[None,:,0]
    np.savetxt(output/'regions.txt',np.c_[axial.min(1),axial.max(1),np.asarray(limits)*np.cbrt(reference/gas)[:,None]])
    projections=[]; donors=[]
    previous=None
    for i,row in enumerate(rows):
        frame=Frame(source/row['file'],n,centres[i],speed[i])
        native_liquid=frame.phi>.5
        if pockets[i]['secondary_gas_cells']: isolate(frame)
        if exterior_only:
            exterior,count=exterior_liquid(frame)
            if count!=pockets[i]['enclosed_liquid_cells']:
                raise ValueError('The surface and its velocity donors have different enclosed liquid')
            native_liquid &= exterior
        velocity=LiquidVelocity(frame,native_liquid)
        current=physical_faces(frame,velocity,speed[i],box,radii[i],derivative[i],edges,audit_rays=exterior_only)
        donors.append(dict(samples=velocity.samples,extended=velocity.extended,max_nearest_cells=velocity.max_nearest,
                           max_fourth_cells=velocity.max_fourth))
        if i:
            projections.append(grid.write_interval(output/f'flow{i-1}.bin',box,radii[i-1],radii[i],
                               times[i]-times[i-1],edges,previous,current))
        previous=current
    (output/'grid.txt').write_text(f'{m} {nr} {len(times)} {start:.17g} {end:.17g}\n'+
             ' '.join(map(str,edges))+'\n'+' '.join(map(str,times))+'\n')
    exterior_checks=dict(exterior_liquid_only=True,audited_node_rays_per_frame=len(box.nodes),
                         audited_edge_rays_per_frame=len(box.edge_mid)) if exterior_only else {}
    write_json(output/'geometry.json',dict(n=n,m=m,nr=nr,stride=stride,start_star=start,end_star=end,**exterior_checks,
        liquid_fraction=1-reference/4,frame_count=len(rows),secondary_contours=pockets,
        gas_volume_H3_range=[gas.min(),gas.max()],maximum_radial_rescale_fraction=np.max(abs(np.cbrt(reference/gas)-1)),
        maximum_relative_area_difference=np.max(abs(areas/[r['main_area_H2'] for r in pockets]-1)),
        relative_projection_max=max(r['relative_side_projection'] for r in projections),
        periodic_closure_max=max(r['relative_outer_residual'] for r in projections),
        liquid_donor_checks=donors,native_sha256=[r['sha256'] for r in rows],
        reconstruction_sha256=sha(Path(__file__)),prepared_sha256={p.name:sha(p) for p in sorted(output.iterdir())}))
    write_json(output/'series.json',dict(flow_model='continuously evolved OpenLB flow',crossings_star=history['crossings_star'],
               native_series_sha256=sha(source/'passage.json'),**principal_motion(output,history)))
    print(output,flush=True)
