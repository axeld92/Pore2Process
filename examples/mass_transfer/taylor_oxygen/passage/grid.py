"""A conservative moving-coordinate interpolation of the native 3D OpenLB velocity."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..run import surface_area
from ..whole_bubble.surface import Frame, Timeline, unit
from .carrier import START, H, U0
from .pockets import isolate


HALF = np.array([2., .5, .5])


class Box:
    """Six charts join at shared radial planes. Each angular cell covers a pyramid."""
    def __init__(self, m):
        self.m = m
        shape = np.array([4*m,m,m])
        coords, ids, cells, ends, cell_axis = [], {}, [], [], []
        for axis in range(3):
            j, k = (axis+1)%3, (axis+2)%3
            for side in (0,1):
                for a in range(shape[j]):
                    for b in range(shape[k]):
                        corners = []
                        for da, db in ((0,0),(1,0),(0,1),(1,1)):
                            q = np.zeros(3,dtype=int)
                            q[axis],q[j],q[k] = shape[axis]*side,a+da,b+db
                            key = tuple(q)
                            if key not in ids:
                                ids[key] = len(coords)
                                coords.append((2*q/shape-1)*HALF)
                            corners.append(ids[key])
                        cells.append(corners)
                        cell_axis.append(axis)
                ends.append(len(cells))
        self.nodes, self.corners = np.array(coords), np.array(cells)
        self.center = self.nodes[self.corners].mean(axis=1)
        self.axis = np.array(cell_axis)
        self.base = HALF[self.axis]/(3*m*m)
        self.axial_size = ends[0]
        self.nc = len(cells)
        edge_map, edges, owners, peers = {}, [], [], []
        self.eid = np.zeros((self.nc,4),dtype=int)
        self.sign = np.ones((self.nc,4))
        for i,c in enumerate(cells):
            for side,(a,b) in enumerate(((0,2),(1,3),(0,1),(2,3))):
                key = tuple(sorted((c[a],c[b])))
                if key not in edge_map:
                    edge_map[key] = len(edges)
                    edges.append(key); owners.append(i); peers.append(-1)
                else:
                    peers[edge_map[key]] = i
                    self.sign[i,side] = -1
                self.eid[i,side] = edge_map[key]
        self.edges, self.own, self.peer = np.array(edges), np.array(owners), np.array(peers)
        if min(peers)<0 or not np.isclose(self.base.sum(),4.):
            raise ValueError('Open angular mesh or inconsistent channel volume')
        a,b = self.nodes[self.edges].transpose(1,0,2)
        self.edge_mid = .5*(a+b)
        self.side_vector = np.cross(a,b)
        delta = self.center[self.peer]-self.center[self.own]
        self.side_vector *= np.sign((self.side_vector*delta).sum(1))[:,None]
        self.width = (delta*unit(self.side_vector)).sum(1)

    def div(self, values):
        return np.bincount(self.own,values,minlength=self.nc)-np.bincount(self.peer,values,minlength=self.nc)

    def area(self, gas):
        """Area of the actual interpolated surface, using two-point Gaussian quadrature."""
        corners=gas[self.corners]
        p=self.nodes[self.corners]
        ea,eb=p[:,1]-p[:,0],p[:,2]-p[:,0]
        total=0.
        for a in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
            for b in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
                v00,v10,v01,v11=corners.T
                g=(1-b)*((1-a)*v00+a*v10)+b*((1-a)*v01+a*v11)
                ga=(1-b)*(v10-v00)+b*(v11-v01)
                gb=(1-a)*(v01-v00)+a*(v11-v10)
                lam=np.cbrt(g)[:,None]; e=p[:,0]+a*ea+b*eb
                da=lam*ea+e*ga[:,None]/(3*lam**2)
                db=lam*eb+e*gb[:,None]/(3*lam**2)
                total+=np.linalg.norm(np.cross(da,db),axis=1).sum()/4
        return total

    def project(self, residual, weight):
        """Diagonal-preconditioned graph Poisson solve with the constant mode removed."""
        r = residual-residual.mean()
        diagonal = np.bincount(self.own,weight,minlength=self.nc)+np.bincount(self.peer,weight,minlength=self.nc)
        p = r/diagonal
        rz = r@p
        result = np.zeros(self.nc)
        threshold = max(1e-14,np.linalg.norm(r)*1e-9)
        for _ in range(8*self.m+500):
            if np.linalg.norm(r)<threshold:
                return weight*(result[self.own]-result[self.peer])
            ap = self.div(weight*(p[self.own]-p[self.peer]))
            alpha = rz/(p@ap)
            result += alpha*p
            r -= alpha*ap
            z = r/diagonal
            nxt = r@z
            p = z+(nxt/rz)*p
            rz = nxt
        raise ValueError('The liquid flux projection did not converge')


def liquid_velocity(frame, p, ub):
    """Interpolate only liquid donors with axial periodicity and no-slip duct walls."""
    shape=np.array(frame.phi.shape)
    grid=(p-frame.start)*frame.n
    grid[:,0]%=shape[0]
    grid[:,1:]=np.clip(grid[:,1:],0,shape[1:]-1)
    base=grid.astype(int)
    base[:,1:]=np.minimum(base[:,1:],shape[1:]-2)
    f=grid-base
    support=np.zeros(len(p))
    vel=np.zeros_like(p)
    for i,j,k in np.ndindex(2,2,2):
        ids=((base[:,0]+i)%shape[0],base[:,1]+j,base[:,2]+k)
        w=(f[:,0] if i else 1-f[:,0])*(f[:,1] if j else 1-f[:,1])*(f[:,2] if k else 1-f[:,2])
        w*=frame.phi[ids]>.5
        support+=w
        vel+=w[:,None]*frame.vel[ids]
    if support.min()<1e-12:
        raise ValueError('No liquid donors for a passage flow sample')
    vel/=support[:,None]
    wall=np.clip((.5-abs(p[:,1:]))*(2*frame.n),0,1).prod(axis=1)
    vel[:,0]+=ub
    vel*=wall[:,None]
    vel[:,0]-=ub
    return vel


def directions(frame,box,audit):
    vectors=unit(box.nodes)
    timeline=Timeline(np.array([0.,1.]),[frame,frame])
    p=timeline.radial(0.,vectors,audit)
    return (np.linalg.norm(p,axis=1)/np.linalg.norm(box.nodes,axis=1))**3


def physical_faces(frame,ub,box,g,gt,edges):
    mid = box.edge_mid
    g=g[box.edges].mean(1)
    gt=gt[box.edges].mean(1)
    lam=np.cbrt(g)
    p=lam[:,None]*mid
    phi,grad,_=frame.at(p,'normal')
    normal=unit(grad)
    # Use the nearest native interface, including where equal-volume normalization moved the chart.
    native=frame.liquid_velocity(p,phi,grad,0.)
    mismatch=np.sum((mid*(gt/(3*lam**2))[:,None]-native)*normal,axis=1)
    radii=np.cbrt(g[:,None]+(1-g[:,None])*edges)
    area_scale=.5*np.diff(radii**2,axis=1)
    probe=.5*(radii[:,:-1]+radii[:,1:])
    area=np.linalg.norm(box.side_vector,axis=1)[:,None]*area_scale
    wdist=(probe-lam[:,None])*np.sum(mid*normal,axis=1)[:,None]
    q=np.empty_like(probe)
    for k in range(q.shape[1]):
        pos=mid*probe[:,k,None]
        # On a faceted chart an edge can fall just inside the native diffuse contour.
        # Project the nearest-velocity probe outward only where raw native donors are missing.
        try:
            velocity=liquid_velocity(frame,pos,ub)
        except ValueError:
            surf,_=Timeline(np.array([0.,1.]),[frame,frame]).project(0.,p)
            native_offset=np.maximum(0.,((surf-pos)*normal).sum(1))+1e-8
            velocity=liquid_velocity(frame,pos+native_offset[:,None]*normal,ub)
        velocity+=normal*(mismatch*np.exp(-np.maximum(0.,wdist[:,k])*frame.n))[:,None]
        q[:,k]=np.sum(velocity*box.side_vector,axis=1)*area_scale[:,k]
    weights=area/box.width[:,None]*(np.maximum(wdist,0.)/(np.maximum(wdist,0.)+1/frame.n))**2
    endsize=box.axial_size
    end=liquid_velocity(frame,box.center[:endsize],ub)[:,0]/box.m**2
    outside=np.zeros(box.nc)
    outside[:endsize]=-end
    outside[endsize:2*endsize]=end
    return q,weights,outside


def write_interval(path,box,g0,g1,dt,edges,first,last):
    q,w,outside=[.5*(a+b) for a,b in zip(first,last,strict=True)]
    volume_rate=-box.base*(g1[box.corners]-g0[box.corners]).mean(1)/dt
    error=volume_rate+box.div(q.sum(1))+outside
    if abs(error.sum())>2e-11:
        raise ValueError('Changing liquid volume is inconsistent with periodic incompressibility')
    weight=w.sum(1)
    adjust=box.project(error,weight)[:,None]*w/weight[:,None]
    relative=np.linalg.norm(adjust)/max(np.linalg.norm(q),1e-30)
    q-=adjust
    side=q[box.eid]*box.sign[:,:,None]
    radial=np.zeros((box.nc,len(edges)))
    radial[:,1:]=-np.cumsum(volume_rate[:,None]*np.diff(edges)+side.sum(1),axis=1)
    closure=np.max(abs(radial[:,-1]-outside))/max(np.max(abs(outside)),np.max(abs(q).sum(1)),1e-14)
    if closure>1e-6:
        raise ValueError('Flux reconstruction missed an exterior boundary')
    # Face values are oriented in the two increasing chart coordinates and outward in s.
    field=np.concatenate((side.transpose(0,2,1)*np.array([-1,1,-1,1])/np.diff(edges)[None,:,None],
                          radial[:,:-1,None],radial[:,1:,None]),axis=2)/box.base[:,None,None]
    field.astype('<f4').tofile(path)
    return dict(relative_side_projection=float(relative),relative_outer_residual=float(closure))


def prepare(folder, output, m, nr, stride=1, steady_age=None):
    full=(folder/'passage.json').exists()
    record=read_json(folder/('passage.json' if full else 'volumes.json'))
    n=record['n']; rows=record['frames'][::stride]
    if rows[-1]!=record['frames'][-1]:
        rows=rows+[record['frames'][-1]]
    times=np.array([r['t_star'] for r in rows])
    centre=np.unwrap(np.array([r['centre_x_lu'] for r in rows])*np.pi/(2*n))*2*n/np.pi
    speed=np.gradient(centre/n,times,edge_order=2)
    end=record['end_star'] if full else START+.25
    if steady_age is not None:
        i=int(np.argmin(abs(times-steady_age)))
        if abs(times[i]-steady_age)>.04 or speed[i]<=0:
            raise ValueError('No advancing bubble snapshot at that age')
        end=START+4./speed[i]
        rows=[rows[i],rows[i]]
        times=np.array([START,end])
        centre=np.repeat(centre[i],2); speed=np.repeat(speed[i],2)
    if times[0]>START or times[-1]<end:
        raise ValueError('Incomplete physical oxygen exposure')
    output.mkdir(parents=True,exist_ok=False)
    box=Box(m); edges=np.linspace(0.,1.,nr+1)**2.25
    radii=[]; limits=[]; contour_areas=[]; pockets=[]
    for i,row in enumerate(rows):
        path=folder/row['file']
        if sha(path)!=row['sha256']:
            raise ValueError('Native field digest differs')
        frame=Frame(path,n,centre[i],speed[i])
        if full:
            stats=isolate(frame,output/f'pocket{i}.bin')
            pockets.append(dict(t_star=times[i],**stats))
            area=stats['main_area_H2']
        else:
            area,open_edges=surface_area(frame.phi)
            if open_edges: raise ValueError('Open native gas surface in the passage')
        contour_areas.append(area)
        radii.append(directions(frame,box,i==0))
        timeline=Timeline(np.array([0.,1.]),[frame,frame])
        limits.append(timeline.body_cut(0.,.90))
    gas=np.array([box.base@g[box.corners].mean(1) for g in radii])
    reference=np.interp(START,times,gas)
    radii=np.asarray(radii)*(reference/gas)[:,None]
    chart_areas=np.array([box.area(g) for g in radii])
    derivative=np.gradient(radii,times,axis=0,edge_order=min(2,len(times)-1))
    if np.min(radii)<=0 or np.max(radii)>=1:
        raise ValueError('The gas contour intersects a wall')
    radii[:,box.corners].astype('<f8').tofile(output/'gas.bin')
    axial=np.cbrt(radii)*box.nodes[None,:,0]
    np.savetxt(output/'regions.txt',np.column_stack((axial.min(1),axial.max(1),
               np.asarray(limits)*np.cbrt(reference/gas)[:,None])))
    info=[]
    previous=None
    for i,row in enumerate(rows):
        frame=Frame(folder/row['file'],n,centre[i],speed[i])
        if full and pockets[i]['secondary_gas_cells']:
            isolate(frame)
        current=physical_faces(frame,speed[i],box,radii[i],derivative[i],edges)
        if i:
            info.append(write_interval(output/f'flow{i-1}.bin',box,radii[i-1],radii[i],times[i]-times[i-1],edges,previous,current))
        previous=current
    (output/'grid.txt').write_text(f'{m} {nr} {len(times)} {START:.17g} {end:.17g}\n'+
        ' '.join(map(str,edges))+'\n'+' '.join(map(str,times))+'\n')
    write_json(output/'geometry.json',dict(n=n,m=m,nr=nr,stride=stride,start_star=START,end_star=end,
        secondary_contours=pockets,steady_snapshot_t_star=steady_age,
        liquid_fraction=1-reference/4,gas_volume_H3_range=[gas.min(),gas.max()],
        maximum_radial_rescale_fraction=np.max(abs(np.cbrt(reference/gas)-1)),passage_s=(end-START)*H/U0,
        maximum_relative_area_difference=np.max(abs(chart_areas/contour_areas-1)),
        relative_projection_max=max(r['relative_side_projection'] for r in info),
        periodic_closure_max=max(r['relative_outer_residual'] for r in info),
        native_sha256=[r['sha256'] for r in rows],frame_count=len(rows),reconstruction_sha256=sha(Path(__file__)),
        prepared_sha256={p.name:sha(p) for p in sorted(output.iterdir())}))
    print(output,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('flow',type=Path); parser.add_argument('output',type=Path)
    parser.add_argument('--m',type=int,default=16); parser.add_argument('--radial',type=int,default=28)
    parser.add_argument('--stride',type=int,default=1)
    parser.add_argument('--steady-age',type=float,help='Hold one translating native snapshot throughout a passage')
    a=parser.parse_args()
    prepare(a.flow,a.output,a.m,a.radial,a.stride,a.steady_age)
