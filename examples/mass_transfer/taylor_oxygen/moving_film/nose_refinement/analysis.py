"""Trace the local gas cap and replay both oxygen reconstructions on its moving liquid side."""
import argparse
from pathlib import Path

from contourpy import contour_generator
import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ...carrier_audit.extract import interpolate
from .. import kinematics as kin, nose_strain, oxygen_study as oxygen
from ..oxygen_check import check_budget

H, U = oxygen.H, oxygen.U0
S = np.arange(113)*.0025  # 0..112 µm in 1 µm intervals, from the tip.
ETA = np.arange(65)*.0005  # 0..12.8 µm; native velocity interpolation precedes the scalar solve.
NOSE = S <= .20


def cap_frame(x, y, moments, n, level=.5, box=None):
    phi=moments[...,0]
    ys=np.r_[y[y<0],0.]
    plane=np.empty((len(x),len(ys)))
    plane[:,:-1]=phi[:,y<0]
    plane[:,-1]=interpolate(x,y,phi[...,None],x,np.zeros_like(x))[:,0]
    paths=contour_generator(x=x,y=ys,z=plane.T,line_type="Separate").lines(level)
    branches=[]
    for path in paths:
        if abs(path[-1,1])<1e-14:
            path=path[::-1]
        if abs(path[0,1])<1e-14 and path[0,0]>.4:
            branches.append(path)
    if len(branches)!=1:
        raise ValueError("Expected a unique forward tip of the local gas cap")
    path=branches[0]
    arc=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(path,axis=0),axis=1))]
    if arc[-1]<S[-1]:
        raise ValueError("The local patch does not enclose the buffered nose arc")
    xy=np.column_stack([np.interp(S,arc,v) for v in path.T])
    h=1/n
    gx,gy=np.gradient(phi,h,edge_order=2)
    gzz=(moments[...,1]-phi)/h**2
    gradients=interpolate(x,y,np.stack([gx,gy,gzz],axis=-1),*xy.T)
    length=np.linalg.norm(gradients[:,:2],axis=1)
    if length.min()<1e-6:
        raise ValueError("Indeterminate gas normal")
    normal=gradients[:,:2]/length[:,None]
    tip_angle_deg=float(np.rad2deg(np.arctan2(normal[0,1],normal[0,0])))
    normal[0]=(1.,0.)
    tangent=np.column_stack((normal[:,1],-normal[:,0]))
    q=xy[:,None]+normal[:,None]*ETA[None,:,None]
    qx,qy=q[...,0],q[...,1]
    def distance(bounds, selection):
        xx, yy = qx[selection], qy[selection]
        return min(xx.min()-bounds[0],bounds[1]-xx.max(),yy.min()-bounds[2],bounds[3]-yy.max())/h
    crop = (x[0],x[-1],y[0],y[-1])
    box = crop if box is None else box
    clearance = distance(box, slice(None))
    if min(clearance, distance(crop, slice(None))) < 2:
        raise ValueError("Oxygen velocity donors reach the prescribed patch shell")
    # The old interpolator includes the duct wall at y/H=-0.5. Every query
    # here is inside the native crop, beyond the outer two prescribed nodes.
    values=np.pad(moments[...,2:].copy(),((0,0),(1,0),(0,0)))
    values[...,2]/=h
    donors=np.pad(phi>level,((0,0),(1,0)),constant_values=False)
    events=[]
    sampled=kin.liquid_velocity(x,y,phi,values,donors,xy,normal,ETA,np.ones_like(qx,dtype=bool),
                                qx,qy,level,events).reshape(*qx.shape,3)
    field=dict(x_H=xy[:,0],y_H=xy[:,1],normal_xy=normal,tangent_xy=tangent,
               curvature_z_H=gradients[:,2]/length,ut_U0=np.sum(sampled[...,:2]*tangent[:,None],axis=-1),
               un_U0=np.sum(sampled[...,:2]*normal[:,None],axis=-1),duz_dz_H_U0=sampled[...,2],
               s_H=S,wall_distance_H=np.divide(-.5-xy[:,1],normal[:,1],out=np.full(len(S),np.inf),
                                                where=normal[:,1]<0))
    direct, transverse, support = nose_strain.strain_field(
        x,y,moments,xy[NOSE],normal[NOSE],n,H,U,np.array([.8]),1.)
    field.update(raw_normal_compression_s_inv=direct[:,0],raw_transverse_s_inv=transverse[:,0],
                 raw_minimum_donor_phi=support[:,0],slope_width_um=H*1e6/length[NOSE],
                 measured_tip_normal_angle_deg=tip_angle_deg)
    stencil = np.array([np.searchsorted(x,qx.min())-5,np.searchsorted(x,qx.max())+5,
                        np.searchsorted(y,qy.min())-5,np.searchsorted(y,qy.max())+5])
    return field,clearance,distance(box,NOSE),len(events),stencil


def flow_input(path):
    """Restore the five native meridian moments at each physical snapshot."""
    if path.is_dir():
        rec=read_json(path/"patch.json")
        n,r=rec["n"],rec["ratio"]
        nx,ny,nz=rec["shape"]
        b=rec["bounds"]
        cx=b[0]-.5+(np.arange(nx)+.5)/r
        y=(b[2]-.5+(np.arange(ny)+.5)/r-(n+1)/2)/n
        t=np.array([f["t_star"] for f in rec["frames"]])
        centre=np.array([f["centroid_lu"] for f in rec["frames"]])/n
        centre=np.unwrap(centre*np.pi/2)*2/np.pi
        centre+=4*round((3-centre[0])/4)
        moments=[]
        for i,f in enumerate(rec["frames"]):
            filename=path/f["file"]
            if sha(filename)!=f["sha256"]:
                raise ValueError("Refined native slice checksum differs")
            raw=np.fromfile(filename,dtype="<f8").reshape(nx,ny,4,4)
            mid=.5*(raw[:,:,1]+raw[:,:,2])
            ul=rec["actual_lattice_reference_speed"]
            moments.append(np.stack([mid[...,0],.5*(raw[:,:,0,0]+raw[:,:,3,0]), mid[...,1]/ul,mid[...,2]/ul,
                                     (raw[:,:,2,3]-raw[:,:,1,3])/ul],axis=-1))
        zmargin=min((n+1)/2-(b[4]-.5),(b[5]+.5)-(n+1)/2)*r-2
        x=cx[None,:]/n-centre[:,None]
        origin=sha(path/"patch.json")
        subdivisions=rec.get("observation_subdivisions",1)
    else:
        with np.load(path) as raw:
            if "parent_n" in raw:
                return {k:raw[k] for k in raw.files}
            n,r=int(raw["n"]),1
            native=read_json(kin.HERE/"reference"/f"kinematics_n{n}.json")
            if sha(path)!=native["compact_source_sha256"]:
                raise ValueError("Unmatched full-channel background")
            centre,t=raw["centroid_x_H"],raw["t_star"]
            x,y,moments=raw["x_H"],raw["y_H"],raw["moments"]
        origin=sha(path); zmargin=np.inf; subdivisions=1
    box=np.column_stack([x[:,0],x[:,-1],np.full(len(t),y[0]),np.full(len(t),y[-1])])
    return dict(parent_n=n,ratio=r,x_H=x,y_H=y,moments=np.asarray(moments),t_star=t,centroid_x_H=centre,
                box_H=box,min_z_clearance_cells=zmargin,native_identity=origin,source_run=path.name,
                observation_subdivisions=subdivisions)


def export_cap(path, destination, level=.5, compact_native=None, temporal_subdivision=1):
    src=flow_input(path)
    n,r=int(src["parent_n"]),int(src["ratio"])
    x,y,t,centre=src["x_H"],src["y_H"],src["t_star"],src["centroid_x_H"]
    available=int(src.get("observation_subdivisions",1))
    if temporal_subdivision < 1 or available % temporal_subdivision:
        raise ValueError("Requested frame spacing is absent from the native observations")
    frames=[cap_frame(xx,y,m,n*r,level,box) for xx,m,box in zip(x,src["moments"],src["box_H"],strict=True)]
    if compact_native is not None:
        # Keep unrounded native values and a four-cell halo for fresh contour
        # and gradient extraction. Record the actual patch extents separately.
        stencils=np.array([f[4] for f in frames])
        left=np.maximum(stencils[:,0],0)
        right=np.minimum(stencils[:,1],x.shape[1])
        width=int(np.max(right-left))
        columns=np.minimum(left,x.shape[1]-width)[:,None]+np.arange(width)
        rows=np.arange(len(x))[:,None]
        j=slice(max(0,stencils[:,2].min()),min(len(y),stencils[:,3].max()))
        retained=dict(src,x_H=x[rows,columns],y_H=y[j],moments=src["moments"][rows,columns][:,:,j])
        kin.save_arrays(compact_native,**retained)
    stride=available//temporal_subdivision
    frames,t,centre=frames[::stride],t[::stride],centre[::stride]
    fields={k:np.stack([frame[0][k] for frame in frames]) for k in frames[0][0]}
    time=t*H/U
    for i in range(len(time)):
        ids,weights=kin.derivative(time,i)
        ub=H*(weights@centre[ids])/U
        for component,axis in (("ut_U0","tangent_xy"),("un_U0","normal_xy")):
            fields[component][i]-=ub*fields[axis][i,:,0,None]
    for key in ("ut_U0","un_U0","duz_dz_H_U0"):
        fields[key]=fields[key].astype(np.float32)
    kin.save_arrays(destination,**fields,H_m=H,U0_m_s=U,n=n*r,parent_n=n,ratio=r,level=level,
                    age_s=(t-kin.WINDOW[0])*H/U,t_star=t,station_fraction=S/S[-1],eta_H=ETA,
                    native_identity=src["native_identity"],centroid_x_H=centre,source_run=src["source_run"],
                    min_xy_clearance_cells=min(f[1] for f in frames),
                    nose_xy_clearance_cells=min(f[2] for f in frames),
                    min_z_clearance_cells=src["min_z_clearance_cells"],recovered_donors=sum(f[3] for f in frames))


def area_time(tr):
    # Each gas edge is a straight chord with linearly moving endpoints
    # between carrier frames. Integrate its length over the reporting window.
    knots=np.r_[oxygen.T1,tr.times[(tr.times>oxygen.T1)&(tr.times<oxygen.T2)],oxygen.T2]
    gauss,weights=np.polynomial.legendre.leggauss(4)
    integral=np.zeros(len(tr.frames[0].xy)-1)
    for a,b in zip(knots,knots[1:]):
        for x,w in zip(gauss,weights):
            xy=tr.at((a+b)/2+x*(b-a)/2).xy
            integral+=.5*(b-a)*w*np.linalg.norm(np.diff(xy,axis=0),axis=1)
    return integral


def trajectory(path, dx, buffered_length, spacing, stride):
    # Trim the retained cap by physical arclength. Reuse the production input
    # adapter on the selected vertices with precisely the same velocity data.
    from tempfile import TemporaryDirectory
    with np.load(path) as src:
        s=src["s_H"][0]
        last=int(np.argmin(abs(s-buffered_length)))
        if abs(s[last]-buffered_length)>1e-10 or buffered_length<.20:
            raise ValueError("Use a retained physical end station beyond the nose measurement")
        fields={k:src[k][:,:last+1] for k in ("x_H","y_H","normal_xy","tangent_xy","s_H","wall_distance_H",
                 "curvature_z_H","ut_U0","un_U0","duz_dz_H_U0")}
        fields.update({k:src[k] for k in ("H_m","U0_m_s","eta_H","age_s")})
        fields["station_fraction"]=s[:last+1]/s[last]
    with TemporaryDirectory() as tmp:
        selected=Path(tmp)/"cap.npz"
        np.savez(selected,**fields)
        tr=oxygen.carrier_trajectory(selected,dx,ds_um=spacing,stride=stride)
    tr.has_bubble=False  # the native downstream endpoint is a cap cut, not the wall film
    return tr


def solve(path, dx=.1, end=.28, spacing=2., stride=1, fixed_taper_um=None):
    with np.load(path) as src:
        n=int(src["n"])
    tr=trajectory(path,dx,end,spacing,stride)
    areas=area_time(tr)
    cut=.2/end*len(areas)
    if abs(cut-round(cut))>1e-9:
        raise ValueError("The 80 µm nose must end at a scalar face")
    count=round(cut)
    taper=(H/n if fixed_taper_um is None else fixed_taper_um*1e-6)
    records={}
    for method in ("continuity","normal"):
        res=oxygen.do_case(tr,closure=method,taper=taper,surface=True)
        curve=res.pop("surface")
        check_budget(res)
        flux=curve["flux_m_s"]
        sheet=res["regions"]["sheet"]
        recovered=float(areas@flux)
        if abs(recovered/sheet["integrated_uptake_m2"]-1)>1e-7:
            raise ValueError("Surface-flux integration disagrees with the independent oxygen budget")
        mismatch=np.asarray(curve["raw_mismatch_rms_m_s"])[:count]
        records[method]=dict(nose_flux_mm_s=float(1000*(areas[:count]@flux[:count])/areas[:count].sum()),
            nose_raw_mismatch_rms_mm_s=float(1000*np.sqrt((areas[:count]@mismatch**2)/areas[:count].sum())),
            nose_uptake_per_span=recovered if count==len(areas) else float(areas[:count]@flux[:count]),
            integrated_sheet_relative_error=recovered/sheet["integrated_uptake_m2"]-1,
            concentration_bounds=res["concentration_bounds"],peak_inventory_error_scaled=res["peak_inventory_error_scaled"],
            gcl_error=res["peak_gcl_error_fraction_of_cell_volume"],steps=res["steps"])
    a,b=[records[k]["nose_flux_mm_s"] for k in ("continuity","normal")]
    return dict(dx_um=dx,arc_spacing_um=spacing,buffered_arc_H=end,frame_stride=stride,taper_um=taper*1e6,
                mean_nose_arclength_um=float(1e6*areas[:count].sum()/(oxygen.T2-oxygen.T1)),
                methods=records,gap_mm_s=b-a,gap_percent=100*(b/a-1))


def measure(path):
    with np.load(path) as src:
        n=int(src["n"]); parent=int(src["parent_n"])
        meta={k:float(src[k]) for k in ("min_xy_clearance_cells","nose_xy_clearance_cells","level")}
        z=float(src["min_z_clearance_cells"])
        meta["min_z_clearance_cells"]=z if np.isfinite(z) else None
        meta["native_identity"]=str(src["native_identity"])
        meta["relative_tip_H"]=src["x_H"][:,0].tolist()
        meta["max_tip_normal_angle_deg"]=float(np.max(np.abs(src["measured_tip_normal_angle_deg"])))
        weights=nose_strain.time_weights(src["age_s"],[oxygen.T1,oxygen.T2])
        for k in ("raw_normal_compression_s_inv","raw_transverse_s_inv","slope_width_um"):
            meta[k]=float(weights@np.trapezoid(src[k],S[NOSE],axis=1)/S[NOSE][-1])
        meta["raw_minimum_donor_phi"]=float(src["raw_minimum_donor_phi"][weights>0].min())
    return dict(n=n,parent_n=parent,cap_sha256=sha(path),**meta,
                baseline=solve(path),finer_oxygen=solve(path,dx=.05),shorter_cap=solve(path,end=.25),
                half_cadence=solve(path,stride=2),fixed_parent_taper=solve(path,fixed_taper_um=H*1e6/parent))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path,help="Native patch run or original compact parent input")
    p.add_argument("output",type=Path,help="Destination for compact cap.npz and oxygen.json")
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    dest=args.output/"cap.npz"
    export_cap(args.source,dest,compact_native=args.output/"native.npz" if args.source.is_dir() else None)
    result=measure(dest)
    write_json(args.output/"oxygen.json",result)
    print(f'N={result["n"]}:',result["baseline"],flush=True)
