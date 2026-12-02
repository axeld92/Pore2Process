"""Track the gas–liquid contour in laboratory and centroid-aligned time slices."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from pore2process_demo.paths import ROOT
from ..carrier_audit.extract import interpolate, quadrant_contour

HERE = Path(__file__).resolve().parent
FRACTION = np.linspace(0, 1, 257)
ETA = np.arange(81)*.001
WINDOW = (1.875, 2.125)
RESULTS = ROOT/"results/mass_transfer/taylor_oxygen/moving_film/kinematics"


def save_arrays(destination, **arrays):
    """Publish complete archives for downstream readers watching a running study."""
    with TemporaryDirectory(dir=destination.parent) as folder:
        staging=Path(folder)/destination.name
        np.savez_compressed(staging,**arrays)
        staging.replace(destination)


def collect(directory, output):
    """Retain the five central-plane moments needed to repeat the analysis.

    The crop includes both sides of the front interface plus a lower-wall and
    upper-symmetry-plane margin. The central pair and outer pair of z planes
    are used directly, and the original binary snapshot hashes are retained.
    """
    path = directory/"series.json"
    data = read_json(path)
    n, frames = data["n"], data["frames"]
    if (n%2 or len(frames)<5 or data["shape"] != [4*n,n,4,4] or
            data["components"]!=["phi","u_x_lu","u_y_lu","u_z_lu"] or data["dtype"]!="<f8" or
            not np.allclose(data["z_positions_H"],np.array([-1.5,-.5,.5,1.5])/n)):
        raise ValueError("Expected four native z planes with phase and lab velocities on an even grid")
    steps=np.array([f["step"] for f in frames])
    times=np.array([f["t_s"] for f in frames])
    stars=np.array([f["t_star"] for f in frames])
    if (np.any(np.diff(steps)<=0) or not np.allclose(steps*data["native_dt_s"],times,rtol=1e-12,atol=0)
            or not np.allclose(stars*data["H_m"]/data["U0_m_s"],times,rtol=1e-12,atol=0)
            or sha(directory/"hydro.csv")!=data["history_sha256"]):
        raise ValueError("Native times or gas/centroid history differ from the trajectory manifest")
    raw_centres = np.array([f["centre_x_lattice"] for f in frames])
    period = 4*n
    centres = np.unwrap(2*np.pi*raw_centres/period)*period/(2*np.pi)
    centres += np.mod(centres[0],period)-centres[0]
    near = np.rint(centres).astype(int)
    x_offsets = np.arange(-int(np.ceil(.25*n)), int(np.ceil(1.5*n))+1)
    y = (np.arange(n//2+max(4,int(np.ceil(.12*n))))+.5)/n-.5
    moments=[]
    for i,frame in enumerate(frames):
        f = directory/frame["filename"]
        if sha(f) != frame["sha256"]:
            raise ValueError("Native source hash differs for "+str(f))
        raw=np.memmap(f, dtype="<f8", mode="r",shape=(4*n,n,4,4))
        band=raw[(near[i]+x_offsets)%period,:len(y)]
        mid=.5*(band[:,:,1]+band[:,:,2])
        moment=np.stack([mid[:,:,0], .5*(band[:,:,0,0]+band[:,:,3,0]),
                         mid[:,:,1]/data["lattice_reference_speed"],
                         mid[:,:,2]/data["lattice_reference_speed"],
                         (band[:,:,2,3]-band[:,:,1,3])/data["lattice_reference_speed"]],axis=-1)
        if not np.isfinite(moment).all():
            raise ValueError("Nonfinite native meridian input")
        moments.append(moment)
    history=np.genfromtxt(directory/"hydro.csv",names=True,delimiter=",")
    dest=output/f"kinematic_input_n{n}.npz"
    save_arrays(dest, n=n, H_m=data["H_m"], U0_m_s=data["U0_m_s"],
                        time_s=times, t_star=stars, steps=steps, x_H=(x_offsets[None,:]-(centres-near)[:,None])/n,
                        y_H=y, centroid_x_H=centres/n,
                        moments=np.stack(moments), gas_volume=[f["gas_volume"] for f in frames],
                        initial_gas_volume=history["gas_volume"][0],
                        maximum_gas_drift_from_initial=float(np.max(np.abs(history["gas_volume"]/history["gas_volume"][0]-1))),
                        source_run=directory.name, series_sha256=sha(path), history_sha256=sha(directory/"hydro.csv"),
                        snapshot_sha256=[f["sha256"] for f in frames], native_binary_sha256=data["binary_sha256"])
    return dest


def liquid_velocity(x, y, phase, values, liquid, points, normals, eta, inside, xquery, yquery, level, recoveries):
    """Repair an unsupported polygon sample against the same bilinear phase field."""
    velocity_y = np.r_[-.5, y]
    xq, yq = xquery[inside], np.maximum(-.5,yquery[inside])
    marker = liquid[...,None]
    weight = interpolate(x,velocity_y,marker,xq,yq)[:,0]
    missing = np.flatnonzero(weight<=1e-12)
    if len(missing):
        stations, radii = np.nonzero(inside)
        station, radial = stations[missing], radii[missing]
        old = points[station]
        ray = normals[station]
        shift = normal_distances(x,y,phase,old,ray,level)
        corrected = old + (shift+eta[radial])[:,None]*ray
        support = interpolate(x,velocity_y,marker,corrected[:,0],corrected[:,1])[:,0]
        # At an exactly on-level grid vertex the strict liquid-side limit can
        # require a tiny outward displacement before a liquid weight is positive.
        on_vertex = (support<=1e-12)&(eta[radial]==0)
        shift[on_vertex] += 1e-8*(y[1]-y[0])
        corrected = old + (shift+eta[radial])[:,None]*ray
        support = interpolate(x,velocity_y,marker,corrected[:,0],corrected[:,1])[:,0]
        if np.any(support<=1e-12) or np.any(corrected[:,1]<-.5):
            raise ValueError("The corrected normal query has no liquid-side support within the wall")
        if recoveries is not None:
            before = interpolate(x,y,phase[...,None],xq[missing],yq[missing])[:,0]
            after = interpolate(x,y,phase[...,None],corrected[:,0],corrected[:,1])[:,0]
            recoveries.extend(zip(station,eta[radial],shift,before,after,support))
        xq[missing], yq[missing] = corrected.T
    return interpolate(x,velocity_y,values,xq,yq,liquid)


def on_surface(x,y,moments,n,level,fraction=FRACTION,eta=ETA,recoveries=None):
    """Extract a meridian and the lab-frame liquid velocity on its outward normals."""
    phi=moments[...,0]
    s0,x0,y0=quadrant_contour(x,y,phi+.5-level)
    s=fraction*s0[-1]
    xi,yi=np.interp(s,s0,x0),np.interp(s,s0,y0)
    h=1/n
    gx,gy=np.gradient(phi,h,edge_order=2)
    gxx=np.gradient(gx,h,axis=0,edge_order=2)
    gyy=np.gradient(gy,h,axis=1,edge_order=2)
    # Second derivative at each interior point using the nearest three nodes,
    # also used in the frozen-interface extraction; one-sided at the wall.
    gxx[1:-1]=(phi[:-2]-2*phi[1:-1]+phi[2:])/h**2
    gyy[:,1:-1]=(phi[:,:-2]-2*phi[:,1:-1]+phi[:,2:])/h**2
    gyy[:,0]=(2*phi[:,0]-5*phi[:,1]+4*phi[:,2]-phi[:,3])/h**2
    gxy=np.gradient(gx,h,axis=1,edge_order=2)
    # z=±h/2 straddle the midplane; the outer pair is at ±3h/2.
    gzz=(moments[...,1]-phi)/h**2
    d=interpolate(x,y,np.stack([gx,gy,gxx,gxy,gyy,gzz],axis=-1),xi,yi)
    magnitude=np.linalg.norm(d[:,:2],axis=1)
    if np.any(magnitude<1e-6):
        raise ValueError("Ill-defined contour normal")
    normal=d[:,:2]/magnitude[:,None]
    normal[0]=(1.,0.)
    tangent=np.stack([normal[:,1],-normal[:,0]],axis=-1)
    if np.any(normal[1:,1]>=0) or np.any(np.sum(np.diff(np.stack([xi,yi],axis=1),axis=0)*tangent[:-1],axis=1)<=0):
        raise ValueError("Wrong meridian orientation")
    ks=(d[:,2]*tangent[:,0]**2+2*d[:,3]*tangent[:,0]*tangent[:,1]+d[:,4]*tangent[:,1]**2)/magnitude
    kz=d[:,5]/magnitude
    wall=np.full_like(s,np.inf)
    wall[1:]=(-.5-yi[1:])/normal[1:,1]
    xq=xi[:,None]+eta*normal[:,0,None]
    yq=yi[:,None]+eta*normal[:,1,None]
    inside=eta[None,:]<=wall[:,None]+1e-12
    data=dict(s_H=s,x_H=xi,y_H=yi,normal_xy=normal,tangent_xy=tangent,curvature_s_H=ks,
              curvature_z_H=kz,wall_distance_H=wall)
    donors=np.concatenate([np.zeros((len(x),1,3)),moments[...,2:]],axis=1)
    donors[...,2]/=h
    liquid=np.pad(phi>level,((0,0),(1,0)),constant_values=True)
    # The liquid donor stencil and unmasked diffuse-interface interpolation
    # are separate extractions from the same physical velocity field.
    for prefix,valid in (("",liquid),("_all",None)):
        values=np.full((*xq.shape,3),np.nan)
        if valid is None:
            values[inside]=interpolate(x,np.r_[-.5,y],donors,xq[inside],np.maximum(-.5,yq[inside]))
        else:
            values[inside]=liquid_velocity(x,y,phi,donors,valid,np.column_stack((xi,yi)),normal,
                                           eta,inside,xq,yq,level,recoveries)
        data["ut"+prefix+"_U0"]=np.einsum("snk,sk->sn",values[...,:2],tangent)
        data["un"+prefix+"_U0"]=np.einsum("snk,sk->sn",values[...,:2],normal)
        data["duz"+prefix+"_dz_H_U0"]=values[:,:,2]
    center_phi=interpolate(x,y,phi[...,None],np.zeros_like(y),y)[:,0]
    data["mid_body_liquid_centres"]=int(np.sum((y<0)&(center_phi>level)))
    return data


def normal_distances(x,y,phi,points,normals,level):
    """Displacement along specified outward rays to a neighboring level contour, in H."""
    origins=points
    def value(offset):
        q=origins+offset[:,None]*normals
        return interpolate(x,y,phi[...,None],q[:,0],q[:,1])[:,0]-level
    zero=np.zeros(len(points))
    f0=value(zero)
    increment=np.where(f0<=0,1.,-1.)*min(np.diff(x).min(),np.diff(y).min())/8
    far=increment
    found=(f0==0)
    for _ in range(12):
        crossed=found | (value(far)*f0<=0)
        if np.all(crossed):
            break
        far=np.where(crossed,far,2*far)
        found=crossed
    else:
        raise ValueError("A neighboring contour failed to bracket on the reference normal")
    lo,hi=np.minimum(0,far),np.maximum(0,far)
    for _ in range(38):
        mid=(lo+hi)/2
        below=value(mid)<=0
        lo=np.where(below,mid,lo)
        hi=np.where(below,hi,mid)
    answer=np.where(f0==0,0.,.5*(lo+hi))
    hit=origins+answer[:,None]*normals
    if (np.any(np.abs(answer)>.20) or hit[:,0].min()<x[0] or hit[:,0].max()>x[-1]
            or hit[:,1].min()<y[0] or hit[:,1].max()>y[-1]):
        raise ValueError("Normal-ray root outside the observed native window")
    return answer


def derivative(times,i,stride=1):
    """Three-point quadratic derivative at i, including unequal rounded sample times."""
    if i>=stride and i+stride<len(times):
        index=[i-stride,i,i+stride]
    elif i+2*stride < len(times):
        index=[i,i+stride,i+2*stride]
    elif i>=2*stride:
        index=[i-2*stride,i-stride,i]
    else:  # Five frames and stride two leave only one three-point coarse grid.
        index=[0,stride,2*stride]
    dt=times[index]-times[i]
    scale=np.max(abs(dt))
    coordinate=dt/scale
    weights=np.linalg.solve(np.stack([np.ones(3),coordinate,coordinate**2]),[0.,1/scale,0.])
    return np.asarray(index),weights


def track(times,x,y,phase,centroid,points,normals,level,width,indices=None):
    """Measure the normal rate from contour crossings, independent of the liquid velocity."""
    nt=len(times)
    if nt<5 or np.any(np.diff(times)<=0):
        raise ValueError("At least five successive timestamps are required")
    speed={key:[] for key in ("normal_speed_lab_m_s","normal_speed_frame_rays_m_s",
          "normal_speed_lab_wide_m_s","normal_speed_frame_rays_wide_m_s","centroid_velocity_m_s",
          "matched_station_normal_lab_m_s","normal_speed_frame_m_s")}
    for i in range(nt) if indices is None else indices:
        cache={}
        for stride,stem in ((1,""),(2,"_wide")):
            ix,weights=derivative(times,i,stride)
            for frame,label in ((False,"normal_speed_lab"),(True,"normal_speed_frame_rays")):
                distance=[]
                for j in ix:
                    if (j,frame) not in cache:
                        at=points[i].copy()
                        if not frame:
                            at[:,0]+=centroid[i]-centroid[j]
                        cache[j,frame]=normal_distances(x[j],y,phase[j],at,normals[i],level)
                    distance.append(cache[j,frame])
                speed[label+stem+"_m_s"].append(width*np.dot(weights,distance))
        ix,weights=derivative(times,i)
        ub=width*float(weights@centroid[ix])
        speed["centroid_velocity_m_s"].append(ub)
        station_velocity=width*np.tensordot(weights,points[ix],axes=(0,0))
        station_velocity[:,0]+=ub
        speed["matched_station_normal_lab_m_s"].append(np.sum(station_velocity*normals[i],axis=1))
        speed["normal_speed_frame_m_s"].append(speed["normal_speed_lab_m_s"][-1]-ub*normals[i,:,0])
    return {key:np.asarray(value) for key,value in speed.items()}


def kinematics(source,level,out):
    with np.load(source) as raw:
        n=int(raw["n"])
        H,U0=float(raw["H_m"]),float(raw["U0_m_s"])
        times,x,y,mid,centroid=(raw[key] for key in ("time_s","x_H","y_H","moments","centroid_x_H"))
        frames, recovered = [], []
        for i,(xx,m) in enumerate(zip(x,mid)):
            events=[]
            frames.append(on_surface(xx,y,m,n,level,recoveries=events))
            recovered.extend((i,*event) for event in events)
        data={key:np.stack([f[key] for f in frames]) for key in frames[0]}
        points=np.stack([data["x_H"],data["y_H"]],axis=-1)
        data.update(track(times,x,y,mid[...,0],centroid,points,data["normal_xy"],level,H))
        ub=data["centroid_velocity_m_s"][:,None,None]/U0
        for suffix in ("","_all"):
            data["ut"+suffix+"_U0"]-=ub*data["tangent_xy"][:,:,0,None]
            data["un"+suffix+"_U0"]-=ub*data["normal_xy"][:,:,0,None]
        data.update(n=n, H_m=H,U0_m_s=U0, level=level, time_s=times,t_star=raw["t_star"],
                    age_s=times-WINDOW[0]*H/U0,centroid_x_H=centroid,steps=raw["steps"],
                    station_fraction=FRACTION,eta_H=ETA,gas_volume=raw["gas_volume"],
                    initial_gas_volume=raw["initial_gas_volume"],maximum_gas_drift_from_initial=raw["maximum_gas_drift_from_initial"],
                    compact_source_sha256=sha(source),series_sha256=raw["series_sha256"],
                    source_run=raw["source_run"])
        if recovered:
            data["liquid_donor_recovery"]=np.array(recovered)
    # A separate compact source retains double precision. Single precision here
    # is limited to interpolated velocities for the local oxygen calculation.
    for k in ("ut_U0","un_U0","duz_dz_H_U0","ut_all_U0","un_all_U0","duz_all_dz_H_U0"):
        data[k]=data[k].astype(np.float32)
    digits=np.format_float_positional(level,trim="-").partition(".")[2].ljust(2,"0")
    suffix="" if level==.5 else f"_phi{digits}"
    dst=out/f"kinematics_n{n}{suffix}.npz"
    save_arrays(dst,**data)
    return dst


def arc_weights(s,x,region):
    boundary=np.r_[s[0],.5*(s[:-1]+s[1:]),s[-1]]
    if region=="nose":
        ends=(0.,.20)
    elif region=="wall_film":
        ends=np.interp([.30,.10],x[::-1],s[::-1])
    else:
        ends=(s[0],s[-1])
    return np.maximum(0,np.minimum(boundary[1:],ends[1])-np.maximum(boundary[:-1],ends[0]))


def mean_time(times,values,window=WINDOW):
    lo,hi=window
    if times[0]>lo or times[-1]<hi:
        raise ValueError("The recorded frames do not span the physical measurement interval")
    knots=np.r_[lo,times[(times>lo)&(times<hi)],hi]
    return float(np.trapezoid(np.interp(knots,times,values),knots)/(hi-lo))


def summarize(path):
    with np.load(path) as k:
        t=k["t_star"]
        ub=k["centroid_velocity_m_s"]
        v=k["normal_speed_frame_m_s"]
        obs={}
        for region in ("nose","wall_film","meridian"):
            w=np.array([arc_weights(s,x,region) for s,x in zip(k["s_H"],k["x_H"])])
            w/=w.sum(axis=1,keepdims=True)
            def stats(values,wide=False):
                a=np.sum(values*w,axis=1)
                b=np.sum(values**2*w,axis=1)
                # Wide and narrow symmetric differences have common support only
                # on indices 2 .. nt-3. Endpoints of the oxygen exposure otherwise
                # require a one-sided wider stencil, which is reported separately.
                if wide:
                    sl=slice(2,-2)
                    tt=t[sl]; window=(float(tt[0]),float(tt[-1]))
                else:
                    sl=slice(None)
                    tt=t;window=WINDOW
                return dict(mean_m_s=mean_time(tt,a[sl],window),rms_m_s=float(np.sqrt(mean_time(tt,b[sl],window))))
            obs[region]=dict(interface_lab=stats(k["normal_speed_lab_m_s"]),
                         interface_frame=stats(v), liquid_minus_interface=stats(k["un_U0"][:,:,0]*float(k["U0_m_s"])-v),
                         diffuse_minus_interface=stats(k["un_all_U0"][:,:,0]*float(k["U0_m_s"])-v),
                         galilean_consistency=stats(k["normal_speed_frame_rays_m_s"]-v),
                         adjacent_vs_wide_lab=stats(k["normal_speed_lab_m_s"]-k["normal_speed_lab_wide_m_s"],True),
                         adjacent_vs_wide_frame_rays=stats(k["normal_speed_frame_rays_m_s"]-k["normal_speed_frame_rays_wide_m_s"],True),
                         matched_stations_minus_normal_rays=stats(k["matched_station_normal_lab_m_s"]-k["normal_speed_lab_m_s"]))
        active=slice(np.searchsorted(t,WINDOW[0],side="right")-1,np.searchsorted(t,WINDOW[1])+1)
        gaps=(k["y_H"][:,-1]+.5)*float(k["H_m"])*1e6
        knots=np.r_[WINDOW[0],t[(t>WINDOW[0])&(t<WINDOW[1])],WINDOW[1]]
        exposure_gaps=np.interp(knots,t,gaps)
        vol=k["gas_volume"]
        start_volume,end_volume=np.interp(WINDOW,t,vol)
        recoveries=[]
        for i,j,eta,delta,before,after,weight in k.get("liquid_donor_recovery",[]):
            i,j=int(i),int(j)
            recoveries.append(dict(frame=i,step=int(k["steps"][i]),station=j,time_star=float(t[i]),
                                   s_H=float(k["s_H"][i,j]),normal_offset_um=eta*float(k["H_m"])*1e6,
                                   query_adjustment_um=delta*float(k["H_m"])*1e6,
                                   original_liquid_fraction=before,corrected_liquid_fraction=after,
                                   corrected_liquid_donor_weight=weight))
        return dict(n=int(k["n"]),level=float(k["level"]),file=path.name,sha256=sha(path),
                    source_run=str(k["source_run"]),compact_source_sha256=str(k["compact_source_sha256"]),
                    series_sha256=str(k["series_sha256"]),extraction_sha256=sha(Path(__file__)),
                    native_contour_helper_sha256=sha(HERE.parent/"carrier_audit/extract.py"),
                    time_star_range=[float(t[0]),float(t[-1])],
                    number_of_frames=len(t),number_of_stations=k["s_H"].shape[1],
                    centered_wide_comparison_time_star=[float(t[2]),float(t[-3])],
                    centroid_speed_mean_m_s=mean_time(t,ub),native_dx_um=float(k["H_m"])*1e6/int(k["n"]),
                    mid_body_gap_mean_um=mean_time(t,gaps),
                    mid_body_gap_range_um=[float(exposure_gaps.min()),float(exposure_gaps.max())],
                    mid_body_liquid_centres_range=[int(k["mid_body_liquid_centres"][active].min()),int(k["mid_body_liquid_centres"][active].max())],
                    gas_drift_from_initial=float(k["maximum_gas_drift_from_initial"]),
                    gas_volume_relative_change_over_exposure=float(end_volume/start_volume-1),
                    gas_volume_relative_range_over_observations=float((vol.max()-vol.min())/vol.mean()),
                    liquid_donor_recovery_events=recoveries,regions=obs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path,nargs="+", help="Native completed run folders or retained kinematic_input_n*.npz files")
    parser.add_argument("--output",type=Path,default=RESULTS,help="Directory for reproducible full meridian profiles")
    parser.add_argument("--records",type=Path,help="Directory for the compact source and JSON records; defaults to --output")
    parser.add_argument("--levels",type=float,nargs="+",default=[.5])
    args=parser.parse_args()
    if not all(.35<=q<=.65 for q in args.levels) or len(set(args.levels))!=len(args.levels):
        raise ValueError("Provide distinct interfacial levels in [0.35,0.65]")
    args.output.mkdir(parents=True,exist_ok=True)
    records=args.records or args.output
    records.mkdir(parents=True,exist_ok=True)
    for source in args.input:
        raw=collect(source,records) if source.is_dir() else source
        for level in args.levels:
            result=kinematics(raw,level,args.output)
            entry=summarize(result)
            write_json(records/result.with_suffix(".json").name,entry)
            print(result, entry["regions"]["nose"],flush=True)


if __name__=="__main__":
    main()
