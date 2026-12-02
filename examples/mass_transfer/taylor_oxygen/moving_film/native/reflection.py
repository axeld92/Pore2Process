"""Measure reflection parity, actual spanwise velocity and surface tilt in the lower-wall meridian."""
import argparse
import json
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ...carrier_audit.extract import interpolate, quadrant_contour
from ..kinematics import FRACTION, WINDOW, arc_weights, save_arrays

ETA = np.arange(31)*.001  # 0–12 µm for the 400 µm duct


def global_maxima(raw, frame, manifest):
    n = manifest["n"]
    velocity_scale = manifest["U0_m_s"]/manifest["lattice_reference_speed"]
    negative, positive = raw[:,:,:2], raw[:,:,3:1:-1]
    delta = positive-negative*np.array([1.,1.,1.,-1.])
    out = {}
    for label, values in (("absolute_phase_difference",np.abs(delta[...,0])),
                          ("velocity_difference_m_s",velocity_scale*np.linalg.norm(delta[...,1:],axis=-1))):
        i,j,k = np.unravel_index(np.argmax(values),values.shape)
        out[label] = dict(value=float(values[i,j,k]), step=frame["step"],t_star=frame["t_star"],
                          centroid_relative_x_H=float(((i-frame["centre_x_lattice"])/n+2)%4-2),
                          y_H=float((j+.5)/n-.5),abs_z_H=float((1.5-k)/n),
                          phase_minus=float(negative[i,j,k,0]),phase_plus=float(positive[i,j,k,0]))
    return out


def local_surface(raw, frame, m):
    n, h = m["n"], 1./m["n"]
    centre = frame["centre_x_lattice"]
    nearest = round(centre)
    offsets = np.arange(-int(np.ceil(.25*n)),int(np.ceil(1.5*n))+1)
    x = (offsets-(centre-nearest))/n
    y = (np.arange(n//2+max(4,int(np.ceil(.12*n))))+.5)/n-.5
    band = raw[(nearest+offsets)%(4*n),:len(y)]
    outer_m, inner_m, inner_p, outer_p = np.moveaxis(band,2,0)
    mid = .5*(inner_p+inner_m)
    phi = mid[...,0]
    s0,x0,y0 = quadrant_contour(x,y,phi)
    s = FRACTION*s0[-1]
    xi,yi = np.interp(s,s0,x0),np.interp(s,s0,y0)
    gx,gy = np.gradient(phi,h,edge_order=2)
    inner = inner_p[...,0]-inner_m[...,0]
    outer = outer_p[...,0]-outer_m[...,0]
    # Both centred derivatives are at z=0. Using all four planes removes the
    # leading h² truncation term of the two-plane slope.
    gradients = np.stack([gx,gy,inner/h,(27*inner-outer)/(24*h),inner,outer],axis=-1)
    at = interpolate(x,y,gradients,xi,yi)
    gxy = np.linalg.norm(at[:,:2],axis=1)
    if np.min(gxy)<1e-6:
        raise ValueError("Indeterminate midplane phase gradient on the front meridian")
    beta, beta4 = at[:,2]/gxy,at[:,3]/gxy
    normal = at[:,:2]/gxy[:,None]
    normal[0] = (1.,0.)
    nz = beta/np.hypot(1.,beta)
    nz4 = beta4/np.hypot(1.,beta4)
    xq = xi[:,None]+ETA*normal[:,0,None]
    yq = yi[:,None]+ETA*normal[:,1,None]
    if np.min(yq)<-.5:
        raise ValueError("The 12 µm oxygen ribbon meets the solid wall")
    speed_scale = m["U0_m_s"]/m["lattice_reference_speed"]
    parity = inner_p[...,1:]-inner_m[...,1:]*np.array([1.,1.,-1.])
    sampled_parity = interpolate(x,y,parity,xi,yi)*speed_scale
    uz_nodes = np.pad(mid[...,3:4]*speed_scale,((0,0),(1,0),(0,0)),constant_values=0.)
    liquid = np.pad(phi>.5,((0,0),(1,0)),constant_values=True)
    y_wall = np.r_[-.5,y]
    one_phase = interpolate(x,y_wall,uz_nodes,xq,yq,liquid)[...,0]
    all_phase = interpolate(x,y_wall,uz_nodes,xq,yq)[...,0]
    return dict(s_H=s,x_H=xi,y_H=yi,beta=beta,beta_four_planes=beta4,normal_z=nz,
                normal_z_four_planes=nz4,normal_axial_transverse_scale=1/np.hypot(1.,beta),
                phase_difference_inner=at[:,4],phase_difference_outer=at[:,5],
                velocity_reflection_inner_m_s=np.linalg.norm(sampled_parity,axis=1),
                uz_liquid_m_s=one_phase,uz_all_donors_m_s=all_phase)


def clip_exposure(t, array):
    """Linearly interpolate station data only to the two exact exposure endpoints."""
    def at(target):
        j = np.searchsorted(t,target,side="right")
        f = (target-t[j-1])/(t[j]-t[j-1])
        return (1-f)*array[j-1]+f*array[j]
    lo,hi = WINDOW
    return np.stack([at(lo),*array[(t>lo)&(t<hi)],at(hi)])


def stats(field, weights, t):
    w = weights/weights.sum(axis=1,keepdims=True)
    avg = lambda x: float(np.trapezoid(np.sum(w*x,axis=1),t)/(t[-1]-t[0]))
    return dict(mean=avg(field),rms=np.sqrt(avg(field**2)).item(),
                max_abs=float(np.max(np.abs(field[weights>0]))))


def regions(data):
    tt=data["t_star"]
    t=np.r_[WINDOW[0],tt[(tt>WINDOW[0])&(tt<WINDOW[1])],WINDOW[1]]
    s,x=(clip_exposure(tt,data[key]) for key in ("s_H","x_H"))
    beta,beta4,nz,nz4=(data[key] for key in ("beta","beta_four_planes","normal_z","normal_z_four_planes"))
    uz=data["uz_liquid_m_s"]
    uz2=data["uz_all_donors_m_s"]
    # With beta = phi_z/|grad_xy phi| the plane-normal advection correction
    # for a concentration represented in the planar distance coordinate is beta*u_z.
    projection=uz*nz[...,None]
    advection=uz*beta[...,None]
    measures = dict(beta=beta,normal_z=nz,normal_z_four_planes=nz4,angle_degrees=np.degrees(np.arctan(beta)),
                    four_plane_minus_two_plane_beta=beta4-beta,
                    three_dimensional_to_planar_area_ratio_minus_one=beta**2/(1+np.hypot(1.,beta)),
                    phase_difference_inner=data["phase_difference_inner"],
                    phase_difference_outer=data["phase_difference_outer"],
                    velocity_reflection_inner_m_s=data["velocity_reflection_inner_m_s"],
                    uz_surface_liquid_m_s=uz[...,0],uz_surface_all_donors_m_s=uz2[...,0],
                    uz_nz_surface_liquid_m_s=projection[...,0], uz_nz_surface_all_donors_m_s=uz2[...,0]*nz,
                    beta_uz_surface_liquid_m_s=advection[...,0],
                    max_abs_beta_uz_in_12um_ribbon_m_s=np.max(np.abs(advection),axis=-1),
                    max_abs_uz_in_12um_ribbon_m_s=np.max(np.abs(uz),axis=-1))
    answer={}
    for region in ("nose","wall_film"):
        weights=np.array([arc_weights(ss,xx,region) for ss,xx in zip(s,x)])
        answer[region]={k:stats(clip_exposure(tt,v),weights,t) for k,v in measures.items()}
    return answer


def measure(folder, station_output=None):
    manifest=read_json(folder/"series.json")
    n=manifest["n"]
    frames=manifest["frames"]
    t=np.array([f["t_star"] for f in frames])
    if not (t[0]<WINDOW[0]<WINDOW[1]<t[-1] and np.all(np.diff(t)>0)):
        raise ValueError("Native records must bracket the exposure in time")
    if sha(folder/"hydro.csv")!=manifest["history_sha256"]:
        raise ValueError("Carrier history no longer matches its native series")
    local,global_rows=[],[]
    for frame in frames:
        path=folder/frame["filename"]
        if sha(path)!=frame["sha256"]:
            raise ValueError("Native slice changed")
        raw=np.memmap(path,dtype="<f8",mode="r",shape=(4*n,n,4,4))
        local.append(local_surface(raw,frame,manifest))
        global_rows.append(global_maxima(raw,frame,manifest))
    merged={key:np.stack([d[key] for d in local]) for key in local[0]}
    merged.update(n=n,t_star=t,time_s=np.array([f["t_s"] for f in frames]),
                  H_m=manifest["H_m"],U0_m_s=manifest["U0_m_s"],station_fraction=FRACTION,eta_H=ETA,
                  native_series_sha256=sha(folder/"series.json"))
    if station_output:
        station_output.parent.mkdir(parents=True,exist_ok=True)
        save_arrays(station_output,**merged)
    def maxima(selected):
        return {key:max([global_rows[i][key] for i in selected],key=lambda entry:entry["value"])
                for key in global_rows[0]}
    return dict(n=n,source_run=folder.name,native_series_sha256=str(merged["native_series_sha256"]),
                dose_window_t_star=list(WINDOW),level=.5,grid_centres_to_symmetry_plane=[.5,1.5],
                all_frame_global_maxima=maxima(range(len(t))),
                global_maxima_on_frames_inside_exposure=maxima(np.nonzero((t>=WINDOW[0])&(t<=WINDOW[1]))[0]),
                surface_dose_regions=regions(merged))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    p.add_argument("--summary",type=Path,required=True)
    p.add_argument("--stations",type=Path,help="Optional per-frame, per-station fields and 0–12 µm profiles")
    a=p.parse_args()
    out=measure(a.run,a.stations)
    write_json(a.summary,out)
    print(json.dumps({region:{key:metrics[key]["max_abs"] for key in
          ("angle_degrees","uz_surface_liquid_m_s","uz_nz_surface_liquid_m_s")}
          for region,metrics in out["surface_dose_regions"].items()},indent=2))


if __name__=="__main__":
    main()
