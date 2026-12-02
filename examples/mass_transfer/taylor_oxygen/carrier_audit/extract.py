"""Extract nose-to-wall-film midplane profiles from native, periodic Taylor-bubble fields."""
import argparse
from pathlib import Path
import json

from contourpy import contour_generator
import numpy as np

from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
RUNS = ROOT / "results/mass_transfer/taylor_oxygen/runs"
H_UM = 400.
MAX_STATION_SPACING = .004
NORMAL_COORDINATES = np.linspace(0., .08, 81)


def load_carrier(directory, n, hash_record=None):
    """Return Eulerian fields in a centroid-centred, moving frame at the last instant."""
    velocity_scale = 8 * .045 / n
    history_file = directory / "hydro.csv"
    field_file = directory / "hydro.bin"
    digests = {"hydrodynamics_sha256": sha(field_file), "hydro_history_sha256": sha(history_file)}
    if hash_record and any(v != hash_record[k] for k, v in digests.items()):
        raise ValueError(f"Native carrier files differ from reference for N={n}")
    history = np.genfromtxt(history_file, names=True, delimiter=",")
    steps = history["step"]
    expected_steps = round(2*n/velocity_scale)
    if steps[-1] != expected_steps or np.any(np.diff(steps) <= 0):
        raise ValueError("Incomplete carrier trajectory")
    length = 4*n
    position = np.unwrap(history["centre_x"] * (2*np.pi/length)) * (length/(2*np.pi))
    def speed(lo, hi):
        mask = (steps >= lo*steps[-1]) & (steps <= hi*steps[-1])
        return np.polyfit(steps[mask], position[mask], 1)[0]
    ub = speed(.75, 1.)
    output = np.fromfile(field_file, dtype="<f8").reshape(length, n, n, 4)
    gas_volume = np.sum(1-output[..., 0])
    if not np.isclose(gas_volume, history["gas_volume"][-1], rtol=1e-10) or not np.isfinite(output).all():
        raise ValueError("Carrier file does not match final gas inventory")
    nearest = round(position[-1])
    field = np.roll(output, 2*n-nearest, axis=0)
    x = (np.arange(length)-2*n-(position[-1]-nearest))/n
    y = (np.arange(n)+.5)/n-.5
    field[..., 1] -= ub
    field[..., 1:] /= velocity_scale
    native = dict(**digests, source_directory=directory.name,
                  final_step=int(steps[-1]), late_speed_relative_change=float(abs(ub/speed(.5,.75)-1)),
                  ub_U0=float(ub/velocity_scale),
                  gas_volume_drift=float(np.max(np.abs(history["gas_volume"]/history["gas_volume"][0]-1))))
    return field, x, y, native


def interpolate(x, y, values, xq, yq, valid=None):
    """Bilinear interpolation, renormalized on liquid donors for velocity fields."""
    i = np.clip(np.searchsorted(x, xq)-1, 0, len(x)-2)
    j = np.clip(np.searchsorted(y, yq)-1, 0, len(y)-2)
    p = np.clip((xq-x[i])/(x[i+1]-x[i]), 0, 1)
    q = np.clip((yq-y[j])/(y[j+1]-y[j]), 0, 1)
    result = np.zeros((*i.shape, values.shape[-1]))
    weight = np.zeros(i.shape)
    for dx, dy, w in ((0,0,(1-p)*(1-q)), (0,1,(1-p)*q), (1,0,p*(1-q)), (1,1,p*q)):
        if valid is not None:
            w = w*valid[i+dx, j+dy]
        weight += w
        result += w[..., None]*values[i+dx, j+dy]
    if np.any(weight <= 1e-12):
        raise ValueError("Velocity query lacks a liquid interpolation donor")
    return result/weight[..., None]


def quadrant_contour(x, y, phase):
    """Trace the actual forward, lower quadrant of the midplane phi=1/2 contour."""
    xp = np.r_[0., x[x>0]]
    ym = np.r_[y[y<0], 0.]
    xx, yy = np.meshgrid(xp, ym, indexing="ij")
    cropped = interpolate(x, y, phase[..., None], xx, yy)[...,0]
    contours = contour_generator(x=xp, y=ym, z=cropped.T, line_type="Separate").lines(.5)
    if len(contours) != 1:
        raise ValueError("Expected one gas/liquid contour between the tip and wall film")
    points = contours[0]
    if abs(points[0,0]) < abs(points[-1,0]):
        points = points[::-1]
    if max(abs(points[0,1]), abs(points[-1,0])) > 1e-10:
        raise ValueError("Contour does not connect the tip to the bubble centre plane")
    path = np.r_[0., np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
    s = np.linspace(0.,path[-1],int(np.ceil(path[-1]/MAX_STATION_SPACING))+1)
    return s, np.interp(s,path,points[:,0]), np.interp(s,path,points[:,1])


def profiles(field, x, y, native):
    n = len(y)
    h = 1./n
    z0, z1 = n//2-1, n//2
    mid = (field[:,:,z0,:]+field[:,:,z1,:])*.5
    phase = mid[...,0]
    s, xi, yi = quadrant_contour(x, y, phase)
    gx, gy = np.gradient(phase,h,edge_order=2)
    # Second derivatives at liquid/gas grid vertices. The y index at the duct
    # wall has only one-sided neighbours; the phi=1/2 surface lies in the duct.
    gxx = (np.roll(phase,-1,0)-2*phase+np.roll(phase,1,0))/h**2
    gyy = np.empty_like(phase)
    gyy[:,1:-1] = (phase[:,:-2]-2*phase[:,1:-1]+phase[:,2:])/h**2
    gyy[:,0] = (2*phase[:,0]-5*phase[:,1]+4*phase[:,2]-phase[:,3])/h**2
    gyy[:,-1] = (2*phase[:,-1]-5*phase[:,-2]+4*phase[:,-3]-phase[:,-4])/h**2
    gxy = np.gradient(gx,h,axis=1,edge_order=2)
    gzz = (.5*(field[:,:,z0-1,0]+field[:,:,z1+1,0])-phase)/h**2
    derivatives = interpolate(x,y,np.stack([gx,gy,gxx,gxy,gyy,gzz],axis=-1),xi,yi)
    normal = derivatives[:,:2]
    magnitude = np.linalg.norm(normal,axis=1)
    normal = normal/magnitude[:,None]
    # The two centre planes are symmetry planes of this square-channel case.
    normal[0] = (1.,0.)
    tangent = np.stack([normal[:,1],-normal[:,0]],axis=1)
    tx, ty = tangent.T
    ks = (derivatives[:,2]*tx*tx+2*derivatives[:,3]*tx*ty+derivatives[:,4]*ty*ty)/magnitude
    kz = derivatives[:,5]/magnitude
    if np.any(normal[1:,1]>=0) or np.min(np.sum(np.diff(np.stack([xi,yi],axis=1),axis=0)*tangent[:-1], axis=1))<=0:
        raise ValueError("Meridian orientation or outward normal is inconsistent")
    wall_distance = np.full_like(s,np.inf)
    wall_distance[1:] = (-.5-yi[1:])/normal[1:,1]
    eta = NORMAL_COORDINATES
    feasible = eta[None,:] <= wall_distance[:,None] + 1e-13
    xq = xi[:,None]+eta*normal[:,0,None]
    yq = np.maximum(-.5, yi[:,None]+eta*normal[:,1,None])
    # duz/dz is formed on the two native z neighbours straddling z=0.
    # Wall velocities in the moving frame follow from no slip in the lab frame.
    uz_gradient = (field[:,:,z1,3]-field[:,:,z0,3])/h
    velocity = np.stack([mid[...,1],mid[...,2],uz_gradient],axis=-1)
    wall = np.tile([-native["ub_U0"],0.,0.],(len(x),1,1))
    donors = np.concatenate([wall, velocity, wall],axis=1)
    valid = np.pad(phase>.5, ((0,0),(1,1)),constant_values=True)
    q = interpolate(x,np.r_[-.5,y,.5],donors,xq[feasible],yq[feasible],valid)
    values = np.full((*xq.shape,3),np.nan)
    values[feasible] = q
    ut = values[:,:,0]*tx[:,None]+values[:,:,1]*ty[:,None]
    un = values[:,:,0]*normal[:,0,None]+values[:,:,1]*normal[:,1,None]
    # Actual centre count along the transverse ray at x=0 (a small interface
    # slope is allowed there because the carrier is being driven axially).
    central_phi = interpolate(x,y,phase[...,None],np.zeros(n),y)[:,0]
    liquid_nodes = int(np.count_nonzero((y<0)&(central_phi>.5)))
    data = dict(s_H=s,x_H=xi,y_H=yi,normal_xy=normal,tangent_xy=tangent,
                curvature_s_H=ks,curvature_z_H=kz,wall_distance_H=wall_distance,
                eta_H=eta,ut_U0=ut,un_U0=un,duz_dz_H_U0=values[:,:,2],
                ub_U0=native["ub_U0"],cells_across_H=n)
    diffuse_u = interpolate(x,np.r_[-.5,y,.5],donors,xi,yi)[:,:2]
    diffuse_surface = np.stack([(diffuse_u*tangent).sum(axis=1),(diffuse_u*normal).sum(axis=1)],axis=-1)
    return data, liquid_nodes, diffuse_surface


def summarize(n, data, nodes, diffuse_surface):
    # Common meridional stations for all grids, with a separate centre/film readout.
    eta = data["eta_H"]
    def at(array, arc, normal):
        centre = np.searchsorted(eta,normal)
        if not np.isclose(eta[centre],normal):
            raise ValueError("Audit index must match a normal sample")
        return float(np.interp(arc,data["s_H"],array[:,centre]))
    locations = {"nose":0., "shoulder":.25, "mid_body":data["s_H"][-1]}
    picked = {}
    for label, loc in locations.items():
        picked[label] = dict(s_H=float(loc),
                            curvature_s_H=float(np.interp(loc,data["s_H"],data["curvature_s_H"])),
                            curvature_z_H=float(np.interp(loc,data["s_H"],data["curvature_z_H"])),
                            ut_at_surface_U0=at(data["ut_U0"],loc,0),
                            ut_at_4um_U0=at(data["ut_U0"],loc,.01),
                            ut_at_12um_U0=at(data["ut_U0"],loc,.03),
                            raw_un_at_surface_U0=at(data["un_U0"],loc,0.),
                            ut_all_phase_interpolation_U0=float(np.interp(loc,data["s_H"],diffuse_surface[:,0])),
                            un_all_phase_interpolation_U0=float(np.interp(loc,data["s_H"],diffuse_surface[:,1])))
    return dict(n=n,tip_x_H=float(data["x_H"][0]),length_tip_to_body_H=float(data["s_H"][-1]),
                mid_body_vertical_gap_um=float((.5+data["y_H"][-1])*H_UM),
                mid_body_liquid_centres=nodes,dx_um=H_UM/n,
                meridian_station_count=len(data["s_H"]),station_observations=picked)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True,help="Directory to receive compact profiles and audit JSON.")
    parser.add_argument("--input",type=Path,help="Original run holding bubble_n{N}_g1_w4/hydro.bin and hydro.csv. Defaults to the tracked carriers.")
    parser.add_argument("--extra",type=Path,action="append",default=[],help="Direct hydro run directory with command.json, hydro.csv and hydro.bin.")
    args=parser.parse_args()
    baseline=json.loads((PARENT/"reference/summary.json").read_text())
    args.output.mkdir(parents=True,exist_ok=True)
    cases=[]
    expected_source=baseline["source_sha256"]["carrier.h"]
    if sha(PARENT/"openlb/carrier.h")!=expected_source:
        raise ValueError("The native carrier implementation differs from its retained reference")
    for record in baseline["bubble"]:
        if record["drive"]!=1:
            continue
        n=record["n"]
        width=record["width_cells"]
        folder=(args.input or RUNS/record["carrier_run"])/f"bubble_n{n}_g1_w{width:g}"
        source=json.loads((folder.parent/"summary.json").read_text())
        if source["source_sha256"]["carrier.h"]!=expected_source:
            raise ValueError("Hydrodynamic source differs from the original case")
        # Fresh runs can differ at the last bit across toolchains. A run
        # supplied explicitly is traced by its own raw hashes and parameters.
        if args.input:
            supplied=next(r for r in source["bubble"] if (r["n"],r["drive"],r["width_cells"])==(n,1,width))
            if supplied["native_args"]!=["hydro",n,1,round(2*n*n/.36),max(1,round(2*n*n/.36)//80),width]:
                raise ValueError("Carrier source differs from the baseline numerical settings")
            # The original development run predates raw digests in its own
            # summary. The published replay retains both hashes for that run.
            if "hydrodynamics_sha256" in supplied and "hydro_history_sha256" in supplied:
                record=supplied
        cases.append((n,width,folder,record,source["binary_sha256"]))
    for folder in args.extra:
        command=json.loads((folder/"command.json").read_text())
        mode,n,drive,steps,interval,width=command["native_args"]
        if (mode,drive,width)!=("hydro",1,4) or steps!=round(2*n*n/.36) or interval!=max(1,steps//80):
            raise ValueError("Unexpected numerical settings in additional snapshot")
        if command["model_sources"]["carrier.h"]!=baseline["source_sha256"]["carrier.h"]:
            raise ValueError("Native hydrodynamic model differs from original cases")
        cases.append((n,width,folder,None,command["binary_sha256"]))
    if len({(n,width) for n,width,_,_,_ in cases})!=len(cases):
        raise ValueError("Each carrier resolution and interface width must be unique")
    records=[]
    width_control=None
    for n,width,folder,record,binary_sha in sorted(cases):
        field,x,y,native=load_carrier(folder,n,record)
        data,nodes,diffuse_surface=profiles(field,x,y,native)
        suffix="" if width==4 else f"_w{width:g}"
        dest=args.output/f"meridian_n{n}{suffix}.npz"
        np.savez_compressed(dest,**data)
        entry=dict(**summarize(n,data,nodes,diffuse_surface),**native,interface_width_cells=width,
                   source_run=(folder.parent.name if record else folder.name),binary_sha256=binary_sha,
                   profile_file=dest.name,profile_sha256=sha(dest))
        if width==4:
            records.append(entry)
        else:
            width_control=entry
        print(f"N={n} W={width:g}: wall film {entry['mid_body_vertical_gap_um']:.4f} µm, {nodes} native liquid centres",flush=True)
    write_json(args.output/"audit.json",dict(width_um=H_UM,reference_speed_m_s=.5,
               physical_scale_type="Passive-scalar scenario on reduced-property hydrodynamics",
               carrier_header_sha256=expected_source,extraction_script_sha256=sha(Path(__file__)),
               baseline_source_record_sha256=sha(PARENT/"reference/summary.json"),
               profiles=records,interface_width_control=width_control))


if __name__=="__main__":
    main()
