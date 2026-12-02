"""Run one N40 W=2.5 terminal check to match the interface width of the N64 W=4 carrier."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
from time import perf_counter
from uuid import uuid4

import numpy as np

from pore2process_demo.io import sha, write_json
from ...run import BINARY as FROZEN_BINARY, BUILD_RECORD
from ...carrier_audit.extract import PARENT, load_carrier, profiles, summarize
from ..carrier import RUNS
from ..wall import X_OVER_H, velocity_diagnostics

N, W = 40, 2.5


def run(folder):
    build = json.loads(BUILD_RECORD.read_text())
    if sha(FROZEN_BINARY)!=build["binary_sha256"] or build["source_sha256"]["carrier.h"]!=sha(PARENT/"openlb/carrier.h"):
        raise ValueError("Rebuild the original frozen-flow case before running the width check")
    steps = round(2*N*N/.36)
    args = ["hydro",N,1,steps,max(1,steps//80),W]
    folder.mkdir(parents=True,exist_ok=False)
    write_json(folder/"command.json",dict(native_args=args,binary_sha256=build["binary_sha256"],
               model_sources=build["source_sha256"],nominal_width_um=W*400/N,thread_count=1))
    print(folder,flush=True)
    started=perf_counter()
    with (folder/"native.log").open("w") as log:
        subprocess.run([str(FROZEN_BINARY),*map(str,args)],cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True)
    print(f"Terminal N40 W=2.5 carrier completed in {perf_counter()-started:.2f} s",flush=True)


def check(folder):
    command=json.loads((folder/"command.json").read_text())
    if command["native_args"]!=["hydro",40,1,8889,111,2.5] or command["model_sources"]["carrier.h"]!=sha(PARENT/"openlb/carrier.h"):
        raise ValueError("Width-control protocol differs")
    field,x,y,flow=load_carrier(folder,N)
    contour,nodes,diffuse=profiles(field,x,y,flow)
    observe=summarize(N,contour,nodes,diffuse)
    if flow["gas_volume_drift"]>.01 or flow["late_speed_relative_change"]>.05:
        raise ValueError("N40 W=2.5 hydrodynamic stationarity or volume check failed")
    mid = .5*(field[:,:N//2,N//2-1,:]+field[:,:N//2,N//2,:])
    x_right = np.searchsorted(x, X_OVER_H, side="right")
    alpha = ((X_OVER_H-x[x_right-1])/(x[x_right]-x[x_right-1]))[:,None,None]
    selected = (1.-alpha)*mid[x_right-1]+alpha*mid[x_right]
    wall_distance = (y[:N//2]+.5)*400e-6
    liquid = selected[:,:,0]
    speed = .5*(selected[:,:,1]+flow["ub_U0"])
    diagnostics = velocity_diagnostics(wall_distance,liquid,speed)
    centre = {key:(float(values[0]) if np.isfinite(values[0]) else None)
              for key,values in diagnostics.items()}
    for count in ("liquid_centres","centres_above_phi90"):
        centre[count]=int(diagnostics[count][0])
    regional = {}
    for key in ("gap_um","shear_linear_s_inverse","shear_quadratic_s_inverse","half_gap_axial_speed_m_s"):
        values=diagnostics[key][1:]
        regional[key]=float(np.trapezoid(values,X_OVER_H[1:])/np.ptp(X_OVER_H[1:])) if np.isfinite(values).all() else None
    history=np.genfromtxt(folder/"hydro.csv",names=True,delimiter=",")
    wall_nodes = dict(y_m=wall_distance[:6].tolist(),phi=liquid[0,:6].tolist(),ux_lab_m_s=speed[0,:6].tolist())
    return dict(source_run=folder.name,n=N,width_cells=W,nominal_width_um=400*W/N,
                source_binary_sha256=command["binary_sha256"],carrier_header_sha256=sha(PARENT/"openlb/carrier.h"),
                measurement_source_sha256={p.name:sha(p) for p in
                    (Path(__file__),PARENT/"carrier_audit/extract.py",PARENT/"moving_film/wall.py")},
                initial_gas_volume_fraction=float(history["gas_volume"][0]/(4*N**3)),
                final_gas_volume_fraction=float(history["gas_volume"][-1]/(4*N**3)),
                mid_body_native_lower_six=wall_nodes,mid_body_wall_flow=centre,
                region_x_over_H=[.1,.3],wall_region_spatial_mean=regional,
                **flow,meridian_observations=observe)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-directory",type=Path,help="Use an existing W=2.5 full-flow result")
    parser.add_argument("--summary",type=Path,help="Optional additional location for the compact checked result")
    args=parser.parse_args()
    folder=args.raw_directory or RUNS/(datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-n40-w2p5-"+uuid4().hex[:8])
    if args.raw_directory is None:
        run(folder)
    result=check(folder)
    write_json(folder/"width_summary.json",result)
    if args.summary:
        write_json(args.summary,result)
    obs=result["meridian_observations"]
    print(f"Midbody wall gap {obs['mid_body_vertical_gap_um']:.5f} µm, {obs['mid_body_liquid_centres']} liquid centres",flush=True)


if __name__=="__main__":
    main()
