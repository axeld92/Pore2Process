"""Build and run the open flowing-film verification with the installed OpenLB 1.9r0."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import tomllib
from uuid import uuid4

import numpy as np

from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT
from pore2process_demo.runtime.openlb import build_case

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / "protocol.toml"
BUILD = ROOT / ".local/taylor_oxygen/flowing_film/build"
RESULTS = ROOT / "results/mass_transfer/taylor_oxygen/flowing_film"
BINARY = BUILD / "capillary3d"
BUILD_RECORD = RESULTS / "build/build.json"
P = tomllib.loads(PROTOCOL.read_text())


def absorbed_depth(t, depth, diffusivity):
    """Integral of the normalized concentration through a Dirichlet/Neumann slab."""
    k = (np.arange(256) + .5) * np.pi
    return depth * (1 - np.sum(2 * np.exp(-k**2 * diffusivity * t/depth**2) / k**2))


def exact_flux(x1, x2, speed):
    t1, t2 = x1/speed, x2/speed
    h, d = P["thickness_m"], P["diffusivity_m2_s"]
    return (absorbed_depth(t2, h, d) - absorbed_depth(t1, h, d)) / (t2-t1)


def cell_mean_concentration(y, dx, t):
    """Finite-slab solution averaged over the actual normal cell."""
    h, d = P["thickness_m"], P["diffusivity_m2_s"]
    k = ((np.arange(256) + .5)*np.pi/h)[:,None]
    int_sin = (np.cos(k*(y-dx/2)) - np.cos(k*(y+dx/2))) / (k*dx)
    return 1 - np.sum(2*np.exp(-k**2*d*t) * int_sin/(h*k), axis=0)


def table(folder, name):
    data = np.genfromtxt(folder / name, names=True, delimiter=",", ndmin=1)
    if any(not np.isfinite(data[key]).all() for key in data.dtype.names):
        raise ValueError(f"Nonfinite value in {name}")
    return data


def simulate(base, spec):
    dx, speed = spec["dx_m"], spec["velocity_m_s"]
    initial = spec.get("initial", 0.)
    dt = spec["lattice_diffusivity"] * dx**2 / P["diffusivity_m2_s"]
    courant = speed*dt/dx
    nx, ny = round(P["length_m"]/dx), round(P["thickness_m"]/dx)
    if not np.allclose([nx*dx, ny*dx], [P["length_m"], P["thickness_m"]], atol=1e-15, rtol=0):
        raise ValueError("The mesh does not cover the prescribed strip")
    x1, x2 = P["station_interval_m"]
    first_face, past_face = round(x1/dx), round(x2/dx)
    transit = P["length_m"]/speed
    steps = round(P["outlet_transits"]*transit/dt)
    window = round(P["window_transits"]*transit/dt)
    args = [nx, ny, spec["lattice_diffusivity"], courant, steps, window, first_face, past_face, initial]
    folder = base/spec["id"]
    folder.mkdir()
    with (folder/"native.log").open("w") as log:
        subprocess.run([str(BINARY), *map(str,args)], cwd=folder, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    hist = table(folder, "history.csv")
    flux = table(folder, "flux.csv")
    transects = table(folder, "transects.csv")
    if not np.array_equal(hist["step"], np.arange(steps+1)) or not np.array_equal(flux["x"], np.arange(1,nx+1)):
        raise ValueError("Missing time or surface samples")
    wet = nx*ny*P["span_planes"]
    stored = hist["mass"] + hist["wall_packets"]
    residual = stored - stored[0] - hist["gas_added"] - hist["in_advective"] + hist["out_advective"]
    band = slice(first_face,past_face)
    factor = dx/dt
    numerical = float(np.mean(flux["final_gas_per_face_step"][band])*factor)
    prior = float(np.mean(flux["previous_gas_per_face_step"][band])*factor)
    if not np.isclose(numerical, np.mean(hist["band_gas_per_face"][-window:])*factor, atol=1e-14, rtol=1e-12):
        raise ValueError("Spatial and temporal packet sums disagree")
    result = {**spec, "initial_concentration": initial, "dt_s": dt}
    result.update(
        length_m=P["length_m"], thickness_m=P["thickness_m"], station_interval_m=[x1,x2],
        exposure_interval_s=[x1/speed,x2/speed], analysis_window_s=[(steps-window)*dt,steps*dt],
        measurement_time_s=steps*dt, native_args=args, axial_courant=courant,
        initial_inventory_per_liquid_capacity=float(hist["mass"][0]/wet),
        cumulative_gas_per_liquid_capacity=float(hist["gas_added"][-1]/wet),
        cumulative_advective_in_per_liquid_capacity=float(hist["in_advective"][-1]/wet),
        cumulative_advective_out_per_liquid_capacity=float(hist["out_advective"][-1]/wet),
        final_liquid_inventory_per_capacity=float(hist["mass"][-1]/wet),
        wall_packet_change_per_liquid_capacity=float((hist["wall_packets"][-1]-hist["wall_packets"][0])/wet),
        maximum_balance_error_per_liquid_capacity=float(np.max(np.abs(residual))/wet),
        concentration_bounds=[float(np.min(hist["min_c"])), float(np.max(hist["max_c"]))],
        numerical_flux_per_concentration_m_s=numerical, previous_window_flux_m_s=prior,
        raw_sha256={name:sha(folder/name) for name in ("history.csv","flux.csv","transects.csv")})
    if initial==1:
        return result
    reference = exact_flux(x1,x2,speed)
    edges = np.rint(np.linspace(first_face,past_face,6)).astype(int)
    segments=[]
    for left,right in zip(edges,edges[1:]):
        measured = float(np.mean(flux["final_gas_per_face_step"][left:right])*factor)
        expected = exact_flux(left*dx,right*dx,speed)
        segments.append(dict(x_m=[left*dx,right*dx], flux_m_s=measured,
                             analytical_m_s=expected, relative_error=measured/expected-1))
    profiles=[]
    for x in np.unique(transects["x"]):
        subset=transects[transects["x"]==x]
        x_m=(x-.5)*dx
        y=(subset["y"]-.5)*dx
        expected=cell_mean_concentration(y, dx, x_m/speed)
        observed=subset["c"]
        profiles.append(dict(x_m=float(x_m), max_absolute_error=float(np.max(np.abs(observed-expected))),
                             rms_saturation_error=float(np.sqrt(np.mean((observed-expected)**2)))))
    result.update(analytical_flux_per_concentration_m_s=reference,
                  flux_relative_error=numerical/reference-1, window_relative_change=numerical/prior-1,
                  local_flux=segments, concentration_transects=profiles)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["build","run"])
    args=parser.parse_args()
    if args.stage=="build":
        record=build_case(HERE/"openlb",BUILD,BUILD_RECORD.parent)
        record["binary_sha256"]=sha(BINARY)
        write_json(BUILD_RECORD,record)
        return
    record=json.loads(BUILD_RECORD.read_text())
    native={p.name:sha(p) for p in (HERE/"openlb").iterdir() if p.is_file()}
    if record["source_sha256"]!=native or sha(BINARY)!=record["binary_sha256"]:
        raise ValueError("Rebuild the changed native case before running it")
    tag=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+"-"+uuid4().hex[:8]
    base=RESULTS/"runs"/tag
    base.mkdir(parents=True)
    result=dict(run_id=tag, protocol_sha256=sha(PROTOCOL), runner_sha256=sha(Path(__file__)),
                native_sha256=native, binary_sha256=sha(BINARY), vendor=record["vendor_integrity"],
                diffusivity_m2_s=P["diffusivity_m2_s"], cases=[])
    print(base,flush=True)
    for spec in P["cases"]:
        item=simulate(base,spec)
        result["cases"].append(item)
        write_json(base/"summary.json",result)
        print(f'{spec["id"]}: flux {item["numerical_flux_per_concentration_m_s"]:.9g} m/s, bounds {item["concentration_bounds"]}',flush=True)


if __name__=="__main__":
    main()
