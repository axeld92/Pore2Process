"""Compare the retained flowing-film flux with independent finite-domain solutions."""
import argparse
import json
from math import isclose, isfinite
from pathlib import Path

from examples.mass_transfer.taylor_oxygen.film_reference import mean_flux
from pore2process_demo.io import sha

from .run import HERE, P, PROTOCOL


def audit(data):
    native = {p.name:sha(p) for p in (HERE/"openlb").iterdir() if p.is_file()}
    if (data["native_sha256"] != native or data["protocol_sha256"] != sha(PROTOCOL)
            or data["runner_sha256"] != sha(HERE/"run.py")):
        raise ValueError("Flowing-film implementation and evidence hashes differ")
    if data["diffusivity_m2_s"] != P["diffusivity_m2_s"]:
        raise ValueError("Physical diffusivity differs from the verification protocol")
    cases={c["id"]:c for c in data["cases"]}
    specs=P["cases"]
    if set(cases) != {x["id"] for x in specs} or len(cases) != len(data["cases"]):
        raise ValueError("Incomplete or duplicate flowing-film conditions")
    tol=P["acceptance"]
    scores={}
    for spec in specs:
        item=cases[spec["id"]]
        if any(item[k]!=v for k,v in spec.items()):
            raise ValueError(f"Case input differs from the protocol for {spec['id']}")
        nx,ny,d_lu,velocity_lu,steps,window,first,past,c0=item["native_args"]
        dx,dt=item["dx_m"],item["dt_s"]
        speed=item["velocity_m_s"]
        for actual,expected in ((P["length_m"],dx*nx), (P["thickness_m"],dx*ny),
                                (P["diffusivity_m2_s"],d_lu*dx**2/dt), (speed,velocity_lu*dx/dt),
                                (P["station_interval_m"][0],first*dx), (P["station_interval_m"][1],past*dx),
                                (steps*dt,item["measurement_time_s"]),
                                (window*dt,P["window_transits"]*P["length_m"]/speed)):
            if not isclose(actual,expected,rel_tol=1e-12):
                raise ValueError(f"Inconsistent units or exposure coordinates for {spec['id']}")
        balance=item["maximum_balance_error_per_liquid_capacity"]
        terminal=(item["final_liquid_inventory_per_capacity"]-item["initial_inventory_per_liquid_capacity"]
                  +item["wall_packet_change_per_liquid_capacity"]-item["cumulative_gas_per_liquid_capacity"]
                  -item["cumulative_advective_in_per_liquid_capacity"]+item["cumulative_advective_out_per_liquid_capacity"])
        if not all(isfinite(x) and abs(x)<=tol["balance_per_liquid_capacity"] for x in (balance,terminal)):
            raise ValueError(f"Independently counted oxygen fails the balance for {spec['id']}")
        if not isclose(item["initial_inventory_per_liquid_capacity"],c0,abs_tol=1e-13):
            raise ValueError("Initial inventory differs from the prescribed start")
        minimum,maximum=item["concentration_bounds"]
        bounded=(minimum>=-tol["concentration_bound_tolerance"]
                 and maximum<=1+tol["concentration_bound_tolerance"])
        # A wider range is scientifically meaningful for the shorter fixed-mesh step.
        if not bounded and item["id"]!="time_step":
            raise ValueError(f"Concentration outside [0,1] for {spec['id']}")
        if c0==1:
            if (not isclose(minimum,1.,abs_tol=1e-12) or not isclose(maximum,1.,abs_tol=1e-12)
                    or abs(item["cumulative_gas_per_liquid_capacity"])>1e-12
                    or item["cumulative_advective_out_per_liquid_capacity"]<=0
                    or not isclose(item["cumulative_advective_in_per_liquid_capacity"],
                                   item["cumulative_advective_out_per_liquid_capacity"],rel_tol=1e-12)):
                raise ValueError("Uniform saturated throughflow does not preserve concentration")
            scores[item["id"]]=dict(bounds_passed=bounded)
            continue
        if item["cumulative_gas_per_liquid_capacity"]<=0 or item["cumulative_advective_out_per_liquid_capacity"]<=0:
            raise ValueError("Oxygen supply and advective breakthrough must both be positive")
        exact=mean_flux(P["diffusivity_m2_s"],speed,P["thickness_m"],P["length_m"],*P["station_interval_m"])
        numerical=item["numerical_flux_per_concentration_m_s"]
        error=numerical/exact["full_advection_diffusion_m_s"]-1
        approximation=exact["parabolic_finite_film_m_s"]/exact["full_advection_diffusion_m_s"]-1
        if not isclose(item["analytical_flux_per_concentration_m_s"],exact["parabolic_finite_film_m_s"],rel_tol=1e-10):
            raise ValueError("Finite-film contact-time reference is inconsistent")
        if abs(error)>tol["relative_flux_error"] or abs(item["window_relative_change"])>tol["relative_stationarity"]:
            raise ValueError("Steady interval flux exceeds the error or stationarity target")
        segment_errors=[]
        intervals=[s["x_m"] for s in item["local_flux"]]
        if (len(intervals)!=5 or len(item["concentration_transects"])!=3
                or not isclose(intervals[0][0],P["station_interval_m"][0])
                or not isclose(intervals[-1][1],P["station_interval_m"][1])
                or any(not isclose(a[1],b[0]) for a,b in zip(intervals,intervals[1:]))):
            raise ValueError("Incomplete downstream resolution of the observation interval")
        for segment in item["local_flux"]:
            target=mean_flux(P["diffusivity_m2_s"],speed,P["thickness_m"],P["length_m"],*segment["x_m"])
            segment_errors.append(abs(segment["flux_m_s"]/target["full_advection_diffusion_m_s"]-1))
        max_profile=max(row["max_absolute_error"] for row in item["concentration_transects"])
        if max(segment_errors)>tol["relative_flux_error"] or max_profile>tol["profile_max_absolute_error"]:
            raise ValueError(f"Local flux or concentration profile exceeds its numerical target for {spec['id']}")
        scores[item["id"]]=dict(full_pde_flux_m_s=exact["full_advection_diffusion_m_s"],
                                full_pde_flux_relative_error=error,
                                contact_time_approximation_relative_error=approximation,
                                maximum_local_flux_relative_error=max(segment_errors),
                                maximum_transect_absolute_error=max_profile, bounds_passed=bounded)
    if abs(scores["fine"]["full_pde_flux_relative_error"])>=abs(scores["coarse"]["full_pde_flux_relative_error"]):
        raise ValueError("Reference flux accuracy did not improve on refinement")
    return dict(cases=scores, maximum_balance_error_per_liquid_capacity=max(
                    c["maximum_balance_error_per_liquid_capacity"] for c in cases.values()))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path, nargs="?", default=HERE/"reference/summary.json")
    args=parser.parse_args()
    print(json.dumps(audit(json.loads(args.summary.read_text())),indent=2))
