"""Propagate the measured transverse advection for a locally distance-dependent profile."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from .oxygen_study import HERE, H, T1, T2, carrier_trajectory, do_case, profile


def add_projected_velocity(frame, delta):
    """Add a signed change to the in-plane normal velocity at normal faces."""
    normal = frame.normal[:-1]+frame.normal[1:]
    normal /= np.linalg.norm(normal,axis=1)[:,None]
    frame.u_outer = frame.u_outer+delta[...,None]*normal[:,None,:]


def inclination_study(carrier, reflection, reference):
    baseline = read_json(reference)
    cells = baseline["carrier_cells"]
    kwargs = dict(closure="normal",taper=H/cells)
    tr = carrier_trajectory(carrier,.1)
    untreated = do_case(tr,**kwargs)
    with np.load(reflection) as parity, np.load(carrier) as native:
        if not (str(parity["native_series_sha256"]) == str(native["series_sha256"]) == baseline["native_series_sha256"]
                and np.array_equal(parity["time_s"],native["time_s"])
                and np.allclose(parity["s_H"],native["s_H"],rtol=0,atol=1e-12)
                and int(parity["n"]) == cells and float(native["level"]) == .5):
            raise ValueError("Surface inclination and oxygen use different native observations")
        # Given rho, the in-plane distance into liquid, d(rho)/dz = beta at
        # the interface. Continue that slope along a short outward normal ray.
        xi = np.linspace(0.,1.,len(tr.frames[0].xy))
        centres = .5*(xi[1:]+xi[:-1])
        raw_xi, eta = parity["station_fraction"], parity["eta_H"]*H
        peak_projection = peak_squared_slope = 0.
        for frame, beta, uz in zip(tr.frames,parity["beta"],parity["uz_liquid_m_s"],strict=True):
            slope = np.interp(centres,raw_xi,beta)
            velocity = profile(raw_xi,eta,uz,centres,tr.n)
            delta = slope[:,None]*velocity
            add_projected_velocity(frame,delta)
            peak_projection = max(peak_projection,float(np.max(abs(delta))))
            peak_squared_slope = max(peak_squared_slope,float(np.max(slope**2)))
    corrected = do_case(tr,**kwargs)
    changes = {}
    for name,stats in untreated["regions"].items():
        measured = stats["mean_flux_m_s"]
        published = baseline["cases"]["moving_normal_0.1"]["regions"][name]["mean_flux_m_s"]
        if not np.isclose(measured,published,rtol=1e-12,atol=0):
            raise ValueError("The matched baseline does not reproduce the published oxygen calculation")
        after = corrected["regions"][name]["mean_flux_m_s"]
        changes[name] = dict(flux_change_m_s=after-measured,relative_flux_change=after/measured-1)
    root=HERE.parent
    sources = [Path(__file__),HERE/"oxygen_ale.py",HERE/"oxygen_study.py",root/"bubble_patches/transport.py",
               root/"bubble_patches/study.py"]
    return dict(stage="inclination_check",oxygen_interval_s=[T1,T2],carrier_cells=cells,
                sources={str(f.resolve().relative_to(root)):sha(f) for f in sources},
                native_series_sha256=baseline["native_series_sha256"],carrier_sha256=sha(carrier),
                reflection_profile_sha256=sha(reflection),baseline_file=reference.name,
                raw_station_coefficient="beta = phi_z / norm(grad_xy(phi)); native two-plane derivative",
                peak_abs_projected_velocity_m_s=peak_projection,peak_beta_squared=peak_squared_slope,
                cases=dict(in_plane=untreated,in_plane_plus_beta_uz=corrected),changes=changes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("carrier",type=Path)
    parser.add_argument("reflection",type=Path)
    parser.add_argument("baseline",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    record=inclination_study(args.carrier,args.reflection,args.baseline)
    write_json(args.output,record)
    print(record["changes"])
