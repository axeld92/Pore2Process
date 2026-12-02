"""Verify the archived frozen carrier inputs and their geometrical conventions without a solver run."""
import argparse
import json
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha
from .extract import HERE, PARENT, profiles


def sphere_verification():
    """Independently known arc, curvatures and velocity components on a sphere."""
    radius, speed, z_strain = .36, .57, .13
    refinement = []
    for n in (16, 24, 32, 40):
        x = (np.arange(4*n)+.5)/n-2
        y = (np.arange(n)+.5)/n-.5
        xx, yy, zz = np.ix_(x, y, y)
        field = np.zeros((4*n,n,n,4))
        field[...,0] = np.clip(.5+.5*(np.sqrt(xx**2+yy**2+zz**2)-radius),0,1)
        field[...,1] = -speed
        field[...,3] = z_strain*zz
        data, _, _ = profiles(field, x, y, {"ub_U0":speed})
        radial_error = np.max(np.abs(np.hypot(data["x_H"],data["y_H"])/radius-1))
        arc_error = abs(data["s_H"][-1]/(.5*np.pi*radius)-1)
        curvature_error = max(np.max(np.abs(radius*data[key]-1))
                              for key in ("curvature_s_H","curvature_z_H"))
        # The synthetic nonzero z strain applies away from the no-slip duct wall.
        near = data["eta_H"] <= .03
        for key, expected in (("ut_U0", -speed*data["tangent_xy"][:,0,None]),
                              ("un_U0", -speed*data["normal_xy"][:,0,None]),
                              ("duz_dz_H_U0", z_strain)):
            if np.max(np.abs(data[key][:,near]-expected)) > 1e-12:
                raise ValueError(f"Analytical velocity failed for {key}")
        refinement.append([float(radial_error),float(arc_error),float(curvature_error)])
    if np.any(np.diff(refinement,axis=0)>=0) or max(refinement[-1])>.005:
        raise ValueError("Spherical meridian and curvatures failed analytical refinement")
    return refinement[-1]


def check(folder):
    audit = json.loads((folder/"audit.json").read_text())
    if audit["carrier_header_sha256"] != sha(PARENT/"openlb/carrier.h"):
        raise ValueError("OpenLB source differs from the archived carrier")
    if audit["extraction_script_sha256"] != sha(HERE/"extract.py"):
        raise ValueError("Carrier extraction source differs from the archived profiles")
    if audit["baseline_source_record_sha256"] != sha(PARENT/"reference/summary.json"):
        raise ValueError("Prior verification source differs")
    records = audit["profiles"]
    if not {16,24,32}.issubset(r["n"] for r in records):
        raise ValueError("Missing baseline flow refinements")
    if len({r["n"] for r in records}) != len(records):
        raise ValueError("Duplicate carrier refinement")
    for r in [*records, audit["interface_width_control"]]:
        if r["late_speed_relative_change"] > .05 or r["gas_volume_drift"] > .01:
            raise ValueError("Native carrier speed or gas volume failed its check")
        if sha(folder/r["profile_file"]) != r["profile_sha256"]:
            raise ValueError(f"Profile checksum differs for {r['profile_file']}")
        with np.load(folder/r["profile_file"]) as d:
            s, eta = d["s_H"], d["eta_H"]
            if np.any(np.diff(s)<=0) or np.any(np.diff(eta)<=0) or s[0]!=0 or eta[0]!=0:
                raise ValueError("Invalid meridional coordinates")
            tangent,normal = d["tangent_xy"],d["normal_xy"]
            if not (np.allclose(np.linalg.norm(tangent,axis=1),1) and
                    np.allclose(np.linalg.norm(normal,axis=1),1) and
                    np.allclose((tangent*normal).sum(axis=1),0)):
                raise ValueError("Invalid meridian basis")
            if d["normal_xy"][0,0]!=1 or not np.isinf(d["wall_distance_H"][0]):
                raise ValueError("Unexpected nose orientation")
            if np.any(d["wall_distance_H"][1:]<0):
                raise ValueError("Nonpositive normal-ray wall distance")
            mask = eta[None,:] <= d["wall_distance_H"][:,None]+1e-13
            for name in ("ut_U0","un_U0","duz_dz_H_U0"):
                if not np.array_equal(np.isfinite(d[name]),mask):
                    raise ValueError(f"Liquid velocity mask differs for {name}")
            if abs(d["x_H"][-1])+abs(d["y_H"][0])>1e-10:
                raise ValueError("Tip or body endpoint differs")
            if not np.isclose(audit["width_um"]*(.5+d["y_H"][-1]),r["mid_body_vertical_gap_um"]):
                raise ValueError("Wall gap no longer matches the extracted contour")
            if not np.isclose(d["curvature_z_H"][0],d["curvature_s_H"][0],rtol=1e-5):
                raise ValueError("Perpendicular tip curvatures disagree at the symmetry axis")
            if d["cells_across_H"]!=r["n"] or not np.isclose(d["ub_U0"],r["ub_U0"]):
                raise ValueError("Profile reference units or grid differs")
    radial, arc, curvature = sphere_verification()
    return {"mesh_resolutions": [r["n"] for r in records],
            "phase_width_control":audit["interface_width_control"]["interface_width_cells"],
            "mid_body_liquid_centres":[r["mid_body_liquid_centres"] for r in records],
            "mid_body_thickness_um":[r["mid_body_vertical_gap_um"] for r in records],
            "sphere_n40_max_relative_radius_error":radial,
            "sphere_n40_relative_arc_length_error":arc,
            "sphere_n40_max_relative_curvature_error":curvature}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path,nargs="?",default=HERE/"reference")
    print(json.dumps(check(parser.parse_args().folder),indent=2))
