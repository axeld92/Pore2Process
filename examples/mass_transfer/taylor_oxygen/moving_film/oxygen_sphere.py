"""Check a translating saturated sphere with grid labels sliding in opposite directions."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha, write_json
from . import oxygen_ale as ale
from .oxygen_study import D, HERE, T1, T2, do_case, normal_mesh

RADIUS = 8e-6
VELOCITY = np.array([.08,.03])
SLIDE = .12

def sliding_sphere(dx_um, intervals=32):
    xi = np.linspace(0.,1.,33)
    edges, join = normal_mesh(dx_um)
    times = np.linspace(0.,T2,intervals+1)
    frames = []
    for t in times:
        # Both ends move with the physical translating liquid. Interior mesh
        # stations slide along the same quarter-sphere and redistribute area.
        slide = SLIDE*np.sin(np.pi*xi)*np.sin(2*np.pi*t/T2)
        theta = -.5*np.pi*xi+slide
        normals = np.column_stack((np.cos(theta),np.sin(theta)))
        xy = RADIUS*normals+t*VELOCITY
        u_side = np.broadcast_to(VELOCITY,(len(xi),len(edges)-1,2))
        u_outer = np.broadcast_to(VELOCITY,(len(xi)-1,len(edges),2))
        span_div = np.zeros((len(xi)-1,len(edges)-1))
        frames.append(ale.Frame(xy,normals,u_side,u_outer,span_div,
                                np.full(len(xi)-1,1/RADIUS),RADIUS*normals[:,0]))
    return ale.Trajectory(times,frames,edges,join,"sliding stations on a translating sphere",has_bubble=False)


def sphere_record():
    # C/C* = R/r * erfc[(r-R)/(2 sqrt(Dt))] for r >= R and initially stripped liquid.
    # Its normal diffusive flux equals the planar term plus D/R.
    exact = 2*np.sqrt(D/np.pi)/(np.sqrt(T2)+np.sqrt(T1)) + D/RADIUS
    root = HERE.parent
    sources = (Path(__file__),HERE/"oxygen_ale.py",HERE/"oxygen_study.py",
               root/"bubble_patches/transport.py",root/"bubble_patches/study.py")
    record = dict(stage="spherical_control",radius_m=RADIUS,diffusivity_m2_s=D,
                  translation_velocity_m_s=VELOCITY.tolist(),station_slide_amplitude_radians=SLIDE,
                  native_intervals=32,sector_radians=np.pi/2,
                  exact_flux_m_s=float(exact),oxygen_interval_s=[T1,T2],
                  sources={str(f.resolve().relative_to(root)):sha(f) for f in sources},cases={})
    for dx in (.2,.1,.05):
        tr = sliding_sphere(dx)
        for closure in ("continuity","normal"):
            result = do_case(tr,closure=closure,taper=3e-6)
            area = result["regions"]["sheet"]
            result["relative_error"] = area["mean_flux_m_s"]/exact-1
            record["cases"][f"{closure}_{dx}"] = result
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    record = sphere_record()
    write_json(args.output,record)
    for k,row in record["cases"].items():
        print(k, f'{row["relative_error"]:+.3%}', f'{row["peak_relative_cell_volume_change"]:.2%}')
