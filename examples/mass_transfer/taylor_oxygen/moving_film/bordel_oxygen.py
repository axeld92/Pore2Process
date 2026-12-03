"""Transient oxygen uptake from Bordel's known Taylor-bubble flow and its grid samples."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from . import bordel_tip as tip, oxygen_study as oxygen
from .nose_refinement.analysis import area_time
from .oxygen_check import check_budget


RECORD = tip.HERE / 'reference/bordel_oxygen.json'
REGIONS = ('first_2um', 'first_80um')


def spherical_reference(dr_um, ds_um, *, depth_um=8., arc_um=112., with_flow=True):
    """Solve axisymmetric transient advection–diffusion independently on a fixed polar grid."""
    if min(dr_um, ds_um) <= 0 or depth_um < 3*dr_um or arc_um < 80.:
        raise ValueError('The polar grid must resolve the surface gradient and the reported cap')
    dr = dr_um*tip.UM
    nr, ns = round(depth_um/dr_um), round(arc_um/ds_um)
    counts = np.rint(np.array([2., 80.])/ds_um).astype(int)
    if not np.allclose([nr*dr_um, ns*ds_um, *(counts*ds_um)], [depth_um, arc_um, 2., 80.]):
        raise ValueError('The grid must reach both reporting cuts and the outer boundaries')
    r = tip.RF + dr*np.arange(1, nr)[None, :]
    dtheta = ds_um*tip.UM/tip.RF
    faces = np.arange(ns+1)*dtheta
    angles = (faces[:-1]+dtheta/2)[:, None]
    sine = np.sin(angles)
    ur, angular = tip.polar_flow(r, np.cos(angles), sine**2)
    angular_speed = angular*sine/r
    if not with_flow:
        ur = np.zeros_like(ur)
        angular_speed = np.zeros_like(angular_speed)

    # Centred radial derivative of C and spherical angular diffusion, with upwind angular advection.
    radial_drift = (2*oxygen.D/r-ur)/(2*dr)
    r_lo = oxygen.D/dr**2-radial_drift
    r_hi = oxygen.D/dr**2+radial_drift
    angular_diffusion = oxygen.D/(r**2*sine*dtheta**2)
    a_lo = angular_diffusion*np.sin(faces[:-1, None]) + np.maximum(angular_speed, 0)/dtheta
    a_hi = angular_diffusion*np.sin(faces[1:, None])
    a_hi[-1] = 0.  # Zero diffusive flux at the angular cut, with oxygen-free advective inflow.
    a_hi += np.maximum(-angular_speed, 0)/dtheta
    diagonal = -(r_lo+r_hi+a_lo+a_hi)
    if min(np.min(v) for v in (r_lo, r_hi, a_lo, a_hi)) < 0:
        raise ValueError('The radial mesh must resolve advection for the reference stencil')

    def rate(c):
        return (diagonal*c[1:-1, 1:-1] + r_lo*c[1:-1, :-2] + r_hi*c[1:-1, 2:]
                + a_lo*c[:-2, 1:-1] + a_hi*c[2:, 1:-1])

    def flux(c):
        # Three-point derivative at the fixed saturated boundary; units m/s per concentration difference.
        return oxygen.D*(3-4*c[1:-1, 1]+c[1:-1, 2])/(2*dr)

    c = np.zeros((ns+2, nr+1))
    c[1:-1, 0] = 1.
    stage = c.copy()
    integrated = np.zeros(ns)
    for start, end in ((0., oxygen.T1), (oxygen.T1, oxygen.T2)):
        steps = int(np.ceil((end-start)*np.max(-diagonal)/.8))
        dt = (end-start)/steps
        for _ in range(steps):
            first = rate(c)
            stage[1:-1, 1:-1] = c[1:-1, 1:-1]+dt*first
            if start == oxygen.T1:
                integrated += .5*dt*(flux(c)+flux(stage))
            c[1:-1, 1:-1] += .5*dt*(first+rate(stage))
    if not np.all(np.isfinite(c)) or c.min() < 0 or c.max() > 1:
        raise ValueError('Independent concentration field left its physical interval')
    rates = integrated*1000/(oxygen.T2-oxygen.T1)
    return dict(dr_um=dr_um, ds_um=ds_um, depth_um=depth_um, arc_um=arc_um, with_flow=with_flow,
                mm_s={key: float(rates[:count].mean()) for key, count in zip(REGIONS, counts, strict=True)})


def moving_uptake(task):
    """Use the production oxygen solver with exact or sampled velocities and the same gas boundary."""
    n, start, dr_um = task
    if start is None:
        fields = [tip.exact_field()]*len(tip.TIMES)
    else:
        offsets = (start-tip.UB*tip.TIMES/(tip.cap.H/n)) % 1
        fields = [tip.cap.cap_frame(*tip.native_moments(n, offset), n)[0] for offset in offsets]
    tr = tip.frames(fields, tip.TIMES, oxygen_spacing_um=dr_um)
    tr.has_bubble = False  # the end of the strip is an open cut downstream from the measurement
    area = area_time(tr)
    runs = {}
    for method in ('continuity', 'normal'):
        record = oxygen.do_case(tr, surface=True, closure=method, taper=tip.cap.H/n)
        check_budget(record)
        flux = np.asarray(record['surface']['flux_m_s'])
        if not np.isclose(area @ flux, record['regions']['sheet']['integrated_uptake_m2'], rtol=1e-7, atol=0):
            raise ValueError('Reported surface flux differs from the independently integrated uptake')
        runs[method] = dict(first_2um=float(1000*flux[0]),
                            first_80um=float(1000*np.average(flux[:40], weights=area[:40])),
                            inventory_residual=max(record['peak_inventory_error_scaled']),
                            concentration_bounds=record['concentration_bounds'])
    return dict(n=n, start_grid_offset=start, dr_um=dr_um, methods=runs)


def summarize(rows):
    return {method: {region: tip.metric_summary([row['methods'][method][region] for row in rows])
                     for region in REGIONS} for method in ('continuity', 'normal')}


def study(workers=4):
    sampled_spacings = (.1, .05, .025)
    n = max(tip.LEVELS)
    tasks = [(n, None, dx) for dx in sampled_spacings]
    tasks.extend((n, float(phase), dx) for dx in sampled_spacings for phase in tip.PHASES)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        runs = list(pool.map(moving_uptake, tasks))
    sampled = [r for r in runs if r['start_grid_offset'] is not None]
    references = [spherical_reference(dx, ds) for dx, ds in ((.1, 2.), (.05, 1.), (.025, .5), (.0125, .5))]
    return dict(paper=tip.ARTICLE, source_sha256=sha(Path(__file__)), flow_reference_sha256=sha(tip.RECORD),
                oxygen_solver_sha256=sha(Path(oxygen.ale.__file__)),
                oxygen_diffusivity_m2_s=oxygen.D, exposure_end_s=oxygen.T2, average_start_s=oxygen.T1,
                normalized_surface_concentration=1., initial_liquid_concentration=0., flow_spacing_um=tip.cap.H/n/tip.UM,
                quantities='Mean interfacial oxygen flux divided by the imposed concentration difference, mm/s. '
                           'Arclength means along the central meridian.',
                axisymmetric_reference=references,
                larger_domain_reference=spherical_reference(.05, 1., depth_um=12., arc_um=144.),
                still_sphere_control=spherical_reference(.0125, 2., with_flow=False),
                exact_still_sphere_mm_s=1000*(2*np.sqrt(oxygen.D/np.pi)/(np.sqrt(oxygen.T1)+np.sqrt(oxygen.T2))
                                             + oxygen.D/tip.RF),
                analytical_velocity_runs=[r for r in runs if r['start_grid_offset'] is None],
                sampled_runs=sampled,
                by_oxygen_spacing=[dict(dr_um=dx, methods=summarize([r for r in sampled if r['dr_um'] == dx]))
                                   for dx in sampled_spacings])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write a fresh record. The default verifies the saved benchmark.')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    result = study(args.workers)
    if args.output:
        write_json(args.output, result)
    elif not tip.nose_strain.matches_record(result, read_json(RECORD)):
        raise SystemExit('Bordel oxygen uptake differs from the saved result')
    print('Independent fine-grid reference (mm/s)', result['axisymmetric_reference'][-1]['mm_s'])
    print('Sampled fine-grid results (mm/s)', result['by_oxygen_spacing'][-1]['methods'])
