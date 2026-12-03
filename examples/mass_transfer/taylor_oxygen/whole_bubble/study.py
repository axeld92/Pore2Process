"""Compute and independently verify regional uptake over the complete gas surface."""
import argparse
from pathlib import Path

import numpy as np
import pyvista as pv

from pore2process_demo.io import read_json, sha, write_json
from ..run import analytical_fraction
from . import PROTOCOL, carrier, surface, transport
from .surface import H, U, oxygen


HERE = Path(__file__).resolve().parent
PUBLISHED = HERE/'reference/summary.json'
AIR_WATER_DEFICIT_G_M3 = PROTOCOL['conversion_deficit_g_m3']


def exact_controls():
    """Interval doses per initial material area, including signed surface stretching."""
    times = np.linspace(0., oxygen.T2, 81)
    middle = len(times)//2
    area = np.ones((len(times), 1))
    flat = np.zeros_like(area)
    wall = np.full_like(area, 20e-6)
    radius, film = 150e-6, 1e-6
    penetration = 2*np.sqrt(oxygen.D*times/np.pi)
    cases = [
        ('plane', area, flat, flat, wall, 8., penetration),
        ('sphere', area, flat+2/radius, flat+1/radius**2, wall, 8., penetration+oxygen.D*times/radius),
        ('closed_film', area, flat, flat, flat+film, 1.,
         film*np.array([analytical_fraction(oxygen.D*t/film**2) if t else 0. for t in times])),
    ]
    for label, rate in [('expanding', 2000.), ('contracting', -2000.)]:
        exact = 2*np.sqrt(oxygen.D/np.pi*np.expm1(2*rate*times)/(2*rate))
        cases.append((label, np.exp(rate*times)[:, None], flat, flat, wall, 8., exact))
    out = {}
    for label, areas, k, g, walls, depth, expected in cases:
        reference = (expected[-1]-expected[middle])/(oxygen.T2-oxygen.T1)
        refinements = []
        for dr, dt in ((.10, 1.), (.05, .5), (.025, .25)):
            mass, balance = transport.layers(times, areas, k, g, walls, dr, depth, dt)
            observed = (mass[-1, 0]-mass[middle, 0])/(oxygen.T2-oxygen.T1)
            refinements.append(dict(dr_um=dr, dt_us=dt, flux_mm_s=1000*observed,
                                    relative_error=abs(observed/reference-1),
                                    column_budget=balance['maximum_relative_column_budget']))
        out[label] = dict(exact_mm_s_per_initial_area=1000*reference, refinement=refinements)
    return out


def independent_geometry(flow, mesh):
    """Compare two distinct closed triangulations of the native half-liquid contour."""
    rows = []
    contours = {}
    for t, frame in zip(flow.time, flow.frames, strict=True):
        if not mesh.stars[0] <= t <= mesh.stars[-1]:
            continue
        if frame not in contours:
            grid = pv.ImageData(dimensions=frame.phi.shape, spacing=(1/frame.n,)*3, origin=frame.start)
            grid.point_data['phi'] = frame.phi.ravel(order='F')
            contours[frame] = grid.contour([.5], scalars='phi', method='flying_edges')
        poly = contours[frame]
        if poly.n_open_edges:
            raise ValueError('The independently reconstructed bubble has open edges')
        area = np.interp(t, mesh.stars, mesh.area.sum(axis=1)/H**2)
        volume = np.interp(t, mesh.stars, mesh.gas_volume_H3)
        rows.append(dict(exposure_us=t*H/U*1e6, cut_area_mm2=poly.area*H**2*1e6,
                         tracked_area_relative_difference=area/poly.area-1,
                         cut_gas_volume_H3=poly.volume, tracked_volume_relative_difference=volume/poly.volume-1,
                         open_edges=poly.n_open_edges))
    if not rows:
        raise ValueError('No native contour falls in the oxygen window')
    return rows


def scalar(mesh, dr=PROTOCOL['normal_spacing_um'], dt=PROTOCOL['scalar_step_us']):
    return transport.layers(mesh.stars*H/U, mesh.area, mesh.curvature, mesh.gaussian, mesh.wall,
                            dr_um=dr, dt_us=dt, depth_um=PROTOCOL['normal_depth_um'])


def totals(budget):
    return {name: budget[name] for name in ('total_area_mm2', 'mean_flux_mm_s', 'total_conductance_m3_s',
                                            'kLa_total_volume_s_inv', 'meridian_wall_film_mm_s')}


def regional_fraction(budget):
    return {name: row['fraction'] for name, row in budget['regions'].items()}


def inputs(n, folder, frozen):
    if folder is None and frozen:
        flow, digest = surface.terminal(n)
        return flow, dict(terminal_sha256=digest, native_series_sha256=sha(carrier.original.NATIVE/f'reference/series_n{n}.json'))
    if folder is None:
        candidates = sorted(carrier.RUNS.glob(f'n{n}-*/volumes.json'))
        if not candidates:
            raise ValueError(f'Generate the full-volume series at N={n} first')
        folder = candidates[-1].parent
    record = read_json(folder/'volumes.json')
    ref_file = carrier.original.NATIVE/f'reference/series_n{n}.json'
    reference = read_json(ref_file)
    frames = record['frames']
    if (record['n'] != n or [r['meridian_sha256'] for r in frames] != [r['sha256'] for r in reference['frames']]
            or [r['step'] for r in frames] != [r['step'] for r in reference['frames']]):
        raise ValueError('The selected field series does not match the requested carrier')
    hashes = [r['sha256'] for r in frames]
    if frozen:
        last = frames[-1]
        last_path = folder/last['file']
        if sha(last_path) != hashes[-1]:
            raise ValueError('Terminal field differs from the volume manifest')
        times = np.array([r['t_star'] for r in frames])
        centres = np.unwrap(np.array([r['centre_x_lu'] for r in frames])*np.pi/(2*n))*(2*n/np.pi)
        ids, weights = surface.kinematics.derivative(times, len(times)-1)
        frame = surface.Frame(last_path, n, centres[-1], weights@centres[ids]/n)
        flow = surface.Timeline(np.array([0., oxygen.T2*U/H]), [frame, frame])
        return flow, dict(terminal_sha256=hashes[-1], native_series_sha256=sha(ref_file))
    return surface.load_frames(folder), dict(volume_sha256=hashes, meridian_sha256=[r['meridian_sha256'] for r in frames],
                                            native_series_sha256=sha(ref_file), observed_header_sha256=record['carrier']['observed_header'])


def calculate(n, folder, frozen, sensitivities, figure):
    flow, provenance = inputs(n, folder, frozen)
    mesh = surface.track(flow, subdivision=PROTOCOL['icosphere_subdivision'], step_us=PROTOCOL['maximum_tracking_step_us'])
    mass, diagnostics = scalar(mesh)
    budget = transport.account(mesh, mass)
    ale = read_json(carrier.original.HERE/f'reference/oxygen_n{n}.json')
    meridian_reference = 1e3*ale['cases']['moving_continuity_0.1']['regions']['wall_film']['mean_flux_m_s']
    case = dict(n=n, dx_um=H/n*1e6, moving=not frozen, provenance=provenance, faces=len(mesh.tri),
                maximum_surface_step_us=float(np.diff(mesh.stars).max()*H/U*1e6),
                normal_spacing_um=PROTOCOL['normal_spacing_um'], scalar_step_us=PROTOCOL['scalar_step_us'],
                geometry=independent_geometry(flow, mesh), minimum_wall_gap_um=mesh.wall.min()*1e6,
                layer=diagnostics, uptake=budget, separate_moving_meridian_ale_mm_s=meridian_reference)
    print(f"N={n}, whole-channel kLa {budget['kLa_total_volume_s_inv']:.5f} s^-1, "
          f"liquid-volume kLa {budget['kLa_liquid_volume_s_inv']:.5f} s^-1", flush=True)
    if figure:
        from .plot import draw
        draw(mesh, budget, figure)
    if sensitivities:
        for name, row in budget['regions'].items():
            print(f"{name} {row['mean_flux_mm_s']:.5f} mm/s, {100*row['fraction']:.4f}%, "
                  f"conductance {row['conductance_m3_s']:.7g} m3/s", flush=True)
        cases = {}
        for name, dr, dt in [('coarser_normal_grid', .1, 1.), ('finer_normal_grid', .025, .25)]:
            candidate, diag = scalar(mesh, dr, dt)
            cases[name] = dict(**totals(transport.account(mesh, candidate)), column_budget=diag['maximum_relative_column_budget'])
        t = mesh.stars*H/U
        cases['planar_layers_exact_area_history'] = totals(transport.account(mesh, transport.planar_mass(t, mesh.area)))
        for name, sub, step, offset in [('coarser_surface', 4, 10., 0.), ('half_tracking_step', 5, 5., 0.),
                                         ('velocity_at_0p63um', 5, 10., .63)]:
            other = surface.track(flow, sub, step_us=step, velocity_depth_um=offset)
            other_mass, _ = scalar(other)
            cases[name] = totals(transport.account(other, other_mass))
            del other, other_mass
        if not frozen:
            sparse = surface.Timeline(flow.time[::2], flow.frames[::2])
            other = surface.track(sparse, PROTOCOL['icosphere_subdivision'])
            other_mass, _ = scalar(other)
            cases['every_second_native_observation'] = totals(transport.account(other, other_mass))
            del other, other_mass
        cases['regional_quadrature_order8'] = regional_fraction(transport.account(mesh, mass, order=8))
        for angle, threshold in [(15., .9), (30., .9), (22.5, .85), (22.5, .95)]:
            alt = transport.account(mesh, mass, corner_degrees=angle, body_fraction=threshold)
            cases[f'wall_sector_{angle:g}_body_cut_{threshold:g}'] = dict(shares=regional_fraction(alt), **totals(alt))
        case['sensitivities'] = cases
    return case


def summary(cases):
    primary = cases['moving64']['uptake']
    flat = 2*np.sqrt(oxygen.D/np.pi)/(np.sqrt(oxygen.T1)+np.sqrt(oxygen.T2))
    conversions = {name: row['conductance_m3_s']*AIR_WATER_DEFICIT_G_M3*1e9
                   for name, row in primary['regions'].items()}
    total = sum(conversions.values())
    return dict(scenario=dict(width_m=H, period_m=4*H, reference_velocity_m_s=U,
                              oxygen_diffusivity_m2_s=oxygen.D, reynolds=8., capillary=.08,
                              exposure_interval_s=[oxygen.T1, oxygen.T2], prescribed_nose_mm_s=PROTOCOL['nose_flux_mm_s'],
                              nose_meridian_length_um=PROTOCOL['nose_length_um'], body_cross_section_fraction=PROTOCOL['body_cross_section_fraction'],
                              wall_sector_half_angle_deg=PROTOCOL['wall_sector_half_angle_deg']),
                flat_short_time_control=dict(plane_mm_s=1000*flat,
                    fixed_mean_area_per_total_volume_initial_driving_force_s_inv=flat*primary['area_per_cell_volume_m_inv']),
                example_conversion=dict(initial_oxygen_deficit_g_m3=AIR_WATER_DEFICIT_G_M3, rate_ng_s=conversions,
                                        total_ng_s=total, total_pg_in_window=total*1e3*(oxygen.T2-oxygen.T1),
                                        source=PROTOCOL['conversion_source']),
                analytical=exact_controls(), cases=cases,
                source_sha256={file: sha(HERE/file) for file in ('__init__.py', 'protocol.toml', 'carrier.py', 'surface.py',
                    'transport.py', 'layers.cpp', 'study.py', 'plot.py', '../openlb/carrier.h', '../moving_film/carrier.py',
                    '../moving_film/kinematics.py', '../moving_film/nose_refinement/reference/liquid_side.json',
                    '../moving_film/reference/oxygen_n40.json', '../moving_film/reference/oxygen_n64.json',
                    '../moving_film/reference/oxygen_n88.json')})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    case = commands.add_parser('case')
    case.add_argument('--n', type=int, choices=(40, 64, 88), required=True)
    case.add_argument('--series', type=Path, help='Directory with volumes.json and raw fields')
    case.add_argument('--frozen', action='store_true', help='Use the final native snapshot throughout')
    case.add_argument('--sensitivities', action='store_true')
    case.add_argument('--figure', type=Path)
    case.add_argument('--output', type=Path, required=True)
    combine = commands.add_parser('summary')
    combine.add_argument('case_dir', type=Path, help='Contains moving40, moving64, frozen64 and frozen88 JSON files')
    combine.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.action == 'case':
        result = calculate(args.n, args.series, args.frozen, args.sensitivities, args.figure)
    else:
        cases = {key: read_json(args.case_dir/f'{key}.json') for key in ('moving40', 'moving64', 'frozen64', 'frozen88')}
        for key, record in cases.items():
            if key != ('moving' if record['moving'] else 'frozen')+str(record['n']):
                raise ValueError(f'Incorrect carrier supplied as {key}')
        result = summary(cases)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_json(args.output, result)
    print(args.output, flush=True)


if __name__ == '__main__':
    main()
