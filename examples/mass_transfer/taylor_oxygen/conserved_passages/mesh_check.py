"""Measure exterior folds and compare oxygen on a complete passage that both grids resolve."""
import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..repeated_passages import transport
from . import fitted, native, oxygen


def crossing_counts(frame, directions):
    """Count half-phase crossings along the rays sampled by the oxygen mesh."""
    distance = np.minimum(1.6, (.5 - .5 / frame.n) /
                          np.maximum(abs(directions[:, 1:]).max(axis=1), 1e-10))
    end = directions * distance[:, None]
    previous = frame.at(np.zeros_like(end), 'phi')[0] > .5
    crossings = np.zeros(len(end), dtype=int)
    for fraction in np.linspace(0., 1., 4 * frame.n + 1)[1:]:
        current = frame.at(fraction * end, 'phi')[0] > .5
        crossings += current != previous
        previous = current
    return dict(rays=len(end), multiple=int((crossings > 1).sum()), missing=int((crossings == 0).sum()),
                maximum=int(crossings.max()))


def folded_area(frame):
    """Fraction of the triangulated exterior facing away from outward rays from the bubble centre."""
    import pyvista as pv

    image = pv.ImageData(dimensions=frame.phi.shape, spacing=(1 / frame.n,) * 3, origin=frame.start)
    image.point_data['phase'] = frame.phi.ravel(order='F')
    surface = image.contour([.5], scalars='phase', method='flying_edges')
    if surface.n_open_edges:
        raise ValueError('The exterior half-phase surface is open')
    a, b, c = surface.points[surface.regular_faces].astype(float).transpose(1, 0, 2)
    normal = np.cross(b - a, c - a)
    twice_area = np.linalg.norm(normal, axis=1)
    kept = twice_area > 1.e-12
    signed = (a[kept] * normal[kept]).sum(axis=1)
    # The signed volume determines the common orientation of this closed surface.
    back = np.sign(signed.sum()) * signed / twice_area[kept] < -1.e-6
    return float(twice_area[kept][back].sum() / twice_area[kept].sum())


def audit(series, m):
    record = read_json(series / 'passage.json')
    box = fitted.grid.Box(m)
    nodes, edges = (fitted.unit(points) for points in (box.nodes, box.edge_mid))
    failures, initial = [], {}
    max_enclosed = max_detached = 0
    max_back = 0.
    for i, row in enumerate(record['frames']):
        path = series / row['file']
        if sha(path) != row['sha256']:
            raise ValueError('Native field changed after the centroid crossings were measured')
        frame = fitted.Frame(path, record['n'], row['centre_x_lu'], 0.)
        stats = fitted.isolate(frame)
        max_detached = max(max_detached, stats['secondary_gas_cells'])
        if i == 0:
            initial['raw_node_crossings'] = crossing_counts(frame, nodes)
        try:
            _, enclosed = fitted.exterior_liquid(frame)
            max_enclosed = max(max_enclosed, enclosed)
            back = folded_area(frame)
        except ValueError as exc:
            failures.append(dict(step=row['step'], time_H_over_U=row['t_star'], reason=str(exc)))
            continue
        max_back = max(max_back, back)
        if i == 0:
            initial['exterior_node_crossings'] = crossing_counts(frame, nodes)
        if back:
            failures.append(dict(step=row['step'], time_H_over_U=row['t_star'],
                                 back_facing_fraction_of_area=back, node_crossings=crossing_counts(frame, nodes),
                                 edge_crossings=crossing_counts(frame, edges)))
    return dict(native_flow=record['native_flow'], n=record['n'], m=m, passages=record['passages'],
                native_series_sha256=sha(series / 'passage.json'), frames=len(record['frames']),
                max_detached_gas_cells=max_detached, max_enclosed_liquid_cells=max_enclosed,
                initial=initial, maximum_back_facing_fraction_of_area=max_back,
                frames_with_folds_or_ambiguous_geometry=failures)


def passage_window(source, output, index):
    """Keep both sides of each endpoint so the native surface speed can also be reconstructed."""
    record = read_json(source / 'passage.json')
    crossings = record['crossings_star']
    if not 0 <= index < len(crossings) - 1:
        raise ValueError('The selected passage lies outside the native series')
    start, end = crossings[index:index + 2]
    times = np.array([row['t_star'] for row in record['frames']])
    first = max(0, int(np.searchsorted(times, start)) - 2)
    last = min(len(times), int(np.searchsorted(times, end, side='right')) + 2)
    frames = [dict(row, file=os.path.relpath(source / row['file'], output))
              for row in record['frames'][first:last]]
    subset = dict(n=record['n'], flow=record['flow'], native_flow=record['native_flow'], frames=frames,
                  start_star=start, end_star=end, crossings_star=[start, end], passages=1,
                  native_crossing_indices=[index, index + 1], source_series_sha256=sha(source / 'passage.json'))
    if output.exists():
        if read_json(output / 'passage.json') != subset:
            raise ValueError('Existing one-passage window refers to a different native history')
    else:
        with TemporaryDirectory(dir=output.parent, prefix='window-') as temp:
            stage = Path(temp) / 'series'
            stage.mkdir()
            write_json(stage / 'passage.json', subset)
            stage.rename(output)
    return subset


def on_one_grid(source, index):
    tag = source.name.removeprefix('series-')
    window = source.parent / f'window-{tag}-passage{index + 1}'
    record = passage_window(source, window, index)
    grid = source.parent / f'grid-{window.name}'
    if not grid.exists():
        with TemporaryDirectory(dir=source.parent, prefix='window-mesh-') as temp:
            stage = Path(temp) / 'grid'
            fitted.moving(window, stage, 28, 36)
            stage.rename(grid)
    meta = read_json(grid / 'geometry.json')
    if not meta.get('exterior_liquid_only') or meta['native_sha256'] != [f['sha256'] for f in record['frames']]:
        raise ValueError('Oxygen mesh does not cover the selected native exterior')
    paths = {}
    for mode, tile, replicas, dt, seed in [('forward', 28, 20, 4., 627130), ('nodiff', 18, 10, 5., 628149)]:
        cache = window / f'{mode}.json'
        if cache.is_file():
            folder = native.OUT / read_json(cache)['run']
            run = read_json(folder / 'summary.json')
            if run['geometry_sha256'] != sha(grid / 'geometry.json') or run['seed'] != seed:
                raise ValueError('Cached oxygen trajectories belong to another passage calculation')
        else:
            folder = oxygen.solve(grid, mode, 1, tile, replicas, dt, seed, 4)
            write_json(cache, dict(run=folder.name))
        paths[mode] = folder
    spec = read_json(paths['forward'] / 'summary.json')
    raw = np.memmap(paths['forward'] / 'samples.bin', '<f8', 'r', shape=(spec['replicas'], 60 * spec['tile']**2, 7))
    weights = raw[:, :, 0]
    concentration = (weights * (raw[:, :, 4] >= 0)).sum(axis=1) / weights.sum(axis=1)
    duration = (record['end_star'] - record['start_star']) * transport.TIME_UNIT
    rates = -spec['liquid_fraction'] * np.log1p(-concentration) / duration
    no_diffusion = read_json(paths['nodiff'] / 'summary.json')
    result = dict(n=record['n'], native_flow=record['native_flow'], crossings_H_over_U=record['crossings_star'],
                  exposure_ms=1000 * duration, liquid_fraction=spec['liquid_fraction'], kLa_cell_s_inv=transport.estimate(rates),
                  final_saturation=transport.estimate(concentration), zero_diffusion_hits=no_diffusion['result']['gas_hits'],
                  zero_diffusion_paths=no_diffusion['paths'], oxygen_paths=spec['paths'], grid=grid.name,
                  gas_cells_outside_main_in_exposure=max(r['secondary_gas_cells'] for r in meta['secondary_contours']
                                                        if record['start_star'] <= r['t_star'] <= record['end_star']),
                  native_series_sha256=record['source_series_sha256'], geometry_sha256=spec['geometry_sha256'],
                  runs={mode: folder.name for mode, folder in paths.items()}, solver_sha256=spec['binary_sha256'])
    return result, rates


def compare_passage(first, second, index):
    a, rates_a = on_one_grid(first, index)
    b, rates_b = on_one_grid(second, index)
    return dict(native_passage=index + 1, oxygen_initial_condition='Fresh oxygen-free liquid at the preceding measured crossing',
                angular_resolution=28, radial_cells=36, dt_us=4., paired_seed=627130, first=a, second=b,
                paired_rate_difference_s_inv=transport.estimate(rates_b - rates_a))


def compare_transport_grids(original, exterior):
    a, b = [read_json(p / 'geometry.json') for p in (original, exterior)]
    if a['native_sha256'] != b['native_sha256'] or not b.get('exterior_liquid_only'):
        raise ValueError('The exterior replay must use the identical native fields')
    hashes = [g['prepared_sha256'] for g in (a, b)]
    if hashes[0].keys() != hashes[1].keys():
        raise ValueError('The two grids do not cover the same files and intervals')
    changed = []
    flows = [name for name in hashes[0] if name.startswith('flow') and name.endswith('.bin')]
    worst = 0.
    for name in hashes[0]:
        before, after = sha(original / name), sha(exterior / name)
        if before != hashes[0][name] or after != hashes[1][name]:
            raise ValueError(f'The archived mesh field changed: {name}')
        if before != after:
            changed.append(name)
            if name in flows:
                x, y = [np.fromfile(p / name, '<f4').astype(float) for p in (original, exterior)]
                worst = max(worst, float(np.linalg.norm(y - x) / np.linalg.norm(x)))
    radii = [np.cbrt(np.fromfile(p / 'gas.bin', '<f8')) for p in (original, exterior)]
    crossings = read_json(original / 'series.json')['crossings_star']
    if crossings != read_json(exterior / 'series.json')['crossings_star']:
        raise ValueError('The grids have different passage crossings')
    return dict(passages=len(crossings) - 1, n=a['n'], frames=len(b['native_sha256']),
                original_grid=original.name, exterior_grid=exterior.name,
                original_geometry_sha256=sha(original / 'geometry.json'),
                exterior_geometry_sha256=sha(exterior / 'geometry.json'),
                gas_coefficients_identical='gas.bin' not in changed, flow_intervals=len(flows),
                byte_identical_flow_intervals=len(set(flows) - set(changed)),
                changed_fields=changed, maximum_absolute_change_in_wall_scaled_radius=float(abs(radii[1] - radii[0]).max()),
                maximum_relative_l2_flow_difference=worst,
                max_enclosed_liquid_cells=max(v['enclosed_liquid_cells'] for v in b['secondary_contours']),
                node_rays_per_frame=b['audited_node_rays_per_frame'], edge_rays_per_frame=b['audited_edge_rays_per_frame'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    geometry = sub.add_parser('audit')
    geometry.add_argument('series', type=Path)
    geometry.add_argument('output', type=Path)
    geometry.add_argument('--m', type=int, required=True)
    window = sub.add_parser('passage')
    window.add_argument('first', type=Path)
    window.add_argument('second', type=Path)
    window.add_argument('output', type=Path)
    window.add_argument('--index', type=int, required=True, help='Zero-based native passage index')
    replay = sub.add_parser('replay')
    replay.add_argument('original', type=Path)
    replay.add_argument('exterior', type=Path)
    replay.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.action == 'audit':
        result = audit(args.series.resolve(), args.m)
    elif args.action == 'passage':
        result = compare_passage(args.first.resolve(), args.second.resolve(), args.index)
    else:
        result = compare_transport_grids(args.original.resolve(), args.exterior.resolve())
    write_json(args.output, result)
    print(args.output, flush=True)
