"""Reconstruct nose uptake from velocity differences between exterior OpenLB liquid cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from .. import bordel_oxygen, bordel_tip as tip, kinematics as kin, nose_strain, oxygen_study as oxygen
from ..oxygen_check import check_budget
from . import analysis as cap, study as local


CASES = ('n40_r2', 'n40_r3', 'n40_r4', 'n88_r1', 'n88_r2', 'n88_r2_w8')
FRACTIONS = (.90, .95, .99)
MASKS = local.REFERENCE / 'liquid_side_masks.npz'
RECORD = local.REFERENCE / 'liquid_side.json'


def masks_from_native(root):
    """Classify each retained velocity pair by the lesser of its two original cell fractions."""
    masks = {}
    for case in CASES:
        source = cap.flow_input(local.REFERENCE / f'{case}.npz')
        directory = root / str(source['source_run'])
        if sha(directory/'patch.json') != str(source['native_identity']):
            raise ValueError('Native patch identity differs from the retained OpenLB input')
        meta = read_json(directory/'patch.json')
        full = cap.flow_input(directory)  # checks every snapshot hash and restores its coordinates
        nx, ny, _ = meta['shape']
        cells = meta['n']*meta['ratio']
        j = np.rint((source['y_H']-full['y_H'][0])*cells).astype(int)
        if not np.allclose(source['y_H'], full['y_H'][j]) or source['min_z_clearance_cells'] < 2:
            raise ValueError('Native meridian planes or transverse coordinates differ')
        selected = []
        for k, (x, frame) in enumerate(zip(source['x_H'], meta['frames'], strict=True)):
            i = np.rint((x-full['x_H'][k, 0])*cells).astype(int)
            if not np.allclose(x, full['x_H'][k, i]):
                raise ValueError('Native axial coordinates differ')
            if not np.array_equal(full['moments'][k][i[:, None], j], source['moments'][k]):
                raise ValueError('Retained velocity moments differ from the original cells')
            raw = np.fromfile(directory/frame['file'], dtype='<f8').reshape(nx, ny, 4, 4)
            pair = raw[i[:, None], j, 1:3]
            if not np.array_equal(pair[..., 0].mean(axis=2), source['moments'][k, ..., 0]):
                raise ValueError('Phase mask does not belong to the stored velocity samples')
            quality = np.searchsorted(FRACTIONS, pair[..., 0].min(axis=2), side='right').astype(np.uint8)
            evolved = ((i >= 2) & (i < nx-2))[:, None] & ((j >= 2) & (j < ny-2))
            selected.append(quality*evolved)
        masks[case] = np.stack(selected)
    return masks


def sample_liquid(x, y, moments, quality, field, cells, fraction, shift=0):
    """Find four complete liquid interpolation stencils one grid spacing apart on each normal."""
    if shift not in (0, 1) or quality.shape != moments.shape[:2]:
        raise ValueError('Expected matching native phase masks and a zero or one-cell outward shift')
    surface = np.column_stack((field['x_H'], field['y_H']))
    normal = field['normal_xy']
    # Search in quarter-cell increments. Each accepted sample uses all four xy nodes on both z planes.
    trial = np.arange(0., np.hypot(x[-1]-x[0], y[-1]-y[0])*cells, .25)
    probes = surface[:, None] + trial[None, :, None]*normal[:, None]/cells
    i = np.searchsorted(x, probes[..., 0])-1
    j = np.searchsorted(y, probes[..., 1])-1
    inside = (i >= 0) & (i < len(x)-1) & (j >= 0) & (j < len(y)-1)
    i = np.clip(i, 0, len(x)-2)
    j = np.clip(j, 0, len(y)-2)
    corners = ((0, 0), (0, 1), (1, 0), (1, 1))
    minimum = np.minimum.reduce([quality[i+di, j+dj] for di, dj in corners])
    good = inside & (minimum >= FRACTIONS.index(fraction)+1)
    taps = 4*np.arange(4+shift)
    length = len(trial)-taps[-1]
    if length <= 0:
        raise ValueError('The native grid cannot supply four distinct samples')
    sequences = np.logical_and.reduce([good[:, t:t+length] for t in taps])
    if not sequences.any(axis=1).all():
        raise ValueError('Incomplete liquid-only coverage of the buffered cap')
    start = np.argmax(sequences, axis=1)+4*shift
    row = np.arange(len(surface))
    points = probes[row[:, None], start[:, None]+4*np.arange(4)]
    velocities = cap.interpolate(x, y, moments[..., 2:], points[..., 0], points[..., 1])
    velocities[..., 2] *= cells
    ix, iy = i[row, start], j[row, start]
    nearest = np.minimum.reduce([(x[ix+di]-surface[:, 0])*normal[:, 0]
                                 +(y[iy+dj]-surface[:, 1])*normal[:, 1] for di, dj in corners])
    return trial[start], velocities, nearest*cap.H/tip.UM


def fit_profile(sample, field, cells, centroid_speed, surface_speed, degree, anchored):
    """Fit in the centroid frame. A free fit measures velocity increments independently of surface speed."""
    if degree not in (1, 2):
        raise ValueError('Use a linear or quadratic exterior velocity fit')
    start, velocities, nearest = sample
    velocities = velocities.copy()
    velocities[..., 0] -= centroid_speed
    normal, tangent = field['normal_xy'], field['tangent_xy']
    observed = np.stack((np.sum(velocities[..., :2]*normal[:, None], axis=-1),
                         np.sum(velocities[..., :2]*tangent[:, None], axis=-1), velocities[..., 2]), axis=-1)
    offsets = np.arange(4)-1.5
    basis = np.polynomial.polynomial.polyvander(offsets, degree)
    fit = np.einsum('ij,sjc->sic', np.linalg.pinv(basis), observed)
    depth = cap.ETA*cells
    def profile(q):
        return np.einsum('spk,skc->spc', np.polynomial.polynomial.polyvander(q, degree), fit)
    outer = profile(depth[None, :]-start[:, None]-1.5)
    extrapolated_slip = (outer[:, 0, 0]-surface_speed)*cap.U
    donor_error = (np.einsum('ij,sjc->sic', basis, fit) - observed)[..., 0]
    if anchored:
        # Independently tracked normal speed fixes the intercept of the normal component only.
        distances = start[:, None]+np.arange(4)
        design = np.polynomial.polynomial.polyvander(distances, degree)[..., 1:]
        coefficients = np.einsum('sij,sj->si', np.linalg.pinv(design), observed[..., 0]-surface_speed[:, None])
        outer[..., 0] = surface_speed[:, None]+coefficients @ np.polynomial.polynomial.polyvander(depth, degree)[:, 1:].T
        donor_error = surface_speed[:, None]+np.einsum('sij,sj->si', design, coefficients)-observed[..., 0]
    resolved = (observed[:, -1, 0]-observed[:, 0, 0])*cells*cap.U/(3*cap.H)
    layer = np.argmin(abs(cap.ETA*cap.H-tip.LAYER))
    fitted = (outer[:, layer, 0]-outer[:, 0, 0])*cap.U/(cap.ETA[layer]*cap.H)
    data = dict(field, un_U0=outer[..., 0], ut_U0=outer[..., 1], duz_dz_H_U0=outer[..., 2])
    diagnostics = dict(first_um=start*cap.H/(cells*tip.UM), nearest_um=nearest, measured_s_inv=resolved,
                       fitted_s_inv=fitted, extrapolated_slip_mm_s=1000*extrapolated_slip,
                       fit_mse_mm2_s2=np.mean((1000*cap.U*donor_error)**2, axis=1))
    return data, diagnostics


def uptake(fields, age, method='normal', taper=np.inf, dr=.1):
    trajectory = tip.frames(fields, age, oxygen_spacing_um=dr)
    trajectory.has_bubble = False
    result = oxygen.do_case(trajectory, surface=True, closure=method, taper=taper)
    check_budget(result)
    area = cap.area_time(trajectory)
    flux = np.asarray(result['surface']['flux_m_s'])
    if not np.isclose(area@flux, result['regions']['sheet']['integrated_uptake_m2'], rtol=1e-7, atol=0):
        raise ValueError('Surface oxygen flux and the inventory disagree')
    return dict(tip_mm_s=float(1000*flux[0]), nose_mm_s=float(1000*np.average(flux[:40], weights=area[:40])),
                concentration_bounds=result['concentration_bounds'], inventory_error=max(result['peak_inventory_error_scaled']))


def moving_geometry(frames, stars, centre):
    xy = np.stack([np.column_stack((f['x_H'], f['y_H'])) for f in frames])
    centroid, normal_speed = [], []
    for i, frame in enumerate(frames):
        ids, weights = kin.derivative(stars, i)
        centroid.append(weights@centre[ids])
        w = np.tensordot(weights, xy[ids], axes=(0, 0))
        normal_speed.append(np.sum(w*frame['normal_xy'], axis=1))
    return np.asarray(centroid), np.asarray(normal_speed)


def estimate(samples, fields, cells, age, motion, degree=1, anchored=False, dr=.1):
    fitted, reports = [], []
    for sample, field, ub, w in zip(samples, fields, *motion, strict=True):
        f, diag = fit_profile(sample, field, cells, ub, w, degree, anchored)
        fitted.append(f)
        reports.append(diag)
    weights = nose_strain.time_weights(age, [oxygen.T1, oxygen.T2])
    data = {k: np.stack([row[k][cap.NOSE] for row in reports]) for k in reports[0]}
    def mean(a):
        return float(weights@np.trapezoid(np.asarray(a, dtype=float), cap.S[cap.NOSE], axis=1)/cap.S[cap.NOSE][-1])
    def limits(a):
        active = a[weights>0]
        return [float(active.min()), float(active.max())]
    return dict(degree=degree, anchored=anchored, oxygen_dr_um=dr,
                first_sample_um=limits(data['first_um']), nearest_donor_um=limits(data['nearest_um']),
                measured_stretch_s_inv=mean(data['measured_s_inv']), tip_measured_stretch_s_inv=float(weights@data['measured_s_inv'][:, 0]),
                measured_stretch_range_s_inv=limits(data['measured_s_inv']),
                measured_stretching_fraction=mean(data['measured_s_inv']>0),
                fitted_layer_stretch_s_inv=mean(data['fitted_s_inv']),
                free_surface_slip_rms_mm_s=np.sqrt(mean(data['extrapolated_slip_mm_s']**2)),
                donor_fit_rms_mm_s=np.sqrt(mean(data['fit_mse_mm2_s2'])), **uptake(fitted, age, dr=dr))


def original_stretch(fields, age, taper):
    """Use the original two oxygen operators to measure their normal speeds at the same nose stations."""
    tr = tip.frames(fields, age)
    knots = np.r_[oxygen.T1, age[(age>oxygen.T1) & (age<oxygen.T2)], oxygen.T2]
    rates = {method: np.zeros(2) for method in ('continuity', 'normal')}
    weight = np.zeros(2)
    for a, b in zip(knots[:-1], knots[1:], strict=True):
        left, right = tr.at(a), tr.at(b)
        dt = b-a
        w, wn = (right.xy-left.xy)/dt, (right.normal-left.normal)/dt
        for alpha in (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)):
            values, area = tip.measure(tr, left.blend(right, alpha), w, wn, dt, taper)
            weight += .5*dt*area
            for method in rates:
                rates[method] += .5*dt*area*values[method]
    return {method: dict(zip(('tip_s_inv', 'nose_s_inv'), (row/weight).tolist(), strict=True))
            for method, row in rates.items()}


def axial_cells(native, y, fields, stars, cells, fraction):
    """Read the first two adjacent eligible velocity planes ahead of the axial tip."""
    rows = []
    for (x, m, quality), f, t in zip(native, fields, stars, strict=True):
        masked = m.copy()
        masked[..., 0] = np.where(quality >= FRACTIONS.index(fraction)+1, m[..., 0], 0.)
        pair = nose_strain.axial_pair(x, y, masked, f['x_H'][0], cap.H, cap.U, fraction)
        rows.append(dict(t_star=float(t), depths_um=pair['depths_um'], ux_lab_m_s=pair['ux_lab_m_s'],
                         stretching_s_inv=-pair['normal_compression_s_inv']))
    return dict(fraction=fraction, observations=rows)


def square_case(case, masks, previous, dense=False):
    path = local.REFERENCE/f'{case}.npz'
    if sha(path) != previous['input_sha256']:
        raise ValueError('Different native velocity archive')
    src = cap.flow_input(path)
    cells = int(src['parent_n']*src['ratio'])
    stride = 1 if dense else int(src['observation_subdivisions'])
    native = list(zip(src['x_H'][::stride], src['moments'][::stride], masks[case][::stride], strict=True))
    fields = [cap.cap_frame(x, src['y_H'], m, cells)[0] for x, m, _ in native]
    stars = src['t_star'][::stride]
    age = (stars-kin.WINDOW[0])*cap.H/cap.U
    motion = moving_geometry(fields, stars, src['centroid_x_H'][::stride])
    original = [dict(f, ut_U0=f['ut_U0']-ub*f['tangent_xy'][:, 0, None], un_U0=f['un_U0']-ub*f['normal_xy'][:, 0, None])
                for f, ub in zip(fields, motion[0], strict=True)]
    taper = cap.H/int(src['parent_n']) if case.endswith('_w8') else cap.H/cells
    old = {key: uptake(original, age, key, taper) for key in ('continuity', 'normal')}
    for method, values in original_stretch(original, age, taper).items():
        old[method]['layer_stretch'] = values
    if not dense:
        published = previous['oxygen']['fixed_parent_taper' if case.endswith('_w8') else 'baseline']['methods']
        if any(abs(old[k]['nose_mm_s']-published[k]['nose_flux_mm_s']) > 1e-5 for k in old):
            raise ValueError('Paired uptake differs from the original square-duct study')
    main = case == 'n88_r2' and not dense
    configs = [(p, 0) for p in (FRACTIONS if main else (.90,))]
    if main:
        configs.append((.90, 1))
    runs = []
    for fraction, shift in configs:
        samples = [sample_liquid(x, src['y_H'], m, q, f, cells, fraction, shift)
                   for (x, m, q), f in zip(native, fields, strict=True)]
        variants = [(1, False, .1), (2, False, .1), (1, True, .1), (2, True, .1)]
        if main and fraction == .9 and shift == 0:
            variants.append((1, False, .05))
        for degree, anchored, dr in variants:
            runs.append(dict(fraction=fraction, offset_cells=shift,
                             **estimate(samples, fields, cells, age, motion, degree, anchored, dr)))
    axial = [axial_cells(native, src['y_H'], fields, stars, cells, phi) for phi in (.90, .99)] if main else []
    return dict(case=case, native_sha256=previous['input_sha256'], dx_um=cap.H/(cells*tip.UM),
                frames=len(fields), original=old, liquid_only=runs, axial_cells=axial)


def bordel_case(start):
    cells = max(tip.LEVELS)
    offsets = (start-tip.UB*tip.TIMES/(cap.H/cells)) % 1
    native = [tip.native_moments(cells, offset) for offset in offsets]
    frames = [cap.cap_frame(x, y, m, cells)[0] for x, y, m in native]
    motion = moving_geometry(frames, tip.TIMES*cap.U/cap.H, np.zeros(len(frames)))
    rows = []
    for fraction in (.90, .99):
        # The two analytical z planes have identical phase fractions by reflection.
        samples = [sample_liquid(x, y, m, np.searchsorted(FRACTIONS, m[..., 0], side='right'),
                                 f, cells, fraction) for (x, y, m), f in zip(native, frames, strict=True)]
        for degree in (1, 2):
            for anchored in (False, True):
                rows.append(dict(fraction=fraction, **estimate(samples, frames, cells, tip.TIMES, motion, degree, anchored)))
    return dict(offset=float(start), liquid_only=rows)


def square_job(task):
    previous, dense = task
    with np.load(MASKS) as masks:
        return square_case(previous['name'], masks, previous, dense)


def study(workers):
    history = local.REFERENCE/'summary.json'
    previous = {row['name']: row for row in read_json(history)['cases']}
    tasks = [(previous[name], False) for name in CASES]+[(previous['n88_r2'], True)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        square = list(pool.map(square_job, tasks))
        benchmarks = list(pool.map(bordel_case, tip.PHASES[::4]))
    return dict(source_sha256=sha(Path(__file__)), phase_masks_sha256=sha(MASKS),
                local_grid_study_sha256=sha(history), bordel_oxygen_sha256=sha(bordel_oxygen.RECORD),
                minimum_liquid_fractions=list(FRACTIONS), oxygen_D_m2_s=oxygen.D,
                flux_window_s=[oxygen.T1, oxygen.T2], measured_nose_arc_um=80.,
                normalization='Oxygen flux divided by the initial concentration difference, mm/s. '
                              'Positive normal strain denotes stretching into the liquid.',
                square_cases=square, bordel_controls=benchmarks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-runs', type=Path, help='Also regenerate the individual-cell phase masks from OpenLB snapshots')
    parser.add_argument('--output', type=Path, help='Write a fresh record. By default replay and verify the archived record.')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.raw_runs is not None:
        raw = masks_from_native(args.raw_runs)
        with np.load(MASKS) as saved:
            if set(raw) != set(saved.files) or not all(np.array_equal(v, saved[k]) for k, v in raw.items()):
                raise SystemExit('Liquid phase masks differ from the original OpenLB cells')
    record = study(args.workers)
    if args.output:
        write_json(args.output, record)
    elif not nose_strain.matches_record(record, read_json(RECORD)):
        raise SystemExit('Liquid-side velocities or oxygen uptake differ from the saved study')
    for row in record['square_cases']:
        print(row['case'], row['frames'], 'frames; nose uptake (mm/s)',
              {m: round(r['nose_mm_s'], 4) for m, r in row['original'].items()},
              'liquid-only', round(row['liquid_only'][0]['nose_mm_s'], 4))
