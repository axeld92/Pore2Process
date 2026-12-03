"""Dissolved oxygen in surface-following liquid columns and the closed-cell uptake balance."""
import ctypes
from functools import lru_cache
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from pore2process_demo.io import sha
from . import PROTOCOL, carrier
from .surface import H, U, REGIONS, THETA, oxygen


@lru_cache(maxsize=1)
def solver():
    source = Path(__file__).with_name('layers.cpp')
    carrier.BUILD.mkdir(parents=True, exist_ok=True)
    lib = carrier.BUILD/f'layers-{sha(source)[:16]}.so'
    if not lib.exists():
        with TemporaryDirectory(dir=carrier.BUILD) as temp:
            output = Path(temp)/lib.name
            subprocess.run(['c++', '-std=c++17', '-O3', '-fPIC', '-shared', str(source), '-o', str(output)], check=True)
            output.replace(lib)
    fn = ctypes.CDLL(str(lib)).advance_layers
    arr = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
    fn.argtypes = [ctypes.c_int]*3+[arr]*5+[ctypes.c_double]*3+[arr]*2
    fn.restype = ctypes.c_int
    return fn


def layers(time, area, curvature, gaussian, wall, dr_um=.1, depth_um=8., dt_us=1.):
    if not (dr_um > 0 and depth_um >= 3*dr_um and dt_us > 0 and np.all(np.diff(time)>0)):
        raise ValueError('Invalid normal grid or time step')
    inputs = [np.ascontiguousarray(a, dtype=float) for a in (time, area, curvature, gaussian, wall)]
    nt, nf = area.shape
    if len(time) != nt or any(a.shape != (nt, nf) for a in inputs[2:]) or np.min(area) <= 0:
        raise ValueError('Inconsistent material surface geometry')
    mass, d = np.empty((nt, nf)), np.empty(6)
    code = solver()(nt, nf, round(depth_um/dr_um), *inputs, oxygen.D, depth_um*1e-6, dt_us*1e-6, mass, d)
    if code or not np.isfinite(mass).all() or d[0] > 1e-10:
        raise ValueError(f'Invalid oxygen layer metric, concentration or balance (code {code})')
    return mass, dict(maximum_relative_column_budget=d[0], maximum_outer_concentration=d[1],
                      concentration_bounds=[min(0., d[2]), d[3]], normal_extent_um=(d[4:]*1e6).tolist())


def planar_mass(time, area):
    """Exact thin planar layer with a piecewise-linear material area history."""
    stretch = area/area[0]
    tau = np.cumsum(np.diff(time)[:, None]*(stretch[1:]**2+stretch[1:]*stretch[:-1]+stretch[:-1]**2)/3, axis=0)
    return np.vstack([np.zeros(area.shape[1]), 2*area[0]*np.sqrt(oxygen.D*tau/np.pi)])


def triangle_quadrature(order):
    """Equal-area centroids of the order² subtriangles in one reference triangle."""
    points = []
    for i in range(order):
        for j in range(order-i):
            points.append(((i+1/3)/order, (j+1/3)/order))
            if i+j < order-1:
                points.append(((i+2/3)/order, (j+2/3)/order))
    uv = np.array(points)
    return np.column_stack((1-uv.sum(axis=1), uv))


def weights(vertices, faces, nose, limits, corner_degrees, order, individual=False):
    """Disjoint geographical regions, plus the historical meridian wall-film strip for a cross-check."""
    triangles = vertices[faces]
    counts = np.zeros((len(REGIONS)+1+(8 if individual else 0), len(faces)))
    for bary in triangle_quadrature(order):
        p = np.einsum('j,fjk->fk', bary, triangles)
        x, y, z = p.T
        az = np.arctan2(z, y)
        angle = np.arctan2(np.minimum(np.abs(y), np.abs(z)), np.maximum(np.abs(y), np.abs(z)))
        is_nose = x >= np.interp(az, THETA, nose, period=2*np.pi)
        shoulder = (x > limits[1]) & ~is_nose
        rear = x < limits[0]
        body = ~(is_nose | shoulder | rear)
        wall = angle < np.deg2rad(corner_degrees)
        groups = [is_nose, shoulder, body & wall, body & ~wall, rear,
                  (x >= .1) & (x <= .3) & (y < 0) & (abs(z) < .05*abs(y))]
        if individual:
            side = np.floor((az+np.pi/4)/(np.pi/2)).astype(int)%4
            corner = np.floor(az/(np.pi/2)).astype(int)%4
            groups.extend(body & wall & (side == i) for i in range(4))
            groups.extend(body & ~wall & (corner == i) for i in range(4))
        counts += np.stack(groups)
    fractions = counts/order**2
    if not np.allclose(fractions[:len(REGIONS)].sum(axis=0), 1.):
        raise ValueError('Regional coverage has gaps or overlaps')
    return fractions


def account(surface, mass, corner_degrees=PROTOCOL['wall_sector_half_angle_deg'],
            body_fraction=PROTOCOL['body_cross_section_fraction'], nose_m_s=PROTOCOL['nose_flux_mm_s']*1e-3,
            order=PROTOCOL['regional_quadrature_order']):
    time = surface.stars*H/U
    middle = int(np.argmin(abs(time-oxygen.T1)))
    if abs(time[middle]-oxygen.T1) > 1e-14:
        raise ValueError('The surface timeline must include the flux reporting interval')
    start = time[middle]
    span = time[-1]-start
    area_time = np.zeros(len(REGIONS)+1+8)
    incoming = np.zeros_like(area_time)
    area_times_gap = np.zeros(len(REGIONS))
    which = PROTOCOL['body_sensitivity_fractions'].index(body_fraction)
    for j in range(middle, len(time)-1):
        positions = .5*(surface.vertices[j+1]+surface.vertices[j])
        w = weights(positions, surface.tri,
                    .5*(surface.nose_x[j+1]+surface.nose_x[j]),
                    .5*(surface.body_limits[j+1, which]+surface.body_limits[j, which]), corner_degrees, order, True)
        patch_time = .5*(surface.area[j]+surface.area[j+1])*(time[j+1]-time[j])
        nearest_wall = (.5-abs(positions[surface.tri].mean(axis=1)[:, 1:]).max(axis=1))*H
        area_time += w @ patch_time
        area_times_gap += w[:len(REGIONS)] @ (patch_time*nearest_wall)
        incoming += w @ (mass[j+1]-mass[j])
    raw_total = (mass[-1]-mass[middle]).sum()
    if not np.isclose(incoming[:len(REGIONS)].sum(), raw_total, rtol=1e-11, atol=0):
        raise ValueError('Regional oxygen fluxes do not close the whole-surface budget')
    meridian = incoming[5]/area_time[5]
    intake, exposure = incoming[:len(REGIONS)].copy(), area_time[:len(REGIONS)]
    intake[0] = nose_m_s*exposure[0]
    volume = 4*H**3
    holdup = float(np.trapezoid(surface.holdup[middle:], time[middle:])/span)
    liquid = holdup*volume
    m1, m2 = mass[middle].sum(), mass[middle].sum()+intake.sum()
    if not 0 < m1 < m2 < liquid:
        raise ValueError('Bulk liquid oxygen inventory outside the unit cell capacity')
    liquid_rate = -np.log1p(-(m2-m1)/(liquid-m1))/span
    rows = {name: dict(area_mm2=at/span*1e6, mean_flux_mm_s=1e3*q/at, mean_distance_to_nearest_wall_um=1e6*gap/at,
                       conductance_m3_s=q/span, fraction=q/intake.sum())
            for name, at, q, gap in zip(REGIONS, exposure, intake, area_times_gap, strict=True)}
    four = dict(wall_film=(incoming[6:10]/intake[2]).tolist(), corners=(incoming[10:14]/intake[3]).tolist())
    if not all(np.isclose(sum(parts), 1.) for parts in four.values()):
        raise ValueError('The four individual face or corner contributions do not close')
    return dict(regions=rows, split_within_each_body_region=four,
                total_area_mm2=exposure.sum()/span*1e6, total_conductance_m3_s=intake.sum()/span,
                cell_volume_m3=volume, liquid_volume_m3=liquid, liquid_holdup=holdup,
                area_per_cell_volume_m_inv=exposure.sum()/(span*volume),
                mean_bulk_saturation=[m1/liquid, m2/liquid], mean_flux_mm_s=1000*intake.sum()/exposure.sum(),
                kLa_total_volume_s_inv=holdup*liquid_rate, kLa_liquid_volume_s_inv=liquid_rate,
                initial_0_to_0p1ms_unprescribed_nose_total_s_inv=-holdup*np.log1p(-m1/liquid)/start,
                initial_driving_force_total_s_inv=intake.sum()/(span*volume),
                unadjusted_nose_mm_s=1000*incoming[0]/exposure[0], meridian_wall_film_mm_s=1000*meridian,
                fitted_nose_dose_minus_computed_m3=intake[0]-incoming[0],
                unadjusted_inventory_at_end_m3=float(mass[-1].sum()))
