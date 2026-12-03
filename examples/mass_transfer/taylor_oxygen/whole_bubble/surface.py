"""Track material patches over a closed gas surface in a periodic square duct."""
from dataclasses import dataclass

import numpy as np
import pyvista as pv

from pore2process_demo.io import read_json, sha
from ..moving_film import carrier, kinematics, oxygen_study as oxygen
from . import PROTOCOL


H, U = oxygen.H, oxygen.U0
THETA = np.linspace(0., 2*np.pi, 65)[:-1]
REGIONS = ('nose', 'front_shoulder', 'wall_film', 'corners', 'rear_cap')
NOSE_LENGTH_H = PROTOCOL['nose_length_um']*1e-6/H


def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


class Frame:
    def __init__(self, path, n, centre, ub):
        data = np.memmap(path, mode='r', dtype='<f8', shape=(4*n, n, n, 4))
        closest = round(centre)
        field = np.roll(data, 2*n-closest, axis=0)
        self.n = n
        self.start = np.array([(-2*n-(centre-closest))/n, .5/n-.5, .5/n-.5])
        self.phi = field[..., 0]
        self.grad = np.stack(np.gradient(self.phi, 1/n, edge_order=2), axis=-1)
        self.vel = field[..., 1:]/(.36/n)
        self.vel[..., 0] -= ub
        self.cross_section = (1-self.phi).sum(axis=(1, 2))/n**2
        self.holdup = 1-self.cross_section.sum()/(4*n)
        self.x = self.start[0]+np.arange(4*n)/n

    def at(self, points, what):
        grid = (points-self.start)*self.n
        upper = np.array(self.phi.shape)-1
        if np.any(grid < -1e-7) or np.any(grid > upper+1e-7):
            raise ValueError('Surface probe outside the measured OpenLB field')
        grid = np.clip(grid, 0., upper)
        base = np.minimum(grid.astype(int), upper-1)
        part = grid-base
        phi = np.zeros(len(points))
        grad = np.zeros_like(points)
        velocity = np.zeros_like(points)
        support = np.zeros(len(points))
        for i, j, k in CORNERS:
            w = ((part[:, 0] if i else 1-part[:, 0])*(part[:, 1] if j else 1-part[:, 1])
                 *(part[:, 2] if k else 1-part[:, 2]))
            ids = (base[:, 0]+i, base[:, 1]+j, base[:, 2]+k)
            value = self.phi[ids]
            phi += w*value
            if what == 'normal':
                grad += w[:, None]*self.grad[ids]
            if what == 'velocity':
                valid = w*(value > .5)
                velocity += valid[:, None]*self.vel[ids]
                support += valid
        if what == 'velocity':
            if support.min() <= 1e-12:
                raise ValueError('No liquid velocity donor at the moving surface')
            velocity /= support[:, None]
        return phi, grad, velocity

    def liquid_velocity(self, p, phase, gradient, offset):
        # Project to this observation's own surface before interpolating its donor velocities.
        # The time-interpolated surface can fall inside the gas of an adjacent observation.
        for _ in range(12):
            length = np.linalg.norm(gradient, axis=1)
            normal = gradient/length[:, None]
            correction = (phase-.5)/length
            if np.max(abs(correction)) < 2e-8:
                return self.at(p+(offset+1e-9)*normal, 'velocity')[2]
            p = p-correction[:, None]*normal
            phase, gradient, _ = self.at(p, 'normal')
        raise ValueError('Velocity could not be located on a native gas surface')


CORNERS = tuple(np.ndindex(2, 2, 2))


class Timeline:
    def __init__(self, time, frames, velocity_depth_um=0.):
        self.time, self.frames = time, frames
        self.offset = velocity_depth_um*1e-6/H

    def bracket(self, t):
        i = int(np.clip(np.searchsorted(self.time, t, side='right')-1, 0, len(self.time)-2))
        dt = self.time[i+1]-self.time[i]
        return self.frames[i], self.frames[i+1], float(np.clip((t-self.time[i])/dt, 0, 1)), dt

    def at(self, t, p, what):
        first, last, f, dt = self.bracket(t)
        sample = 'phi' if what == 'phi' else 'normal'
        a, grad, _ = first.at(p, sample)
        vel = first.liquid_velocity(p, a, grad, self.offset) if what == 'velocity' else 0.
        phit = 0.
        if first is not last:
            b, grad2, _ = last.at(p, sample)
            vel2 = last.liquid_velocity(p, b, grad2, self.offset) if what == 'velocity' else 0.
            phit = (b-a)/dt
            a, grad, vel = a+f*(b-a), grad+f*(grad2-grad), vel+f*(vel2-vel)
        if what == 'phi':
            return a
        length = np.linalg.norm(grad, axis=1)
        if length.min() < .01:
            raise ValueError('Indeterminate interface normal')
        normal = grad/length[:, None]
        if what == 'velocity':
            speed = -phit/length
            return vel+normal*(speed-np.sum(vel*normal, axis=1))[:, None]
        return a, normal, length

    def project(self, t, p):
        for _ in range(12):
            phase, normal, length = self.at(t, p, 'normal')
            error = (phase-.5)/length
            if np.max(abs(error)) < 2e-8:
                return p, normal
            p = p-error[:, None]*normal
        raise ValueError('Material surface projection did not converge')

    def radial(self, t, directions, audit=False):
        # Start inside the gas. Each ray ends inside the square duct at its last liquid cell centre.
        n = self.frames[0].n
        upper = np.minimum(1.6, (.5-.5/n)/np.maximum(np.max(abs(directions[:, 1:]), axis=1), 1e-10))
        lower = np.zeros_like(upper)
        if np.any(self.at(t, upper[:, None]*directions, 'phi') <= .5):
            raise ValueError('A ray does not surround the entire bubble')
        if audit:
            prev = self.at(t, lower[:, None]*directions, 'phi') > .5
            crossings = np.zeros_like(upper, dtype=int)
            for f in np.linspace(0, 1, 2*n+1)[1:]:
                current = self.at(t, (f*upper)[:, None]*directions, 'phi') > .5
                crossings += prev != current
                prev = current
            if np.any(crossings != 1):
                raise ValueError('The initial gas surface is not single-valued on the measured rays')
        for _ in range(26):
            mid = .5*(lower+upper)
            liquid = self.at(t, mid[:, None]*directions, 'phi') > .5
            upper = np.where(liquid, mid, upper)
            lower = np.where(liquid, lower, mid)
        return (.5*(lower+upper))[:, None]*directions

    def nose_cut(self, t):
        angle, az = np.meshgrid(np.linspace(0., .51, 41), THETA)
        directions = np.stack((np.cos(angle), np.sin(angle)*np.cos(az), np.sin(angle)*np.sin(az)), axis=-1)
        pts = self.radial(t, directions.reshape(-1, 3)).reshape(directions.shape)
        arc = np.cumsum(np.pad(np.linalg.norm(np.diff(pts, axis=1), axis=2), ((0, 0), (1, 0))), axis=1)
        if np.min(arc[:, -1]) < NOSE_LENGTH_H:
            raise ValueError('The physical 80 µm nose cut is outside the traced meridian')
        return np.array([np.interp(NOSE_LENGTH_H, s, x) for s, x in zip(arc, pts[..., 0], strict=True)])

    def body_cut(self, t, fraction):
        def limits(frame):
            area = frame.cross_section
            threshold = fraction*area.max()
            indices = np.flatnonzero(area >= threshold)
            if np.any(np.diff(indices) != 1):
                raise ValueError('Disconnected body at the requested cross-section cut')
            i, j = indices[[0, -1]]
            return np.array([np.interp(threshold, area[i-1:i+1], frame.x[i-1:i+1]),
                             np.interp(threshold, area[j:j+2][::-1], frame.x[j:j+2][::-1])])
        a, b, f, _ = self.bracket(t)
        return (1-f)*limits(a)+f*limits(b)


def load_frames(folder):
    rec = read_json(folder/'volumes.json')
    n, rows = rec['n'], rec['frames']
    stars = np.array([r['t_star'] for r in rows])
    centres = np.unwrap(np.array([r['centre_x_lu'] for r in rows])*np.pi/(2*n))*(2*n/np.pi)
    frames = []
    for i, (r, centre) in enumerate(zip(rows, centres, strict=True)):
        file = folder/r['file']
        if sha(file) != r['sha256']:
            raise ValueError('Full OpenLB field hash differs')
        ids, w = kinematics.derivative(stars, i)
        frames.append(Frame(file, n, centre, w@centres[ids]/n))
    return Timeline(stars-kinematics.WINDOW[0], frames)


def terminal(n):
    rec = read_json(carrier.NATIVE/f'reference/series_n{n}.json')
    folder = carrier.RUNS/rec['source_run']
    row = rec['frames'][-1]
    data = np.memmap(folder/'hydro.bin', mode='r', dtype='<f8', shape=(4*n, n, n, 4))
    ref = np.fromfile(folder/row['filename'], dtype='<f8').reshape(4*n, n, 4, 4)
    if sha(folder/row['filename']) != row['sha256'] or not np.array_equal(data[:, :, n//2-2:n//2+2], ref):
        raise ValueError('Terminal field and archived meridian differ')
    stars = np.array([r['t_star'] for r in rec['frames']])
    centres = np.unwrap(np.array([r['centre_x_lattice'] for r in rec['frames']])*np.pi/(2*n))*(2*n/np.pi)
    idx, w = kinematics.derivative(stars, len(stars)-1)
    frame = Frame(folder/'hydro.bin', n, centres[-1], w@centres[idx]/n)
    return Timeline(np.array([0., oxygen.T2*U/H]), [frame, frame]), sha(folder/'hydro.bin')


def geometry(tri, pts, normals):
    p, q = pts[tri], normals[tri]
    e1, e2 = p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]
    n1, n2 = q[:, 1]-q[:, 0], q[:, 2]-q[:, 0]
    cross = np.cross(e1, e2)
    norm = np.linalg.norm(cross, axis=1)
    face = cross/norm[:, None]
    if np.min(np.sum(face*q.mean(axis=1), axis=1)) <= 0:
        raise ValueError('A material triangle has turned over')
    k1 = np.sum((np.cross(n1, e2)+np.cross(e1, n2))*face, axis=1)/norm
    k2 = np.sum(np.cross(n1, n2)*face, axis=1)/norm
    wall = .5-np.max(np.abs(p[:, :, 1:]), axis=(1, 2))
    volume = np.sum(p[:, 0]*cross)/6
    return .5*norm*H**2, k1/H, k2/H**2, wall*H, volume


@dataclass
class Surface:
    stars: np.ndarray
    vertices: np.ndarray
    tri: np.ndarray
    area: np.ndarray
    curvature: np.ndarray
    gaussian: np.ndarray
    wall: np.ndarray
    gas_volume_H3: np.ndarray
    holdup: np.ndarray
    nose_x: np.ndarray
    body_limits: np.ndarray


def track(flow, subdivision=4, step_us=10., audit=True, velocity_depth_um=0.):
    flow = Timeline(flow.time, flow.frames, velocity_depth_um)
    start, split, end = 0., oxygen.T1*U/H, oxygen.T2*U/H
    # Merge rounded native times that are practically coincident with a reporting endpoint.
    knots = [start, split, end]
    knots.extend(t for t in flow.time if start < t < end and min(abs(t), abs(t-split), abs(t-end)) > 1e-4)
    knots = sorted(set(knots))
    stars = np.r_[start, np.concatenate([np.linspace(a, b, max(1, int(np.ceil((b-a)*H/U/(step_us*1e-6)-1e-10)))+1)[1:]
                                         for a, b in zip(knots[:-1], knots[1:], strict=True)])]
    mesh = pv.Icosphere(radius=1., nsub=subdivision)
    directions = unit(np.asarray(mesh.points, dtype=float))
    tri = mesh.faces.reshape(-1, 4)[:, 1:].copy()
    points = flow.radial(0., directions, audit)
    vertices, moments, holdup = [], [], []
    for i, t in enumerate(stars):
        if i:
            old = stars[i-1]
            dt = t-old
            mid, _ = flow.project(old+.5*dt, points+.5*dt*flow.at(old, points, 'velocity'))
            points = points+dt*flow.at(old+.5*dt, mid, 'velocity')
        points, normals = flow.project(t, points)
        vertices.append(points)
        moments.append(geometry(tri, points, normals))
        a, b, f, _ = flow.bracket(t)
        holdup.append((1-f)*a.holdup+f*b.holdup)
    # Region cuts use measured geometry, independent of tangential motion of the material triangles.
    nose = [flow.nose_cut(t) for t in knots] if flow.frames[0] is not flow.frames[-1] else [flow.nose_cut(0.)]*len(knots)
    cuts = np.stack([np.interp(stars, knots, v) for v in np.asarray(nose).T], axis=1)
    limits = np.array([[flow.body_cut(t, f) for f in PROTOCOL['body_sensitivity_fractions']] for t in stars])
    return Surface(stars, np.stack(vertices), tri, *[np.asarray(col) for col in zip(*moments, strict=True)],
                   np.asarray(holdup), cuts, limits)
