"""Sample Bordel's hemispherical cap on the Cartesian grids used for the OpenLB nose."""
import argparse
from pathlib import Path
from tempfile import TemporaryFile

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from ..carrier_audit.extract import interpolate
from . import nose_strain, oxygen_ale, oxygen_study
from .nose_refinement import analysis as cap


HERE = Path(__file__).resolve().parent
RECORD = HERE / 'reference/bordel_tip.json'
ARTICLE = 'https://doi.org/10.1016/j.ces.2024.119949'
COMPANION = 'https://github.com/SergioBordel/Taylor/blob/dd5b0c1c26afb9934d610cd2527228ba89d1607f/pyTaylor3.py'
UM = 1e-6
RC, US = 1e-3, 0.1                         # Fig. 1, tube radius and mean liquid speed
MU, SIGMA = 0.00089, 0.07199               # companion defaults for water at 25 °C
UB = US / (1 - 1.29*(3*MU*US/SIGMA)**(2/3))  # Eqs. 77–78, Ca based on US
RF = RC / (1 + 1.286*(3*MU*UB/SIGMA)**(2/3)) # Eqs. 3 and 5, Ca based on UB
AXIAL_SPEED = 2*US - UB
PARABOLIC = US / RC**2
LEVELS = (40, 64, 80, 88, 120, 160, 176)
PHASES = np.arange(32)/32
LAYER = 0.8*UM
TIMES = np.linspace(0, oxygen_study.T2, 9)  # native observations every 25 µs
CAP_KEYS = ('x_H', 'y_H', 'normal_xy', 'tangent_xy', 'curvature_z_H', 'wall_distance_H',
            's_H', 'ut_U0', 'un_U0', 'duz_dz_H_U0')


def polar_flow(r, cosine, sine_sq):
    """Bubble-frame radial velocity and u_theta/sin(theta), including the axis limit."""
    radial = cosine*(AXIAL_SPEED*(1-RF/r) - 2*PARABOLIC*(r**2-RF**5/r**3)*sine_sq)
    angular_over_sine = AXIAL_SPEED*(RF/(2*r)-1) + PARABOLIC/2*(4*r**2+RF**5/r**3)*sine_sq
    return radial, angular_over_sine


def velocity(x, y, z):
    """Cartesian liquid velocity in m/s from Eqs. 8–9 and 24–30 of the journal version."""
    r = np.sqrt(x*x + y*y + z*z)
    cosine = x/r
    sine_sq = (y*y + z*z)/r**2
    radial, angular = polar_flow(r, cosine, sine_sq)
    transverse = (radial + angular*cosine)/r
    return np.stack((radial*cosine-angular*sine_sq, transverse*y, transverse*z), axis=-1)


def exact_stretch(s, depth, *, secant):
    """Positive for normal stretching. The face operator measures u_r(d)/d, the raw stencil du_r/dr."""
    theta = np.asarray(s)/RF
    r = RF + depth
    if secant:
        radial_factor = r + RF + RF**2/r + RF**3/r**2 + RF**4/r**3
        axial = AXIAL_SPEED/r
    else:
        radial_factor = 2*r + 3*RF**5/r**4
        axial = AXIAL_SPEED*RF/r**2
    return np.cos(theta)*(axial - 2*PARABOLIC*radial_factor*np.sin(theta)**2)


def native_moments(n, offset):
    """Four native meridian planes of a translating cap in its instantaneous body coordinates."""
    h = cap.H/n
    arc_end, depth = cap.S[-1]*cap.H, cap.ETA[-1]*cap.H
    sag = RF*(1-np.cos(arc_end/RF))
    x = RF + (np.arange(-int(np.ceil(sag/h))-7, int(np.ceil(max(depth, 20*UM)/h))+8)+offset)*h
    y = (np.arange(-int(np.ceil(arc_end*(1+depth/RF)/h))-7, 8)+.5)*h
    xx, yy = np.meshgrid(x, y, indexing='ij')
    def marker(z):
        distance = np.sqrt(xx**2+yy**2+z**2)-RF
        return .5*(1+np.tanh(2*distance/(4*h)))

    # Symmetry makes the velocities in x,y even and the velocity in z odd in z.
    u = velocity(xx, yy, h/2)/cap.U
    moments = np.stack((marker(h/2), marker(3*h/2), u[..., 0], u[..., 1], 2*u[..., 2]), axis=-1)
    return x/cap.H, y/cap.H, moments


def unmasked_field(field, x, y, moments, n):
    """Same contour and grid, permitting the smooth mathematical continuation into gas-side cells."""
    normal, tangent = field['normal_xy'], field['tangent_xy']
    xy = np.column_stack((field['x_H'], field['y_H']))
    points = xy[:, None] + normal[:, None]*cap.ETA[None, :, None]
    values = interpolate(x, y, moments[..., 2:], points[..., 0], points[..., 1])
    return dict(field, ut_U0=np.sum(values[..., :2]*tangent[:, None], axis=-1),
                un_U0=np.sum(values[..., :2]*normal[:, None], axis=-1), duz_dz_H_U0=values[..., 2]*n)


def liquid_side_tip(x, y, moments, n, pair):
    """One-sided derivative of axial speed and extrapolated transverse slopes, using liquid centres only."""
    h = cap.H/n
    distance = x*cap.H-RF
    i = np.argmin(abs(distance-pair['depths_um'][0]*UM))
    j = np.searchsorted(y, 0.)
    band = moments[i:i+3, j-1:j+1]
    if band.shape[:2] != (3, 2) or np.min(band[..., 0]) < .9:
        raise ValueError('Three consecutive liquid planes must support the one-sided tip check')
    ux = cap.U*band[..., 2].mean(axis=1)
    transverse = -cap.U/h*(band[:, 1, 3]-band[:, 0, 3]+band[..., 4].mean(axis=1))
    # A quadratic axial speed gives slopes at two neighbouring half steps.
    # The transverse slopes are already located at the native axial planes.
    offset = (np.array([0., LAYER])-distance[i])/h
    slopes = np.diff(ux)/h
    return dict(one_sided_direct_s_inv=slopes[0]+(offset-.5)*(slopes[1]-slopes[0]),
                one_sided_transverse_s_inv=transverse[0]+offset*(transverse[1]-transverse[0]))


def sample(n, offset):
    x, y, moments = native_moments(n, offset)
    field = cap.cap_frame(x, y, moments, n)[0]
    exact_tip = np.array([[RF/cap.H, 0.]])
    direct, transverse, support = nose_strain.strain_field(
        x, y, moments, exact_tip, np.array([[1., 0.]]), n, cap.H, cap.U, np.array([0., .8, 20.]), 1.)
    pair = nose_strain.axial_pair(x, y, moments, RF/cap.H, cap.H, cap.U, .9)
    midpoint = np.mean(pair['depths_um'])*UM
    raw = {'raw_direct': -direct[0], 'raw_transverse': -transverse[0], 'minimum_donor_phi': support[0],
           'liquid_pair_stretch': -pair['normal_compression_s_inv'], 'liquid_pair_depth_um': midpoint/UM,
           'liquid_pair_error_percent': 100*(-pair['normal_compression_s_inv']/exact_stretch(0, midpoint, secant=False)-1),
           'tip_position_error_um': (field['x_H'][0]*cap.H-RF)/UM}
    raw.update(liquid_side_tip(x, y, moments, n, pair))
    return field, unmasked_field(field, x, y, moments, n), raw


def exact_field():
    theta = cap.S*cap.H/RF
    normal = np.column_stack((np.cos(theta), -np.sin(theta)))
    tangent = np.column_stack((normal[:, 1], -normal[:, 0]))
    r = RF+cap.ETA[None, :]*cap.H
    radial, angular = polar_flow(r, np.cos(theta[:, None]), np.sin(theta[:, None])**2)
    span_div = (radial+angular*np.cos(theta[:, None]))/r
    return dict(x_H=RF*normal[:, 0]/cap.H, y_H=RF*normal[:, 1]/cap.H, normal_xy=normal, tangent_xy=tangent,
                s_H=cap.S, curvature_z_H=np.full_like(theta, cap.H/RF), wall_distance_H=np.full_like(theta, np.inf),
                ut_U0=angular*np.sin(theta[:, None])/cap.U, un_U0=radial/cap.U, duz_dz_H_U0=span_div*cap.H/cap.U)


def frames(fields, times, *, oxygen_spacing_um=.1):
    """Use the same face-velocity adapter and 2 µm nose segments as the moving-bubble case."""
    data = {key: np.stack([field[key] for field in fields]) for key in CAP_KEYS}
    with TemporaryFile(suffix='.npz') as source:
        np.savez(source, **data, age_s=times, station_fraction=cap.S/cap.S[-1],
                 eta_H=cap.ETA, H_m=cap.H, U0_m_s=cap.U)
        source.seek(0)
        return oxygen_study.carrier_trajectory(source, oxygen_spacing_um)


def measure(tr, state, w, wn, duration, h):
    """Apply both production reconstructions; read their normal speed per layer depth in 1/s."""
    result = {}
    for method in ('continuity', 'normal'):
        op = oxygen_ale.Operator(state, w, wn, duration, tr.n, tr.join, oxygen_study.D, method, h, True, 2, True)
        # The first cell covers s=0..2 µm. The production nose spans s=0..80 µm.
        area = op.gas_area[:40]
        result[method] = np.array([-op.layer_strain[0], -np.average(op.layer_strain[:40], weights=area)])
    return result, np.array([area[0], area.sum()])


def metric_summary(values):
    values = np.asarray(values)
    return {key: function(values, axis=0).tolist() for key, function in
            (('mean', np.mean), ('min', np.min), ('max', np.max))}


def summarize(records):
    return {key: metric_summary([record[key] for record in records]) for key in records[0]}


def stationary(n, offsets=PHASES):
    samples = [sample(n, offset) for offset in offsets]
    result = {}
    for label, column in (('liquid_donors', 0), ('smooth_extension', 1)):
        tr = frames([s[column] for s in samples], np.linspace(0, oxygen_study.T2, len(samples)))
        readings = [measure(tr, f, np.zeros_like(f.xy), np.zeros_like(f.normal), TIMES[1], cap.H/n)[0]
                    for f in tr.frames]
        result[label] = summarize(readings)
        if column == 0:
            result['tip_by_offset_s_inv'] = {k: [float(entry[k][0]) for entry in readings] for k in readings[0]}
    result['raw_velocity_checks'] = summarize([s[2] for s in samples])
    return result


def moving(n, start_phases, times=TIMES):
    """Fixed laboratory lattice, cap translating at UB. Average over the original 0.10–0.20 ms window."""
    h = cap.H/n
    tracked, prescribed = [], []
    for start in start_phases:
        offsets = (start - UB*times/h) % 1
        tr = frames([cap.cap_frame(*native_moments(n, offset), n)[0] for offset in offsets], times)
        readings, fixed, lengths = [], [], []
        for j in range(len(times)//2, len(times)-1):
            left, right = tr.frames[j:j+2]
            dt = times[j+1]-times[j]
            w, wn = (right.xy-left.xy)/dt, (right.normal-left.normal)/dt
            # Two-point Gauss quadrature in each of the evenly spaced observation intervals.
            for alpha in (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)):
                state = left.blend(right, alpha)
                rates, length = measure(tr, state, w, wn, dt, h)
                readings.append(rates)
                lengths.append(length*dt)
                # This steady cap translates rigidly. In its frame the true mesh speed is zero.
                fixed.append(measure(tr, state, np.zeros_like(w), np.zeros_like(wn), dt, h)[0])
        for collection, values in ((tracked, readings), (prescribed, fixed)):
            collection.append({key: np.average([r[key] for r in values], weights=lengths, axis=0)
                               for key in values[0]})
    result = summarize(tracked)
    result['tip_by_initial_offset_s_inv'] = {key: [float(row[key][0]) for row in tracked] for key in tracked[0]}
    result['tip_compression_count'] = {key: sum(int(row[key][0] < 0) for row in tracked) for key in tracked[0]}
    result['known_motion'] = summarize(prescribed)
    return result


def study():
    arc = np.arange(1., 80., 2.)*UM
    truth = exact_stretch(arc, LAYER, secant=True)
    exact = exact_field()
    tr = frames([exact]*3, np.linspace(0, oxygen_study.T2, 3))
    f = tr.frames[0]
    control, _ = measure(tr, f, np.zeros_like(f.xy), np.zeros_like(f.normal), TIMES[1], cap.H/176)
    dependencies = (cap.__file__, nose_strain.__file__, oxygen_study.__file__, oxygen_ale.__file__,
                    cap.kin.__file__, HERE.parent/'carrier_audit/extract.py', HERE.parent/'bubble_patches/study.py',
                    HERE.parent/'bubble_patches/transport.py')
    return dict(source_sha256=sha(Path(__file__)),
                dependencies_sha256={str(Path(p).relative_to(HERE.parent)): sha(p) for p in dependencies},
                paper=ARTICLE, companion_water_defaults=COMPANION,
                tube_radius_m=RC, mean_liquid_speed_m_s=US,
                water_viscosity_Pa_s=MU, surface_tension_N_m=SIGMA, bubble_speed_m_s=UB, front_radius_m=RF,
                signed_quantity='Positive = normal stretching. Production rates are u_normal(0.8 µm)/0.8 µm in the interface frame.',
                locations=['first 2 µm tip segment', 'first 80 µm of cap'],
                reference=dict(surface_tip_s_inv=float(exact_stretch(0., 0., secant=False)),
                               layer_s_inv=[float(truth[0]), float(truth.mean())], raw_depths_um=[0., .8, 20.],
                               raw_tip_s_inv=exact_stretch(0, np.array([0., .8, 20.])*UM, secant=False).tolist(),
                               exact_face_control_s_inv={k: v.tolist() for k, v in control.items()}),
                grid_offsets_in_cells=PHASES.tolist(), moving_initial_offsets_in_cells=PHASES.tolist(),
                moving_snapshot_interval_s=TIMES[1], moving_reporting_window_s=[oxygen_study.T1, oxygen_study.T2],
                grids=[dict(n=n, spacing_um=cap.H/n/UM, stationary=stationary(n),
                            moving=moving(n, PHASES)) for n in LEVELS],
                finer_sampling_controls=[dict(spacing_um=cap.H/n/UM, liquid_donors=stationary(n)['liquid_donors'])
                                         for n in (500, 1000, 2000)],
                half_snapshot_interval_finest=moving(176, PHASES, np.linspace(0, oxygen_study.T2, 17)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write a fresh record at this path. Default verifies the retained record.')
    args = parser.parse_args()
    result = study()
    if args.output:
        write_json(args.output, result)
    elif not nose_strain.matches_record(result, read_json(RECORD)):
        raise SystemExit('Bordel tip sampling differs from the retained benchmark')
    print('Reference tip stretching at 0.8 µm:', result['reference']['layer_s_inv'][0], '1/s')
    for row in result['grids']:
        print(f"{row['spacing_um']:.3f} µm, moving tip, 1/s: "
              f"continuity {row['moving']['continuity']['mean'][0]:.2f}, normal {row['moving']['normal']['mean'][0]:.2f}")
