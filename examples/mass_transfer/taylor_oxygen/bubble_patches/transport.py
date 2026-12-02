"""Conservative finite volumes in arclength and distance into the liquid.

All face flow rates and volumes refer to one metre of span. At the central
symmetry plane the spanwise velocity and concentration slope vanish, while
their derivatives need not. The caller supplies spanwise velocity divergence
and both surface curvatures. Local variation of the concentration profile
across the span enters only through the distance to the curved interface.
"""
from dataclasses import dataclass
import numpy as np


def normal_edges(spacing, join, depth, outer_spacing):
    """Put a shared face exactly at the fine/coarse boundary."""
    if not 0 < spacing < outer_spacing or not 0 < join < depth:
        raise ValueError("Invalid normal-grid geometry")
    fine = np.linspace(0, join, round(join / spacing) + 1)
    if not np.isclose(fine[1] / spacing, 1.):
        raise ValueError("Fine spacing must divide the specified layer depth")
    outer = np.linspace(join, depth, int(np.ceil((depth-join) / outer_spacing - 1e-12)) + 1)
    return np.r_[fine, outer[1:]], len(fine)-1


@dataclass
class Grid:
    s: np.ndarray
    n: np.ndarray
    join_index: int
    diffusivity: float
    curvature_s: np.ndarray       # at streamwise faces
    curvature_z: np.ndarray       # at streamwise centres
    velocity_t: np.ndarray        # at tangent-flow faces and normal centres
    span_divergence: np.ndarray   # physical d(u_z)/dz at cell centres
    imposed_normal_velocity: np.ndarray | None = None

    def __post_init__(self):
        self.ds, self.dn = np.diff(self.s), np.diff(self.n)
        self.ns, self.nn = len(self.ds), len(self.dn)
        self.nc = .5*(self.n[:-1]+self.n[1:])
        ks_c = .5*(self.curvature_s[1:]+self.curvature_s[:-1])
        metric = 1 + ks_c[:, None]*self.nc
        metric_s_face = 1 + self.curvature_s[:, None]*self.nc
        metric_n_face = 1 + ks_c[:, None]*self.n
        metric_z = 1 + self.curvature_z[:, None]*self.nc
        if min(metric_s_face.min(), metric_n_face.min(), metric_z.min()) <= 0:
            raise ValueError("Normal-coordinate lines cross inside the patch")
        self.volume = self.ds[:, None]*metric*self.dn
        # Streamwise face width per unit span is the cell's normal depth.
        self.qs = self.velocity_t*self.dn
        self.qz = self.span_divergence*self.volume
        self.qn = np.zeros((self.ns, self.nn+1))
        # Surface-normal velocity is zero on the material interface. Integrate
        # continuity outwards, retaining the measured transverse expansion.
        self.qn[:, 1:] = -np.cumsum(np.diff(self.qs, axis=0)+self.qz, axis=1)
        if self.imposed_normal_velocity is not None:
            # Sensitivity using the measured normal velocity increment instead.
            # Close the same volume balance by making the lateral flux the residual.
            self.qn = self.imposed_normal_velocity*self.ds[:, None]*metric_n_face
            if np.any(self.qn[:, 0] != 0.):
                raise ValueError("The gas surface must be impermeable to liquid")
            self.qz = -np.diff(self.qs, axis=0)-np.diff(self.qn, axis=1)
        divergence = np.diff(self.qs, axis=0)+np.diff(self.qn, axis=1)+self.qz
        face_scale = max(np.abs(self.qs).max(), np.abs(self.qn).max(), 1e-30)
        if np.abs(divergence).max() > 1e-11*face_scale:
            raise ValueError("Patch flow fails volume conservation")
        self.normal_velocity = self.qn/(self.ds[:, None]*metric_n_face)
        self.kn = self.diffusivity*self.ds[:, None]*metric_n_face[:, 1:-1]/np.diff(self.nc)
        self.kgas = 2*self.diffusivity*self.ds/self.dn[0]
        centre_distances = .5*(self.ds[:-1]+self.ds[1:])
        self.ks = (self.diffusivity*self.dn /
                   (centre_distances[:, None]*metric_s_face[1:-1]))
        # If c varies across z solely through interface distance, the
        # additional D*d²c/dz² term is D*kz/(1+kz*n)*dc/dn. Integrate with
        # the true normal-tube area/volume, then charge the difference from
        # the midplane normal flux explicitly to the two lateral faces.
        weighted_n = self.nc + ks_c[:, None]*self.dn**2/(12*metric)
        mean_z_metric = 1 + self.curvature_z[:, None]*weighted_n
        z_metric_faces = 1 + self.curvature_z[:, None]*self.n
        self.weight_lo = z_metric_faces[:, :-1]/mean_z_metric
        self.weight_hi = z_metric_faces[:, 1:]/mean_z_metric
        out = (np.maximum(self.qs[1:], 0) + np.maximum(-self.qs[:-1], 0) +
               np.maximum(self.qn[:, 1:], 0) + np.maximum(-self.qn[:, :-1], 0) +
               np.maximum(self.qz, 0))
        out[:, 0] += self.weight_lo[:, 0]*self.kgas
        out[:, :-1] += self.weight_hi[:, :-1]*self.kn
        out[:, 1:] += self.weight_lo[:, 1:]*self.kn
        out[:-1] += self.ks
        out[1:] += self.ks
        self.dt_max = .8 / np.max(out/self.volume)

    def rates(self, c, fresh):
        """Return dc/dt and signed gas, join and external oxygen rates."""
        fs = np.empty((self.ns+1, self.nn))
        fn = np.empty((self.ns, self.nn+1))
        fs[1:-1] = (self.qs[1:-1]*np.where(self.qs[1:-1] >= 0, c[:-1], c[1:]) +
                    self.ks*(c[:-1]-c[1:]))
        fs[0] = self.qs[0]*np.where(self.qs[0] >= 0, fresh, c[0])
        fs[-1] = self.qs[-1]*np.where(self.qs[-1] <= 0, fresh, c[-1])
        fn[:, 0] = self.kgas*(1-c[:, 0])
        fn[:, 1:-1] = self.kn*(c[:, :-1]-c[:, 1:])
        fn[:, -1] = 0.
        # The central-plane advective lateral flux uses the same c for either
        # sign since concentration is symmetric to first order across z=0.
        lateral = self.qz*c + (1-self.weight_lo)*fn[:, :-1] - (1-self.weight_hi)*fn[:, 1:]
        j = self.join_index
        join_diffusion = fn[:, j].sum()
        fn[:, 1:-1] += self.qn[:, 1:-1]*np.where(self.qn[:, 1:-1] >= 0, c[:, :-1], c[:, 1:])
        fn[:, -1] += self.qn[:, -1]*np.where(self.qn[:, -1] <= 0, fresh, c[:, -1])
        dc = (-np.diff(fs,axis=0)-np.diff(fn,axis=1)-lateral)/self.volume
        # Positive external components leave the indicated fine/bulk volume.
        # Each sign is kept so an internal transfer cannot masquerade as external loss.
        budget = np.array([fn[:, 0].sum(), fn[:, j].sum(), np.abs(fn[:, j]).sum(),
                           -fs[0, :j].sum(), fs[-1, :j].sum(), lateral[:, :j].sum(),
                           -fs[0, j:].sum(), fs[-1, j:].sum(), lateral[:, j:].sum(), fn[:, -1].sum(),
                           join_diffusion])
        return dc, fn[:, 0], budget


def solve(grid, end, begin, max_step, fresh=0.):
    """SSP RK2 with a common face flux in adjacent control volumes."""
    if not 0 <= fresh <= 1 or not 0 < begin < end:
        raise ValueError("Invalid initial or sampling conditions")
    c = np.full((grid.ns, grid.nn), float(fresh))
    c_initial = c.copy()
    budget = np.zeros(11)
    section = np.zeros(grid.ns)
    minimum, maximum = fresh, fresh
    peak_residual = np.zeros(3)
    phase_steps, dts = [], []
    for start, stop in ((0., begin), (begin, end)):
        steps = int(np.ceil((stop-start)/min(max_step, grid.dt_max)-1e-12))
        steps = max(steps, 1)
        dt = (stop-start)/steps
        phase_steps.append(steps)
        dts.append(dt)
        for _ in range(steps):
            change, source, ledger = grid.rates(c, fresh)
            stage = c + dt*change
            change2, source2, ledger2 = grid.rates(stage, fresh)
            c = .5*(c + stage + dt*change2)
            minimum = min(minimum, float(c.min()), float(stage.min()))
            maximum = max(maximum, float(c.max()), float(stage.max()))
            if not np.isfinite(minimum+maximum) or not np.isfinite(c).all():
                raise ValueError("Nonfinite patch concentration")
            budget += .5*dt*(ledger+ledger2)
            if start == begin:
                section += .5*dt*(source+source2)
            inventory = (c-c_initial)*grid.volume
            m_fine = inventory[:, :grid.join_index].sum()
            m_bulk = inventory[:, grid.join_index:].sum()
            gas, join = budget[:2]
            fine_balance = m_fine - gas + join + budget[3:6].sum()
            bulk_balance = m_bulk - join + budget[6:10].sum()
            peak_residual = np.maximum(peak_residual,
                                       np.abs([fine_balance, bulk_balance, fine_balance+bulk_balance]))
    if minimum < -2e-12 or maximum > 1+2e-12:
        raise ValueError(f"Patch concentration outside physical bounds: {minimum}, {maximum}")
    inventory = (c-c_initial)*grid.volume
    gas, join, gross_join = budget[:3]
    scale = grid.volume.sum() if fresh == 1 else gas
    if scale <= 0:
        raise ValueError("Unsaturated liquid should absorb oxygen")
    return dict(final=c, section_flux=section/((end-begin)*grid.ds),
                steps=phase_steps, dt_s=dts, min_c=minimum, max_c=maximum,
                gas_supply_m2=float(gas), join_net_m2=float(join), join_gross_m2=float(gross_join),
                fine_gain_m2=float(inventory[:, :grid.join_index].sum()),
                bulk_gain_m2=float(inventory[:, grid.join_index:].sum()),
                join_diffusive_m2=float(budget[10]),join_advective_m2=float(join-budget[10]),
                fine_boundary_out_m2=budget[3:6].tolist(),bulk_boundary_out_m2=budget[6:10].tolist(),
                balance_scale_m2=float(scale),peak_balance_residual_per_scale=(peak_residual/scale).tolist())
