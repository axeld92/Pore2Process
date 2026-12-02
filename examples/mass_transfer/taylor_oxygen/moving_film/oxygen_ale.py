"""Conservative space–time finite volumes following a moving gas–liquid meridian."""
from dataclasses import dataclass, fields
import numpy as np

from ..bubble_patches.transport import Grid
from ..bubble_patches.study import overlap


def cross(a, b):
    return a[..., 0]*b[..., 1] - a[..., 1]*b[..., 0]


def dot(a, b):
    return a[..., 0]*b[..., 0] + a[..., 1]*b[..., 1]


def clockwise(a):
    return np.stack((a[..., 1], -a[..., 0]), axis=-1)


@dataclass
class Frame:
    xy: np.ndarray                 # gas-surface vertices; common translating or inertial frame
    normal: np.ndarray             # direction of each outward liquid column
    u_side: np.ndarray             # physical velocity at streamwise faces / normal centres
    u_outer: np.ndarray            # physical velocity at streamwise centres / normal faces
    span_div: np.ndarray           # physical d(u_z)/dz at cell centres
    kz: np.ndarray                 # spanwise interface curvature in 1/m
    body_x: np.ndarray             # gas vertex coordinates relative to the gas centroid

    def blend(self, other, t):
        if self is other or t <= 0:
            return self
        if t >= 1:
            return other
        def interpolate(name):
            left = getattr(self,name)
            return left+t*(getattr(other,name)-left)
        return Frame(*(interpolate(k.name) for k in fields(self)))


@dataclass
class Trajectory:
    times: np.ndarray
    frames: list[Frame]
    n: np.ndarray
    join: int
    source: str
    width: float = 400e-6
    has_bubble: bool = True

    def at(self, t):
        if t < self.times[0]-1e-13 or t > self.times[-1]+1e-13:
            raise ValueError("Oxygen time falls outside moving-interface data")
        i = np.clip(np.searchsorted(self.times,t,side="right")-1,0,len(self.times)-2)
        w = (t-self.times[i])/(self.times[i+1]-self.times[i])
        return self.frames[i].blend(self.frames[i+1], np.clip(w,0,1))

    def freeze(self, when):
        frame = self.at(when)
        return Trajectory(np.array([self.times[0],self.times[-1]]),[frame,frame],self.n,
                          self.join,self.source,self.width,self.has_bubble)


def strip_volume(xy, normal, centres, widths):
    """Exact area of each bilinear quadrilateral per metre of central-plane span."""
    chord = np.diff(xy, axis=0)
    bend = np.diff(normal, axis=0)
    direction = .5*(normal[1:]+normal[:-1])
    return widths*(cross(chord,direction)[:,None] + centres*cross(bend,direction)[:,None])


class Operator:
    """Reuse the static oxygen face fluxes with ALE-relative liquid volume rates."""

    def __init__(self, f, w, wn, dt, edges, join, d, closure, taper, gas_active, normal_order, cross_metric):
        self.join_index = join
        self.ns, self.nn = len(f.xy)-1, len(edges)-1
        self.dn = np.diff(edges)
        nc = .5*(edges[1:]+edges[:-1])
        self.normal_order = normal_order
        self.cross_metric = cross_metric
        self.ncc = np.diff(nc)
        self.gas_active = gas_active
        a = np.diff(f.xy,axis=0)
        b = np.diff(f.normal,axis=0)
        nh = .5*(f.normal[1:]+f.normal[:-1])
        xy_width = a[:,None,:]+edges[None,:,None]*b[:,None,:]
        n_vector = -clockwise(xy_width)
        area_n = np.linalg.norm(n_vector,axis=2)
        jac_n = cross(xy_width,nh[:,None,:])
        if jac_n.min() <= 0:
            raise ValueError("Moving interface-normal grid has inverted cells")
        self.volume = strip_volume(f.xy,f.normal,nc,self.dn)
        self.previous_volume = strip_volume(f.xy-.5*dt*w,f.normal-.5*dt*wn,nc,self.dn)
        self.next_volume = strip_volume(f.xy+.5*dt*w,f.normal+.5*dt*wn,nc,self.dn)
        self.dvdt = (self.next_volume-self.previous_volume)/dt
        # The average velocity of both edge endpoints dotted with the midpoint
        # face vector is the exact swept area per unit time for straight
        # vertex paths. The volume derivative is independently computed above.
        s_vector = clockwise(f.normal)[:,None,:]*self.dn[:,None]
        side_w = w[:,None,:]+nc[None,:,None]*wn[:,None,:]
        nface_w = .5*((w[1:]+w[:-1])[:,None,:] + edges[None,:,None]*(wn[1:]+wn[:-1])[:,None,:])
        swept_s = dot(side_w,s_vector)
        swept_n = dot(nface_w,n_vector)
        sweep_scale = max(np.abs(swept_s).max(),np.abs(swept_n).max(),np.abs(self.dvdt).max(),1e-30)
        sweep_error = np.abs(self.dvdt-np.diff(swept_s,axis=0)-np.diff(swept_n,axis=1))
        self.gcl_absolute = sweep_error.max()
        self.gcl = self.gcl_absolute/sweep_scale
        self.gcl_fraction = np.max(dt*sweep_error/self.volume)
        self.qs = dot(f.u_side,s_vector)-swept_s
        raw = dot(f.u_outer,n_vector)-swept_n
        self.raw_residual = raw[:,0]/area_n[:,0]
        self.mesh_normal_gas = swept_n[:,0]/area_n[:,0]
        self.mesh_tangent_gas = dot(w,clockwise(f.normal))/np.linalg.norm(f.normal,axis=1)
        self.qz = f.span_div*self.volume
        if closure == "continuity":
            self.qn = np.zeros_like(raw)
            self.qn[:,1:] = -np.cumsum(self.dvdt+np.diff(self.qs,axis=0)+self.qz,axis=1)
        elif closure == "normal":
            # Subtract only the observed flux mismatch at the gas. A finite
            # taper returns exactly to the measured absolute velocity at its
            # edge. Infinite taper is the old uniform normal-increment control.
            weight = np.ones_like(edges) if np.isinf(taper) else np.maximum(1-edges/taper,0.)
            self.qn = raw - self.raw_residual[:,None]*weight*area_n
            self.qn[:,0] = 0.
            self.qz = -self.dvdt-np.diff(self.qs,axis=0)-np.diff(self.qn,axis=1)
        else:
            raise ValueError("Unknown liquid velocity reconstruction")
        self.normal_correction = (self.qn-raw)/area_n
        self.span_correction = self.qz/self.volume-f.span_div
        # Compressive strain is positive, matching u_n - w_n = -a*n.
        # Sample across a fixed physical oxygen-layer depth on every grid.
        strain_face = 1+np.argmin(abs(edges[1:]-.8e-6))
        self.layer_strain = -self.qn[:,strain_face]/(area_n[:,strain_face]*edges[strain_face])
        self.gas_area = area_n[:,0]
        self.skew = np.abs(dot(xy_width,nh[:,None,:]))/(area_n*np.linalg.norm(nh,axis=1)[:,None])
        # Two-point gradients use actual perpendicular spacing. The remaining
        # off-diagonal metric coefficient is monitored through mesh skew.
        kn_metric = d*area_n**2/jac_n
        self.kn = kn_metric[:,1:-1]/np.diff(nc)
        self.kgas = 2*kn_metric[:,0]/self.dn[0] if gas_active else np.zeros(self.ns)
        centre_delta = .5*(a[1:]+a[:-1])[:,None,:] + nc[None,:,None]*.5*(b[1:]+b[:-1])[:,None,:]
        face_jac = cross(centre_delta,f.normal[1:-1,None,:])
        if face_jac.min() <= 0:
            raise ValueError("Nonpositive perpendicular distance between streamwise cells")
        self.ks = d*self.dn*np.sum(f.normal[1:-1]**2,axis=1)[:,None]/face_jac
        self.cross_n = d*dot(xy_width[:,1:-1],nh[:,None,:])/jac_n[:,1:-1]
        self.cross_s = d*self.dn*dot(centre_delta,f.normal[1:-1,None,:])/face_jac
        j0, j1 = cross(a,nh)[:,None], cross(b,nh)[:,None]
        weighted_n = nc+j1*self.dn**2/(12*(j0+j1*nc))
        z_metric_faces = 1+f.kz[:,None]*edges
        mean_z_metric = 1+f.kz[:,None]*weighted_n
        if min(z_metric_faces.min(),mean_z_metric.min())<=0:
            raise ValueError("Out-of-plane normal tube has crossed its focal point")
        self.weight_lo = z_metric_faces[:,:-1]/mean_z_metric
        self.weight_hi = z_metric_faces[:,1:]/mean_z_metric
        out = (np.maximum(self.qs[1:],0)+np.maximum(-self.qs[:-1],0)+
               np.maximum(self.qn[:,1:],0)+np.maximum(-self.qn[:,:-1],0)+np.maximum(self.qz,0))
        if normal_order == 2:
            # Limited traces on a normal face can draw more mass than the
            # donor average. Bound the one-sided factor by the ratio between
            # the trace distance and the nearest possible upstream centre.
            widths = self.dn
            left = np.r_[widths[0]/2, self.ncc]
            right = np.r_[self.ncc,widths[-1]/2]
            out += (np.maximum(self.qn[:,1:],0)*widths/(2*left)+
                    np.maximum(-self.qn[:,:-1],0)*widths/(2*right))
        out[:,0] += self.weight_lo[:,0]*self.kgas
        extra_weight = .5 if cross_metric else 0.
        out[:,:-1] += (self.weight_hi[:,:-1]+extra_weight)*self.kn
        out[:,1:] += (self.weight_lo[:,1:]+extra_weight)*self.kn
        out[:-1] += (1+extra_weight)*self.ks
        out[1:] += (1+extra_weight)*self.ks
        self.dt_max = .75/np.max(out/np.minimum(self.previous_volume,self.next_volume))

    def rates(self, c, fresh):
        rate,gas,budget = Grid.rates(self,c,fresh)
        forward = np.diff(c,axis=1)/self.ncc
        back = np.empty_like(forward)
        back[:,0] = (c[:,0]-1)/(self.dn[0]/2) if self.gas_active else 0.
        back[:,1:] = forward[:,:-1]
        j = self.join_index
        q = self.qn[:,1:-1]
        extra = np.zeros_like(q)
        if self.cross_metric:
            # Skew diffusion terms from the inverse coordinate metric. Keep
            # each correction below half the two-point flux so concentration
            # remains monotone at sharp fronts without clipping its values.
            cs = np.zeros_like(c)
            cs[1:-1] = .5*(c[2:]-c[:-2])
            cs[-1] = c[-1]-c[-2]
            nterm = self.cross_n*(self.dn[1:]*cs[:,:-1]+self.dn[:-1]*cs[:,1:])/(2*self.ncc)
            nbound = .5*self.kn*abs(c[:,:-1]-c[:,1:])
            extra = np.clip(nterm,-nbound,nbound)
            budget[10] += extra[:,j-1].sum()
            cn = np.empty_like(c)
            cn[:,:-1] = .5*(back+forward)
            cn[:,-1] = .5*forward[:,-1]
            sterm = .5*self.cross_s*(cn[1:]+cn[:-1])
            sbound = .5*self.ks*abs(c[1:]-c[:-1])
            side = np.clip(sterm,-sbound,sbound)
            rate[:-1] -= side/self.volume[:-1]
            rate[1:] += side/self.volume[1:]
        # Piecewise-linear donor traces on the nonuniform normal mesh.
        # The limiter preserves one-sided values at extrema, including first
        # contact with oxygen-free liquid. There is no concentration clipping.
        if self.normal_order == 2:
            same_direction = np.signbit(back) == np.signbit(forward)
            slope = np.zeros_like(c)
            slope[:,:-1] = np.where(same_direction,np.sign(forward)*np.minimum(abs(forward),abs(back)),0.)
            slope *= .5*self.dn
            extra += q*np.where(q>=0,slope[:,:-1],-slope[:,1:])
        rate[:,:-1] -= extra/self.volume[:,:-1]
        rate[:,1:] += extra/self.volume[:,1:]
        donor = np.where(self.qn[:,j]>=0,c[:,j-1],c[:,j])
        original = self.kn[:,j-1]*(c[:,j-1]-c[:,j])+self.qn[:,j]*donor
        budget[1] += extra[:,j-1].sum()
        budget[2] += (abs(original+extra[:,j-1])-abs(original)).sum()
        return rate,gas,budget


def area_fractions(state, area, width, bubble):
    if not bubble:
        return {"sheet":np.ones_like(area)}
    s = np.r_[0.,np.cumsum(area)]
    low, high = np.interp([.30,.10],state.body_x[::-1]/width,s[::-1])
    return {"nose":overlap(s,0,.20*width)/area, "wall_film":overlap(s,low,high)/area,
            "whole_strip":np.ones_like(area)}


def run(tr, *, d=2e-9, begin=1e-4,end=2e-4, closure="continuity",taper=np.inf,
        fresh=0.,gas_active=True,step_factor=.125,normal_order=2,cross_metric=True,surface=False):
    """Advance conserved oxygen mass on a moving control volume; the gas faces are material."""
    nominal = step_factor*(tr.n[1]-tr.n[0])**2/d
    if normal_order not in (1,2):
        raise ValueError("Normal advection order must be 1 or 2")
    cuts = [0.,begin,end,*[v for v in tr.times if 1e-12<v<end-1e-12 and abs(v-begin)>1e-12]]
    cuts = np.array(sorted(cuts))
    f0 = tr.at(0.)
    vol0 = strip_volume(f0.xy,f0.normal,.5*(tr.n[1:]+tr.n[:-1]),np.diff(tr.n))
    mass = fresh*vol0
    initial_mass = mass.copy()
    ledger = np.zeros(11)
    residuals = np.zeros(3)
    lo = hi = fresh
    gcl = gcl_absolute = gcl_fraction = skew = change = max_courant = 0.
    region_stats = {}
    region_surface_raw = {}
    transect = np.zeros((5,len(f0.xy)-1))
    correction = np.zeros(5)
    steps = 0
    min_dt,max_dt = np.inf,0.
    for t0,t1 in zip(cuts,cuts[1:]):
        left,right = tr.at(t0),tr.at(t1)
        duration = t1-t0
        w = (right.xy-left.xy)/duration
        wn = (right.normal-left.normal)/duration
        def geometry(fraction,dt):
            state = left.blend(right,fraction)
            return state,Operator(state,w,wn,dt,tr.n,tr.join,d,closure,taper,gas_active,normal_order,cross_metric)
        # Endpoint and midpoint estimates bound the prescribed substeps;
        # check the outgoing weight again at each actual time step.
        trial = min(nominal,duration)
        limits = [geometry(alpha,trial)[1].dt_max for alpha in (0,.5,1.)]
        nsteps = max(1,int(np.ceil(duration/min(nominal,.96*min(limits))-1e-12)))
        dt = duration/nsteps
        for k in range(nsteps):
            state,op = geometry((k+.5)/nsteps,dt)
            if dt > op.dt_max*(1+1e-8):
                raise ValueError("Moving-mesh CFL criterion exceeded")
            c0 = mass/op.previous_volume
            r1,j1,l1 = op.rates(c0,fresh)
            provisional = mass+dt*op.volume*r1
            c1 = provisional/op.next_volume
            r2,j2,l2 = op.rates(c1,fresh)
            mass += .5*dt*op.volume*(r1+r2)
            c = mass/op.next_volume
            lo = min(lo,float(c.min()),float(c1.min()))
            hi = max(hi,float(c.max()),float(c1.max()))
            if not np.isfinite(c).all() or lo < -5e-10 or hi > 1+5e-10:
                raise ValueError(f"Unbounded moving-mesh concentration {lo:.5g}, {hi:.5g}")
            ledger += .5*dt*(l1+l2)
            m = mass-initial_mass
            j = tr.join
            fine = m[:,:j].sum()-ledger[0]+ledger[1]+ledger[3:6].sum()
            bulk = m[:,j:].sum()-ledger[1]+ledger[6:10].sum()
            residuals = np.maximum(residuals,np.abs([fine,bulk,fine+bulk]))
            gcl = max(gcl,op.gcl)
            gcl_absolute = max(gcl_absolute,op.gcl_absolute)
            gcl_fraction = max(gcl_fraction,op.gcl_fraction)
            skew = max(skew,float(op.skew.max()))
            change = max(change,float(np.abs(op.next_volume/vol0-1).max()))
            max_courant = max(max_courant,dt/op.dt_max*.75)
            min_dt, max_dt = min(min_dt,dt),max(max_dt,dt)
            steps += 1
            if t0 >= begin-1e-13:
                frac = area_fractions(state,op.gas_area,tr.width,tr.has_bubble)
                for name,weights in frac.items():
                    area = weights*op.gas_area
                    entry = region_stats.setdefault(name,np.zeros(7))
                    entry += dt*np.array([area.sum(), weights@(.5*(j1+j2)),
                                          area@(op.raw_residual**2),area@abs(op.raw_residual),
                                          area@(op.mesh_normal_gas**2),area@op.layer_strain,
                                          area@(op.layer_strain**2)])
                    prior = region_surface_raw.setdefault(name,0.)
                    region_surface_raw[name] = max(prior,float(np.max(np.abs(op.raw_residual[weights>0]))))
                correction[0] += dt*np.sum(op.normal_correction[:,1:j+1]**2)/ (op.ns*j)
                correction[1] += dt*np.mean(op.span_correction**2)
                correction[2] += dt*np.mean(op.mesh_tangent_gas**2)
                correction[3] += dt*np.mean(op.mesh_normal_gas**2)
                correction[4] += dt*density_mean(op.raw_residual,op.gas_area)
                if surface:
                    med_s = np.cumsum(op.gas_area)-.5*op.gas_area
                    med_x = .5*(state.body_x[1:]+state.body_x[:-1])
                    transect += dt*np.stack((op.gas_area,.5*(j1+j2),op.gas_area*op.raw_residual**2,
                                             op.gas_area*med_s/tr.width,op.gas_area*med_x/tr.width))
    scale = vol0.sum() if fresh>0 or not gas_active else ledger[0]
    if not scale>0:
        raise ValueError("Cannot normalize inventory closure")
    span = end-begin
    regions = {}
    for name,(at,jint,r2,ra,w2,strain,strain2) in region_stats.items():
        regions[name] = dict(mean_flux_m_s=float(jint/at),mean_arclength_m=float(at/span),
                             integrated_uptake_m2=float(jint), raw_residual_rms_m_s=float(np.sqrt(r2/at)),
                             raw_residual_mean_abs_m_s=float(ra/at), raw_residual_peak_m_s=region_surface_raw[name],
                             grid_normal_speed_rms_m_s=float(np.sqrt(w2/at)),
                             near_surface_compressive_strain_mean_s_inverse=float(strain/at),
                             near_surface_compressive_strain_rms_s_inverse=float(np.sqrt(strain2/at)))
    result = dict(regions=regions,steps=steps,dt_range_s=[min_dt,max_dt],normal_advection_order=normal_order,
                limit_skew_diffusion=cross_metric,
                peak_total_step_weight=max_courant,
                peak_gcl_residual_scaled=float(gcl),peak_gcl_residual_m2_s=float(gcl_absolute),
                peak_gcl_error_fraction_of_cell_volume=float(gcl_fraction),max_mesh_skew_cosine=skew,
                peak_relative_cell_volume_change=change,concentration_bounds=[lo,hi],
                budgets_m2=ledger.tolist(),initial_fine_mass_m2=float(initial_mass[:,:tr.join].sum()),
                initial_bulk_mass_m2=float(initial_mass[:,tr.join:].sum()),
                final_fine_mass_m2=float(mass[:,:tr.join].sum()),final_bulk_mass_m2=float(mass[:,tr.join:].sum()),
                budget_scale_m2=float(scale),peak_inventory_error_scaled=(residuals/scale).tolist(),
                fine_velocity_projection_rms_m_s=float(np.sqrt(correction[0]/span)),
                lateral_velocity_divergence_projection_rms_s_inverse=float(np.sqrt(correction[1]/span)),
                gas_mesh_tangent_rms_m_s=float(np.sqrt(correction[2]/span)),
                gas_mesh_normal_rms_m_s=float(np.sqrt(correction[3]/span)),
                gas_raw_residual_signed_mean_m_s=float(correction[4]/span))
    if surface:
        at = transect[0]
        result["surface"] = dict(station_fraction=(np.arange(len(at))+.5)/len(at),
                                 mean_arclength_coordinate_over_H=transect[3]/at,
                                 mean_centroid_axial_coordinate_over_H=transect[4]/at,
                                 flux_m_s=transect[1]/at,raw_mismatch_rms_m_s=np.sqrt(transect[2]/at))
    return result


def density_mean(values, weights):
    return float(np.sum(values*weights)/np.sum(weights))
