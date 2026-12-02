# Oxygen uptake at the bubble nose and wall film

This calculation follows the lower central meridian of a frozen OpenLB Taylor bubble from the front stagnation point to the middle of its body. It reports local oxygen flux per interfacial area and per initial concentration difference in m/s. The area used for each local integral corresponds to a 1 µm ribbon along that meridian. The liquid-side calculation uses the actual surface and velocity profiles from the [carrier audit](../carrier_audit/) and the [declared physical and numerical settings](protocol.toml).

## Reproduction

Run these commands from the project root. The retained meridian profiles include the physical-scaling information and allow the oxygen runs to be repeated with the repository's Python environment.

```sh
source scripts/env.sh
uv run python -m examples.mass_transfer.taylor_oxygen.bubble_patches.study controls
uv run python -m examples.mass_transfer.taylor_oxygen.bubble_patches.study bubble
uv run python -m examples.mass_transfer.taylor_oxygen.bubble_patches.check
```

The two study commands print separate directories under `results/mass_transfer/taylor_oxygen/bubble_patches/runs/`. To audit the new calculations, pass their `summary.json` files to the checker as `--controls PATH --patches PATH`. The default checker reads the [retained analytical controls](reference/controls.json) and [moving-bubble results](reference/patches.json). Each run also writes the full final concentration field and time-averaged surface flux. The [N32 surface flux](reference/surface_n32.csv) and [mean final concentration profiles](reference/profiles_n32.csv) are retained as compact figure data.

## Local transport model

The OpenLB carrier supplies the interface, its two principal curvatures, signed bubble-frame tangential velocity and transverse velocity gradient. A separate finite-volume scalar grid follows the curved surface in arclength $s$ and distance $n$ into the liquid. The same solver advances the planar plug-flow and fixed-sphere controls. It uses a second-order strong-stability-preserving Runge–Kutta update, donor-cell advection, and molecular diffusion from neighbouring concentrations and face conductances. Step size scales as $0.125\Delta n^2/D$ and is reduced when needed to keep the combined advective and diffusive outgoing rate below 0.8 of a cell inventory per step. Concentration bounds are inspected at every intermediate and completed step.

Each cell has meridional metric $h_s=1+\kappa_s n$. The fine inner and coarser outer liquid share one advective and diffusive face flux at 1.6 µm. Stored oxygen is calculated separately in each region. The reported budgets use signed outward flux in the order [upstream, downstream, lateral] for the fine region and [upstream, downstream, lateral, outer edge] for the bulk region. A given negative boundary term is an oxygen inflow. Net and gross exchange across the join are retained.

The interfacial concentration is fixed at saturation, and liquid starts oxygen-free. There is zero solvent penetration at the gas, and symmetry sets the tangential section flux to zero at the tip. Baseline computations preserve the extracted signed tangential flow and spanwise expansion, $\partial u_z/\partial z$. Integrating local volume continuity from the gas gives the normal volume flux at every face. An alternative keeps the measured normal-velocity increment $u_n(s,n)-u_n(s,0)$ and assigns the remaining volume flux to the spanwise direction. Both choices give exact discrete volume balance. At open patch boundaries fresh liquid entering the strip carries zero dissolved oxygen, outgoing liquid carries the local concentration, and the external diffusive flux is zero. The saturated control sets both the internal and incoming liquid to unity.

The central plane uses symmetry for spanwise oxygen advection. For spanwise diffusion it retains the concentration variation caused by the local curvature of the surface. This follows from integrating normal diffusion with both $1+\kappa_s n$ and $1+\kappa_z n$ in the area and volume factors. The difference from the strictly two-dimensional meridional normal flux is charged to the lateral budget. Tangential variation of the concentration profile in the transverse direction is unresolved. The sampled liquid extends 12 µm into the wall film or bulk; all carrier meridians cover this distance. The measured wall clearance enters the carrier calculation, and changing the outer oxygen depth tests truncation of the liquid domain.

## Interpretation

The nose average covers $0\leq s/H\leq0.20$. The wall-film average spans $0.10\leq x/H\leq0.30$ forward of the gas centroid. Both fluxes are averaged from 0.10 to 0.20 ms after exposing the whole initially stripped liquid strip to the gas. This is a transient absorption experiment. The analytical plug control separately checks spatial exposure in established tangential flow. Its comparison uses the open-inlet, closed-wall finite-film solution including axial diffusion. The spherical control checks both principal curvatures against the analytical transient flux from a constant-radius sphere.

The $400$ µm channel, $0.5$ m/s reference velocity and physical oxygen diffusivity scale a reduced-property OpenLB carrier. The two sampled regions cover part of the gas surface. A channel-volume $k_La$ would also require the remaining bubble surface, a physical gas–liquid carrier and the bulk oxygen history. The [study report](../REPORT.md) gives the scope of the initial Taylor-flow calculation.

With 0.1 µm oxygen cells, the N32 carrier gave 1.910 mm/s at the nose and 2.246 mm/s in the wall film. N40 gave 1.909 and 2.338 mm/s, respectively. On N32 the 0.05 µm oxygen control changed those averages by 0.72% and 0.33%. The N40 alternative conservative velocity reconstruction gave 2.084 and 2.170 mm/s. The shape and liquid motion supplied by the carrier therefore limit the regional comparison. Over the full arc, 3.25% of the oxygen supplied on N40 crossed the fine-to-coarse join as net transfer. Both inventories closed independently. The midpoint profiles and time-averaged fluxes use the reported normal and tangential velocity reconstruction documented above.
