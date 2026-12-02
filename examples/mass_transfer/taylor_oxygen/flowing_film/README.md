# Oxygen uptake along a flowing film

The Eulerian OpenLB calculation advects initially stripped water past a saturated gas surface. Refining the liquid mesh from 0.2 to 0.1 µm reduced the mean interfacial flux error from **0.685% to 0.168%** against the steady advection–diffusion solution. Local concentrations stayed within the interval from zero to saturation to roundoff on both grids.

## Geometry and equations

The synthetic strip is 125 µm long and 8 µm deep. The liquid velocity is a prescribed uniform 0.5 m/s parallel to the surface. The opposite wall is impermeable. Oxygen enters the liquid through the saturated surface. The advective inlet supplies stripped liquid, and liquid leaves at the downstream end. Molecular reflection at both axial ends gives a prescribed total oxygen inflow and a zero diffusive flux at the outlet. The strip is homogeneous in the periodic spanwise direction. We use a physical liquid oxygen diffusivity of 2.0 × 10⁻⁹ m²/s. The dimensions, velocity and concentration boundary conditions are verification assumptions. [Protocol](protocol.toml) · [Weiner et al. on oxygen diffusivity](https://doi.org/10.1016/j.cesx.2019.100007)

The model solves the unsteady advection–diffusion equation on an Eulerian grid with molecular diffusion in both the downstream and normal directions. At steady state, neglecting axial diffusion reduces the transport equation to one-dimensional diffusion at a local contact time $t=x/U$. For a film of depth $h$ the corresponding analytical mean saturation is

$$
\bar c(t)=1-\sum_{m=0}^\infty\frac{2}{\lambda_m^2}\exp(-\lambda_m^2 Dt/h^2),
\qquad \lambda_m=(m+1/2)\pi .
$$

The change in $h\bar c$ between the two contact times, divided by the time interval, gives the mean interfacial flux per unit initial concentration difference. Over the 50–100 µm observation interval at 0.5 m/s, the contact-time result is 2.090231 mm/s. An independent solution of the full finite-domain PDE with flux-defined inlet and zero diffusive outlet gives **2.090261 mm/s**. [Full finite-domain reference](../film_reference.py)

## Discretization and measurement

Each time step advances stock OpenLB D3Q7 TRT diffusion at zero lattice velocity and registers the oxygen actually entering the liquid through the interpolated, half-link saturation boundary. A separate conservative axial remap translates the liquid concentration by $U\Delta t$. Whole and fractional swept cell volumes carry oxygen downstream on the fixed mesh. The remap adds each cell's signed mass increment to its rest population. Both the molecular and advective fields are checked for extrema after every substep. The numerical run never assigns a concentration profile based on $x/U$.

The measurement averages molecular packets returned to the liquid minus packets crossing into the gas from 50 to 100 µm. Throughput is measured separately by integrating the swept upstream volume at the outlet. The global balance includes both advective ends, gas supply, liquid inventory and packets in transit during full-way wall reflection. Runs continue through two residence times. The last two windows each span one-fifth of a residence time. [Native implementation](openlb/capillary3d.cpp)

| Case | Spacing (µm) | Time step (µs) | Velocity (m/s) | Flux per driving concentration (mm/s) | Error against full PDE | Minimum concentration |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Coarse | 0.2 | 2.5 | 0.5 | 2.104577 | +0.685% | −2.2 × 10⁻¹⁶ |
| Fine | 0.1 | 0.625 | 0.5 | 2.093765 | +0.168% | −2.2 × 10⁻¹⁶ |
| Shorter time step | 0.1 | 0.5 | 0.5 | 2.093086 | +0.135% | **−0.01399** |
| Longer time step | 0.1 | 0.78125 | 0.5 | 2.094641 | +0.210% | −2.2 × 10⁻¹⁶ |
| Slower liquid | 0.2 | 2.5 | 0.25 | 1.483052 | +0.338% | −2.2 × 10⁻¹⁶ |

At 0.1 µm and 0.625 µs, the maximum flux error among five consecutive 10 µm surface intervals was 0.217%. The maximum concentration error in three downstream transects was 0.00203 of saturation. In a uniformly saturated throughflow, the concentration stayed at one and the gas supplied zero oxygen. The maximum oxygen-balance discrepancy across all six runs was $4.84\times10^{-14}$ of liquid capacity.

The shorter time step lowers $D\Delta t/\Delta x^2$ from 0.125 to 0.10. Its undershoot starts on step 2, reaches its minimum on step 3, and persists to the final step. Its accurate mean flux therefore fails to establish local accuracy. The 0.2 and 0.1 µm grids at lattice diffusivity 0.125 qualify the flat film for the tested exposure times and velocities. [Compact verification data](reference/summary.json)

## Reproduce the results

From the repository root, with the repository Python environment, the pinned OpenLB distribution and the native toolchain installed, run

```sh
source scripts/env.sh
uv run python -m examples.mass_transfer.taylor_oxygen.flowing_film.run build
uv run python -m examples.mass_transfer.taylor_oxygen.flowing_film.run run
uv run python -m examples.mass_transfer.taylor_oxygen.flowing_film.check
```

The run prints a new folder beneath `results/mass_transfer/taylor_oxygen/flowing_film/runs/`. Pass its `summary.json` path to the checker to check a fresh run. With no argument, the checker audits the retained compact evidence. Each case saves the time history, inlet and outlet inventories, spatially resolved gas flux and downstream transects. The 0.5 µs control is explicitly reported as failing the concentration-bounds check.
