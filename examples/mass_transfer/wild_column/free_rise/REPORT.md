# Can interacting bubbles explain the high-aeration result?

Bubble arrangement changes how much oxygen enters the water at a fixed gas holdup. In these local simulations, two independent oxygen counts agree after correcting the flow used to move dissolved oxygen. The [Wild et al. column experiment](https://doi.org/10.1002/cite.202200165) still transfers oxygen faster over its gassing-out measurement than any of the simulated pairs averaged over the first 52 ms. A pair in a periodic box cannot establish the column coefficient on its own.

![Oxygen entering the water and the effect of flow resolution](reference/uptake.png)

## The experiment and the local calculation

Wild, Mast and Takors measured a dynamic gassing-out curve in **60 mL of deionized water at 37 °C**. At the high aeration rate, Fig. 4 gives a Sauter diameter of **1.668 mm**, Fig. 7 a gas fraction of **0.02686**, and Fig. 8 a column coefficient of **0.1010 s⁻¹**. The high-rate water error bar cannot be resolved. Section 3.3 gives a rounded gas fraction of 0.026. The size distribution was measured in a separate, shortened-sparger rectangular imaging cell under matched superficial velocity and pore Reynolds number. [Figure readings, conditions and uncertainties](../../../../literature/sources/wild2023/evidence.toml)

The [previous spherical calculations](../REPORT.md) gave **0.0618 s⁻¹** with one representative size and **0.0708 s⁻¹** with the measured high-rate histogram and the same measured area. Both used a prescribed relative speed. Here the gas and water start from rest, and buoyancy drives the flow. The gas volume defines the box size. No relative speed, bubble shape, surface flux, transfer coefficient or aeration-dependent multiplier is fitted. Only the interfacial equilibrium concentration and the molecular diffusivity enter the oxygen boundary condition and diffusion term.

## Does the bubble rise correctly?

The external OpenLB 1.9 free-surface application was tested with gravity switched off. On the 12- and 16-cell-per-diameter runs, water cells with more than 99.9% liquid reached **0.038 and 0.046 m/s** in the saved snapshots. Including interfacial cells, peak observed speeds reached **0.153 and 0.264 m/s**. A coarser time step at atmospheric pressure also became unstable. The finer, shorter time step ran but retained the unwanted currents. These results apply to this implementation and these grids.

We therefore used the [Basilisk two-phase momentum solver](https://basilisk.fr/src/navier-stokes/conserving.h) and the [geometric surface-tension model](https://basilisk.fr/src/tension.h) to compute the flow. Its coarse gravity-off control also retained some motion, with a peak of 0.0083 m/s in the saved pure-water cells. OpenLB advances the oxygen trajectories. This is a hybrid calculation.

At the target size, [Duineveld’s independent clean-water experiment](https://doi.org/10.1017/S0022112095001546) gives approximately **0.359 m/s** and a width-to-height ratio of **1.74** at 19.6 °C, interpolated between neighboring black measurements in [Yang et al., Fig. 5](https://pure.tue.nl/ws/portalfiles/portal/354810953/1-s2.0-S0009250925002519-main.pdf). The experiment measured fitted outline axes. The simulation uses the equivalent axes from the second moments of the gas volume. The definitions coincide for an ellipsoid. [Reading coordinates and experimental uncertainty](../../../../literature/sources/duineveld1995/evidence.toml)

| Freely rising, isolated | 16 cells across | 32 cells across | 64 cells across | Experiment |
|---|---:|---:|---:|---:|
| 1.668 mm, 19.6 °C, rise speed (m/s) | 0.314 | 0.340 | 0.360 | ≈0.359 |
| 1.668 mm, 19.6 °C, width/height | 1.52 | 1.66 | 1.80 | ≈1.74 |
| 1.668 mm, 37 °C, rise speed (m/s) | 0.312 | 0.350 | 0.368 | Unmeasured in Wild |
| 1.668 mm, 37 °C, width/height | 1.55 | 1.83 | 2.03 | Unmeasured in Wild |
| 0.720 mm, 19.6 °C, rise speed (m/s) | 0.153 | 0.180 | 0.198 | 0.153 ± 0.002 |

Values average the final quarter of each run. On the finest target-size axisymmetric runs, the final gas volume was 1.81% below its initial value at room temperature and 1.15% below at 37 °C. The room-temperature target-size comparison is encouraging. The small bubble’s apparent agreement on the coarse mesh disappears on refinement. The flow model has not been validated across the measured distribution.

## What changes when two bubbles share a wake?

Three equal-size pairs start with the same gas volume, bubble area and gas holdup. They differ in their initial positions. The bubbles can move laterally, change shape and stir previously oxygenated water. The names below describe only their arrangement at release. Oxygen starts at zero once per experiment and remains in the periodic water throughout.

| Arrangement on release | Surface flux, 0–52 ms (s⁻¹) | Liquid inventory, 0–52 ms (s⁻¹) | Surface flux, 39–52 ms (s⁻¹) |
|---|---:|---:|---:|
| Side by side | 0.0674 | 0.0659 | 0.0642 |
| In line | 0.0684 | 0.0679 | 0.0774 |
| Staggered | 0.0741 | 0.0713 | 0.0862 |

The two full-window estimates independently answer the same question. One integrates oxygen crossing the gas surface. The other samples the oxygen concentration of the whole liquid at the end. Each is converted to a coefficient from the loss of liquid saturation deficit. The last column covers only the final 13 ms. Comparing it with the full-window result shows why the observation window matters. The area calculation uses the reconstructed deformed surface per **liquid volume**.

The finest grids have 23.6 cells across a bubble. Over the final 13 ms the staggered pair takes up **34% more oxygen per unit driving force** than the side-by-side pair. Their areas differ by less than 1%. Across all three pairs the surface area is 102.7–103.2 m⁻¹. The difference in how water moves past the surfaces accounts for most of the difference in uptake.

Over the full interval, the surface estimates are **27–33% below the plotted column measurement**. Each high-statistics inventory sample starts 800,000 paths throughout the box and excludes gas starts. The largest difference between the two estimates is 3.9% of the liquid inventory (2.1 combined sampling standard errors). Residual numerical bias of a few percent remains possible. From 18.9 to 23.6 cells per diameter the late surface rates change by about +7% (side by side), −8% (in line) and less than 1% (staggered). A grid-independent value for all arrangements has not been demonstrated.

The simulated late gas throughput is **0.83–0.89 cm/s**, compared with **0.59 cm/s** in the column. The bubble-to-mean-liquid rise speeds are 0.307–0.331 m/s. Wild’s aeration divided by the gas holdup gives a column-mean upward gas speed of 0.220 m/s. It does not determine the speed of an individual bubble relative to its local water. The directly integrated VOF gas volume changes by at most 0.088% in these three runs.

Neither the low-aeration result nor the original high-aeration results have been replaced. They remain available in the [two-rate comparison](../REPORT.md).

## Why the oxygen counts first disagreed

The original interpolation joined the velocity near the interface to the surrounding water by blending two velocities. It prevented water parcels from crossing the gas surface. It did not preserve the volumes of those parcels. For the staggered pair on the 64-cell grid, integration of surface flux gave **0.402% of saturation** after 52 ms, while the independent inventory gave **0.815%**. Shortening the oxygen step left the discrepancy. With diffusion switched off no parcels were counted as taking up oxygen, so checking for gas penetration alone would have missed this error.

We projected the bulk velocity onto a periodic face field with zero discrete divergence and interpolated it with divergence-preserving splines. A layer attached to each deforming bubble now joins the tangential velocity extracted from the liquid-side cells to that bulk field. The calculation conserves volume across the layer to the accuracy of the surface fit and time integration. Oxygen still solves the time-dependent advection–diffusion equation using native OpenLB particle dynamics. A Brownian bridge accounts for paths that reach the interface between step endpoints. This is a trajectory calculation for a continuous concentration field, with sampling uncertainty. The finest flow cells are about 71 µm across. The oxygen estimate samples the layer separately, starting 0.64 µm from the interface and repeating at 0.44 µm.

For a surface written as a radial distance \(b(\Omega,t)\) from the moving centre, let \(h=r-b\), \(F=r w\) for angular-tangent velocity \(w\), and \(Q=r^2\dot h\). Incompressibility requires \(\partial_hQ+\nabla_\Omega\cdot F=-2r\,\partial_t b\). We integrate this equation from the gas surface, where \(Q=0\), then match the two components at the outer radius. The external liquid supplies the matching data. The held-out transfer coefficient does not enter. [Reconstruction](matching.py) · [Native transport](transport/oxygen.cpp). Weiner et al. also discuss the difficulty of transferring a divergence-free field to a mesh that resolves a moving oxygen layer in their [independent single-bubble study, §2.3.1](https://doi.org/10.1002/aic.17641).

## Verification and scope

- A spherical diffusion solution gives the same uptake for a stationary bubble, one moving with the liquid, and a tangentially rotating liquid layer. The controls compare the surface-flux estimator at its actual sampling distance and the liquid inventory against separate analytical expressions. A fixed concentration jump, diffusivity and elapsed time specify both.
- For the main 64-cell pair cases, half the oxygen step and a smaller launch distance together change late uptake by about 3%. Changing the radius of the reconstructed layer from 0.22 bubble diameters to 0.16 or 0.29 changes the late rates by less than 2% for the side-by-side and staggered pairs. Independent random samples are used for the two uptake estimates. Their reported standard errors do not include model or grid error.
- The periodic geometry matters. In a larger box with one bubble, the late oxygen rate per unit area was **0.784 mm/s**. For one bubble periodically repeated at the measured holdup, it was **0.482 mm/s**. The dilute box has a much smaller gas fraction and its volumetric coefficient is inapplicable to Wild’s column. In a separate illustrative two-size case at fixed Sauter diameter, two gas pockets became connected on the numerical grid between 48.9 and 50.5 ms. The analysis reports oxygen only through 39.1 ms for that case. The simulation does not resolve or validate physical film rupture.
- The column has a 30 mm inner diameter, a sparger and a free surface. The periodic cell includes none of them, and its bubble configurations are scenarios. The full experiment lasts seconds and measures a whole-column response. An independent column test should impose the actual air feed, allow the liquid to circulate and check the gas holdup and throughput together before interpreting its oxygen curve.

[Inputs and numerical assumptions](protocol.toml) · [Full numerical record](reference/summary.json) · [Reproduction and tests](README.md)
