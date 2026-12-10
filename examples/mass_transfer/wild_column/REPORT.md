# Can bubble size and gas holdup predict oxygen transfer in water?

**The model agrees with the lower aeration measurement within the plotted error bar. It underpredicts the upper measurement by 39%.** The predicted increase in volume-specific transfer is 1.26-fold. Wild, Mast and Takors measured a 2.35-fold increase in their 60 mL bubble column. These results are for deionized water at 37 °C. Fermentation broth and biological oxygen consumption are outside this comparison.

| Superficial gas speed (cm/s) | Sauter diameter (mm) | Gas holdup | Area per liquid volume (m²/m³) | OpenLB (s⁻¹) | Measured (s⁻¹) | Difference |
|---:|---:|---:|---:|---:|---:|---:|
| 0.19 | 0.932 | 1.01% | 66.0 | 0.0492 | 0.0431 | +14% |
| 0.59 | 1.668 | 2.69% | 99.3 | 0.0618 | 0.1010 | −39% |

![Two-rate comparison including the high-rate size histogram](reference/comparison.png)

The distinction between area and transfer speed explains the shortfall. The central measurements give 50% more area at the upper rate. Dividing each measurement by that area gives a liquid-side transfer speed that **rises from 0.65 to 1.02 mm/s**. The single-bubble oxygen calculation instead gives **0.75 to 0.62 mm/s**. These modelled speeds and both modelled column rates come from the oxygen field. We did not use the measured transfer rate to set the flow, surface concentration or flux.

## What was measured

[Wild et al., Figs. 4, 7 and 8 and Eqs. 3–5](https://doi.org/10.1002/cite.202200165) report the Sauter diameter, gas holdup and measured oxygen transfer separately. We chose the lowest and highest gas speeds with identifiable water squares in all three figures. At 0.12 cm/s there is no corresponding water square in the holdup plot. We obtained the coordinates from the [open-access paper](https://d-nb.info/127739668X/34) and retained the [pixel and vector readings](../../../literature/sources/wild2023/evidence.toml).

The cylindrical column was 30 mm across. It contained 60 mL of water above a sintered disk with pores of 10–16 µm. The two superficial gas velocities correspond to about 81 and 250 mL/min in that cross section. The authors determined holdup from bed expansion and fitted the reoxygenation of nitrogen-stripped water while accounting for the 3 s optical probe response. They measured bubble sizes 40 mm above a smaller sparger in a separate optical apparatus at matched superficial velocity and pore Reynolds number. This limits how precisely one can identify the distribution inside the oxygen-transfer column.

The low-rate measured transfer bar spans 0.0348–0.0513 s⁻¹. Its statistical meaning is not specified. No separate high-rate water uncertainty could be read, and Fig. 4 has no resolved diameter bars at these two settings. The high-rate water holdup is 2.69% from Fig. 7 and 2.6% in the text. We checked both.

## What was solved

1. The observed diameter and gas fraction set the area per liquid volume, $a=6\epsilon_g/[d_{32}(1-\epsilon_g)]$, following Wild et al. Eq. 4. This conversion includes the liquid-volume denominator.
2. We used one sphere of diameter $d_{32}$ for each primary case. The measured gas flux divided by holdup gives the gas-volume-averaged vertical speed, 0.187 or 0.220 m/s. Taking this speed as the local slip assumes water far from the representative bubble is at rest. Local water velocities and slip by bubble size were unreported. We treated both as assumptions.
3. A steady, axisymmetric Navier–Stokes calculation in Julia resolved the water flow past an impermeable gas surface with zero tangential stress. The outer spherical boundary lies 12 bubble radii from the centre and approaches a uniform stream. The primary Reynolds numbers based on diameter are 251 and 526. The water kinematic viscosity is $6.96\times10^{-7}$ m²/s. The oxygen diffusivity is $2.624\times10^{-9}$ m²/s from [Han and Bartels](https://doi.org/10.1021/jp952903y), with temperature in kelvin. The corresponding Péclet numbers are 66,500 and 139,600.
4. OpenLB particle dynamics solved the steady liquid oxygen advection–diffusion equation by tracing three-dimensional stochastic trajectories in that water flow. The bubble surface is at oxygen equilibrium with the gas, and the far-field water has a specified bulk concentration. Because the transport is linear, their difference can be set to one. Transport determines the surface flux and $k_L$. Multiplication by measured area gives $k_La$. No transfer coefficient, Sherwood correlation, prescribed nose flux or fitted kinetic constant enters either prediction. This is an isolated-bubble model scaled to the column. It does not simulate the column transient, gas distributor, free surface, bubble wakes interacting with one another or liquid recirculation.

### Numerical checks

The axisymmetric flow is solved in streamfunction and vorticity form with a stretched radial grid. In an independent steady oxygen calculation, finite volumes conserve the flux on this grid. The OpenLB calculation samples the same velocity field using isotropic molecular diffusion in physical 3D. Stepping backwards with drift $-\boldsymbol u$ gives the probability of hitting the gas first. The complementary probability $p$ of reaching the bulk first, averaged at radius $R(1+g)$, gives the surface-flux estimate $Sh_d=2(1+g)p/g$ as $g$ tends to zero. The factor $1+g$ accounts for spherical curvature. Both boundaries include a Brownian-bridge crossing test. The primary result uses 24 independent replicas of 24,000 trajectories per aeration rate. Each path was followed until it reached a boundary.

| Check | Lower rate | Upper rate |
|---|---:|---:|
| Independent finite-volume $k_La$ (s⁻¹) | 0.04909 | 0.06144 |
| OpenLB difference from the finite-volume solver | +0.30% | +0.63% |
| Middle to fine grid change in the finite-volume result | +0.64% | +0.63% |
| Increasing the outer radius from 12 to 18 on the middle grid | −0.57% | −0.84% |
| Halving the OpenLB time step | −0.47% | −1.12% |
| OpenLB sampling half-width in $k_La$ (95%, s⁻¹) | 0.00045 | 0.00052 |

Increasing the release distance from $0.14\sqrt{D/(UR)}$ to $0.24\sqrt{D/(UR)}$ bubble radii changed the OpenLB estimates by 1.4% and 1.7%. The maximum relative oxygen-budget error across the finite-volume calculations was below $4\times10^{-12}$. The exact diffusion-only concentric-sphere problem gives $Sh_d=3$. OpenLB gave $2.980\pm0.049$ (95% sampling interval). In the high-Péclet potential-flow control, OpenLB gave $292.3\pm3.1$ against the [asymptotic value](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/direct-numerical-simulations-of-bubblemediated-gas-transfer-and-dissolution-in-quiescent-and-turbulent-flows/3779C1723BF7824DE5EB2A83F460891A) of 291.0. In creeping flow, doubling the flow grid reduced the maximum error in the normalized streamfunction from 0.00217 to 0.00051 against the analytical clean-sphere solution. These checks assess the calculation under the assumed conditions. The sampling intervals exclude model and experimental uncertainty.

## Does the high-rate size distribution explain the gap?

Partly. Fig. 5 shows a water histogram at 0.59 cm/s. Its other histograms are at 0.12 and 0.35 cm/s, so this check is possible for only one of the two selected rates. We solved oxygen transfer for 27 diameter classes from 0.2 to 2.8 mm at the same assumed slip. We weighted each class by its interfacial area, proportional to the plotted number frequency times diameter squared. Small bubbles contribute more transfer per unit area than a bubble at the reported mean diameter in this model.

Keeping the interfacial area from Fig. 4 and Fig. 7 gives **0.0708 s⁻¹**, still 30% below the measurement. Changing the histogram baseline by one pixel in either direction gives 0.0697–0.0720 s⁻¹. On the central reading, the displayed bins up to the stated maximum of 2.8 mm account for 96.4% of number frequency and give a reconstructed Sauter diameter of 1.40 mm. The directly reported value is 1.67 mm. The native plot has a three-pixel baseline and tiny marks beyond the maximum described by the authors, so its tail cannot determine that moment reliably. If we also use the reconstructed diameter to set the area, the result is 0.0845 s⁻¹, with 0.0801–0.0902 s⁻¹ for the adjacent baseline readings. That changes a measured input and is a sensitivity check only.

## What else changes the prediction?

The following independent finite-volume calculations use the middle grid. They isolate individual assumptions.

| Assumption varied | Lower $k_La$ (s⁻¹) | Upper $k_La$ (s⁻¹) |
|---|---:|---:|
| Baseline, clean surface | 0.0488 | 0.0611 |
| Relative water speed 25% lower to 25% higher | 0.0417–0.0550 | 0.0524–0.0687 |
| Partially mobile surface, Navier slip length $0.2R$ | 0.0357 | 0.0457 |
| Lower-rate plotted holdup bar, varying area and speed together | 0.0379–0.0574 | — |
| Upper holdup of 2.6% from the paper's text | — | 0.0601 |

Changing the mean speed by 25% or slowing surface motion does not recover the high-rate observation. The low-rate holdup alone allows substantial variation. Neither these scenario ranges nor the digitization checks are experimental confidence intervals.

For a next case, keep the high-rate gas population and holdup fixed and let millimetre-scale bubbles deform and move under buoyancy in three-dimensional water. First recover freely rising single-bubble motion, then compare oxygen uptake with interacting wakes at the same holdup. This tests the assumed slip and steady spherical flow without tuning $k_L$ to the column measurement. [Figueroa-Espinoza and Legendre](https://doi.org/10.1016/j.ces.2010.09.018) provide an independent reference for how bubble shape affects single-bubble transfer. A successful water test would still leave broth properties and interfacial mobility to verify before applying the calculation to fermentation.
