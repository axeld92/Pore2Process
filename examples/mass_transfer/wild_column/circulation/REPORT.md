# Does the measured air feed reproduce Wild’s gas holdup?

**The primary model gives 1.66% gas holdup. Wild’s measurement is 2.69%.** The model retains 1.01 mL of air and would need to retain 1.66 mL to reproduce the observed level rise. Water circulation changes the prediction by only 0.03 percentage points in the clean-bubble case. Independent drag models span the observation, so the experiment does not yet validate a unique prediction from this setup.

![Time history of gas holdup, middle-height radial water velocities and comparison of drag models](reference/column.png)

## What went into the calculation

[Wild, Mast and Takors](https://d-nb.info/127739668X/34) used a 30 mm inner-diameter column, 60 mL of deionized water and a full-diameter sintered sparger with 10–16 µm pores. The 200 mm housing includes the headspace. The initial water depth calculated from the liquid charge is 84.88 mm. We treat the reported superficial velocity of 0.59 cm/s as actual volumetric flow at column conditions. It gives **4.170 mL/s**. The water and air properties in the [protocol](protocol.toml) are evaluated for 37 °C and atmospheric pressure.

The primary case uses the 1.67 mm Sauter diameter in Fig. 4. The authors imaged bubbles 40 mm above a smaller sparger in a separate rectangular optical cell operated at matched superficial velocity. The formation sizes, active pore locations, bubble velocities and radial water velocities in the 30 mm reactor were unreported. Uniform random release over the available plate area and use of a single representative diameter are therefore assumptions. All bubbles enter from rest. No gas holdup, target rise speed, oxygen-transfer measurement or fitted column parameter is passed to the flow solver.

## Gas inventory and residence

| Quantity | Primary OpenLB case | Wild’s high-rate water point |
|---|---:|---:|
| Gas fraction of the aerated volume | 1.662% | 2.69% from Fig. 7 |
| Resident gas volume | 1.014 mL | 1.656 mL implied |
| Rise of the water level | 1.434 mm | 2.343 mm implied |
| Gas-volume-weighted mean residence | 0.2431 s | 0.3971 s implied |
| Mean upward gas speed in the vessel frame | 0.355 m/s from trajectories | 0.220 m/s implied |

Let the gas and fixed initial water volumes be $V_g$ and $V_L$, the column area $A$, and the constant gas feed $Q$. We use the same gas fraction as Wild’s Eq. 3, $\epsilon=V_g/(V_L+V_g)$. We reconstruct the observed gas volume as $V_g=V_L\epsilon/(1-\epsilon)$. At steady throughput with constant gas density the mean residence is $V_g/Q$, and the mean upward gas speed for this straight-sided vessel is $Q/(A\epsilon)$. The observed residence time and speed are balance estimates. Wild measured a level rise using 25 images per setting. Section 3.3 quotes 2.6% for the high-rate water case, and a separate high-rate water error bar cannot be read reliably from the plot. The primary prediction is below either reading. See the [extraction and source coordinates](../../../../literature/sources/wild2023/evidence.toml).

The primary run lasted 24 s. Discarding the first 6 s left 74 mean gas residence times. Four successive 4.5 s averages gave **1.6621, 1.6616, 1.6612 and 1.6615%**. During the full run 41,182 bubbles entered, 40,763 left and 419 remained. The simulated exit flow in the averaging window was 99.997% of the imposed feed. Counting the lifetimes of the bubbles that left gives **0.2430952 s**. Independently integrating the resident gas gives **0.2430955 s**. The gas-volume residual stayed below $1.5\times10^{-18}$ m³ in that run. The remaining discrepancy with the experiment corresponds to **0.64 mL of resident air, or 0.154 s of mean gas residence**. The same gas volume spread over the cross-section would occupy 0.91 mm of height. Extra time at the plate, slower ascent through the bulk and gas retained near the free surface can all contribute to a level-rise measurement. The balance alone cannot apportion the difference.

## What the water does

![Azimuthally averaged simulated water circulation and three height profiles](reference/circulation.png)

Averaged over the middle half of the water depth, the primary calculation gives **1.01 cm/s upward** inside half the column radius and **2.07 cm/s downward** outside three-quarters of the radius. The strongest mean upflow at mid-height is around $r/R=0.55$, between the axis and the wall. The upward and downward volume flows are **6.794 and 6.792 mL/s**. Their difference is below 0.02% of the upward flow, consistent with zero net water throughput. The computed profile is a model prediction. Wild did not report a profile against which to check it.

Turning off gas momentum transfer to the water while keeping the gas feed, buoyancy, drag and wall model gives **1.695%**. The predicted circulation therefore slightly *shortens* gas residence in this case. With the additional wake viscosity the return flow persists and the circulating volume flow is about 5.36 mL/s. The gas fraction is more robust to the liquid closure than the local water velocities.

## Which assumption matters most?

These long runs use the same plate, gas feed, reported diameter and [Sato wake-viscosity model](../../../../literature/sources/sato1981/evidence.toml). The only difference between rows is how relative water motion resists a bubble.

| Source of drag at 1.67 mm | Isolated steady slip in still water | Column holdup |
|---|---:|---:|
| Our isolated clean-bubble calculation at 37 °C | 0.368 m/s | 1.666% |
| [Tomiyama et al.](https://www.jstage.jst.go.jp/article/jsmeb1993/41/2/41_2_472/_article), pure-system branch | 0.305 m/s | 1.977% |
| Tomiyama et al., slightly contaminated branch | 0.305 m/s | 1.978% |
| Tomiyama et al., contaminated branch | 0.194 m/s | 3.033% |

The first row uses the [previous isolated, deformable-bubble calculation](../free_rise/REPORT.md). It uses only the 37 °C isolated run. The earlier bubble-pair runs used a prescribed void fraction and supply no inputs here. That isolated approach also reproduced the published rise speed of a similar-size bubble in hyperclean water at 19.6 °C, while overpredicting the speed of a smaller bubble. The independent benchmark is useful for the clean limit. It cannot establish how fast a bubble rises after release from Wild’s sparger.

The [three published drag branches](../../../../literature/sources/tomiyama1998/evidence.toml) span distinct assumptions about bubble surface mobility. Their common deformation-dependent lower bound on drag is active at the terminal speed of the mobile 1.67 mm bubble. This explains why the two mobile branches give nearly the same column results at one size. The interval between the resulting holdups has no statistical confidence level. Selecting an intermediate drag to match 2.69% would calibrate the model on the test quantity.

The high-flow **number histogram** in Fig. 5 supplies a further sensitivity. Treating each bar directly as a release probability gives 2.12% for the pure branch without extra wake viscosity, 2.36% for the slightly contaminated branch with it, and 3.56% for the contaminated branch with it. The latter falls to 3.14% when bin diameters are uniformly rescaled to match the separately measured Fig. 4 Sauter diameter, or 3.18% when the release probabilities are weighted by still-water speed. The speed weighting approximates the conversion from snapshot occupancy to crossing frequency. None of these choices establishes the actual size distribution at detachment. All percentages are available with their corresponding assumptions in the [numerical results](reference/summary.json).

## Numerical checks and limits

| Check | Result |
|---|---|
| Primary water grid, cells across the column | 12, 18 and 24 cells gave 1.665%, 1.662% and 1.661%. The physical coupling width stays fixed when the water grid is refined. |
| Repeatability and mean height | Three independent releases at 18 cells gave 1.662% to the displayed precision. Rebuilding the carrier grid at the predicted mean aerated depth also gave 1.662%. |
| Interpolation width and inlet footprint | Coupling widths of 2.3 and 4.5 mm gave 1.654% and 1.665%. Restricting the release disk to 75% of its available radius gave 1.639%. |
| Wake mixing and time step | A 48 s run with [bubble-induced viscosity](https://www.sciencedirect.com/science/article/pii/0301932281900033) gave 1.666%, averaged over the last 36 s. Halving the water and exchange time steps gave 1.666%. With this wake model the 12-, 18-, 24- and 30-cell grids completed with 1.670%, 1.666%, 1.665% and 1.662%. |
| Independent water collision operator | With native forced MRT and the original clean drag the 12 s run gave 1.659%. At high drag the single-size MRT run gave 3.010%, versus 3.033% with the wake-viscosity model. The polydisperse high-drag MRT run gave 3.534%. |
| Zero air feed | Water remained at rest and the gas inventory stayed zero. |
| Quiescent single bubble | With quadratic drag, the exact trajectory is $v=U\tanh(t/T)$, $z=UT\log\cosh(t/T)$, $T=(0.5+\rho_g/\rho_l)U/[g(1-\rho_g/\rho_l)]$. The simulated exit time differed by 4.8 µs. |
| Quiescent full feed | With wall forces switched off, solving $z(\tau)=H_0+j_g\tau$ analytically gave 1.6944%. Native runs gave 1.6946% and 1.6945% at the two time steps. |
| Conservation | Independent bubble counts, gas volumes and volume-weighted lifetimes including every still-resident bubble balance from startup. Coupling deposits the full particle forcing before subtracting the axial pressure gradient. |

The original TRT water solver developed growing pressure oscillations in the 30-cell grid at 21.5 s, in the 18-cell extension at 46.8 s, and earlier for some high-drag cases. These stopped runs contribute **no holdup estimates**. The [archive](reference/summary.json) records their stop times and separately flags completed runs with more than 3% liquid-density departure or liquid Mach number above 0.15. These thresholds screen calculations independently of the experiment. After the initial pressure failures, we independently repeated the column with a native multiple-relaxation-time collision model and with the published extra wake viscosity. The finite averaging windows and the successful wake-mixing runs support the reported plateau. They do not establish unlimited-time stability for the original collision and forcing scheme.

## How the air and water are represented

The external [OpenLB application](openlb/column.cpp) evolves the 3D water velocity in a cylindrical mesh. It uses native forced D3Q19 TRT with Smagorinsky stress, no-slip solid side and bottom, and a flat shear-free top. Each bubble is tracked by a native OpenLB particle. Its position and velocity respond to buoyancy, nonlinear drag, liquid material acceleration, added mass of half the displaced liquid, [small-bubble shear lift](https://doi.org/10.1016/S0009-2509(02)00085-4) and [wall repulsion](https://www.sciencedirect.com/science/article/abs/pii/0301932291900293). The use of moving discrete bubbles to drive column circulation follows the [Euler–Lagrange bubble-column approach](https://research.tue.nl/en/publications/dynamic-simulation-of-dispersed-gas-liquid-two-phase-flow-using-a/). Gas–liquid coupling is dilute and unresolved at the bubble scale. The water receives displaced-volume buoyancy and liquid material acceleration on a conservative physical-space interpolation grid. At every axial level a cross-section-uniform vertical force is absorbed into the liquid pressure gradient, consistent with a closed incompressible batch liquid.

A bubble is released each time the integrated feed supplies its volume. It leaves when its representative position reaches $H_0+V_g/A$. There is no reset of gas or velocity. In the main case the water grid has a fixed height and its coordinates are stretched when sampling the expanding physical water column. A separate run rebuilds the water grid at the *predicted* mean height. An alternative that releases and vents one radius inside the two ends gives 1.632%.

The water solver resolves circulation. It represents individual bubble wakes through the coupling and, in the Sato variant, through an additional local eddy viscosity. Bubble surfaces, growth on the plate, coalescence, fragmentation, residence at the free surface and local liquid volume displacement are unresolved. Air is treated as a constant-volume phase over this short water depth. The hydrostatic pressure change across the water is about 0.8% of atmospheric pressure. Neither a bubble-scale velocity field nor interfacial oxygen flux can be read from this grid.

## Could slower acceleration after release explain the gap?

The ideal isolated-bubble equation in this case initially accelerates at 19.55 m/s². [Krzan et al.](https://www.mdpi.com/1996-1944/16/5/2125) measured roughly 9.3–9.8 m/s² after release of 1.3–1.5 mm bubbles in several dilute alkanol solutions at 22 °C, comparable to pure water in their apparatus. This was a single capillary and a separate fluid system. As an analytical sensitivity, we held the independent terminal speed and 84.88 mm water depth fixed and reduced the initial acceleration to that published range. The still-water flight lengthens by about **0.013–0.014 s**, compared with the 0.154 s column residence deficit. Slower initial acceleration of this magnitude explains only a small part of the difference if the later rise speed stays unchanged. This check excludes time spent growing on the sparger and gas retained at the free surface. The [extraction](../../../../literature/sources/krzan2023/evidence.toml) gives the specimen and conditions.

## Before calculating oxygen transfer

The gas and residence balances pass. The independently chosen clean-bubble model misses the measured holdup by **38%**. A useful next test is the rise speed of bubbles **by size and distance from the sparger** in an independent published air–water experiment with a comparable porous plate. For the circulation itself, [Sommer et al.](https://onlinelibrary.wiley.com/doi/10.1002/ceat.202300130) provide separate gas and water velocity measurements at three heights and a superficial air velocity of 0.60 cm/s. Their rectangular column, needle sparger and 2.69 mm mean bubble size at that setting ([case T3](../../../../literature/sources/sommer2023/evidence.toml)) would need to be represented as a separate benchmark. Keeping the drag choice fixed when returning to Wild or predicting the second Wild aeration rate would distinguish a predictive improvement from a fit. The present case contains no oxygen equation or $k_La$ result.
