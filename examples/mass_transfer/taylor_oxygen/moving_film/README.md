# Oxygen transfer at a moving Taylor-bubble interface

Following the moving Taylor bubble gave a higher local oxygen flux in the wall film than at the nose on all three flow grids. On the finest grid the film estimates agreed within 0.006 mm/s. The predicted enhancement ranged from 5.6% to 21.8% because the two reconstructions gave different nose fluxes. The calculation samples a strip in the central plane of a square channel from the bubble tip to the middle of its body. [Frozen-bubble results](../LAYERS.md) · [Matched numerical comparisons](reference/assessment.json)

Direct measurements of the native velocity gradients confirm normal stretching in the resolved liquid ahead of the nose. At 0.8 µm the two flow measurements disagree on the sign. [Independent bubble-nose strain check](NOSE_STRAIN.md)

Locally refining the three-dimensional momentum and phase fields tests the effect of flow resolution on the two oxygen estimates. On the 88-cell background, refining the nose to 2.27 µm gives a 21.7% difference with the original cell-based width choices and a 9.7% difference with the dimensional phase and velocity-correction widths held fixed. [Local refinement study and native replay](nose_refinement/README.md)

An independent estimate from cells with at least 90%, 95% and 99% liquid gives square-channel nose rates of 1.866, 1.891 and 1.922 mm/s. These favor the continuity estimate of 1.895 mm/s. The closest eligible cells are about 5 µm from the surface, so the rate inside the oxygen layer still depends on extrapolation. [Liquid-side oxygen comparison](nose_refinement/README.md#oxygen-uptake-from-liquid-side-cells)

Sampling Bordel’s analytical bubble on the same grids gives a check on the two velocity reconstructions. At 2.27 µm, continuity recovered 99.70 s⁻¹ of the known 99.77 s⁻¹ tip stretching. Sampling normal velocity gave 66.82 s⁻¹ on average and predicted compression at 12 of 32 starting positions. [Bordel benchmark](NOSE_STRAIN.md#testing-both-methods-on-bordels-analytical-bubble)

For that same bubble, the independent transient oxygen calculation gave a local tip uptake of 2.077 mm/s. Continuity recovered 2.077 mm/s across all 32 positions to three decimal places. The normal-velocity estimates ranged from 2.072 to 2.095 mm/s. [Oxygen uptake at Bordel’s tip](NOSE_STRAIN.md#oxygen-uptake-at-bordels-tip)

## Regional oxygen uptake

The table uses 0.1 µm oxygen cells. Rates are averaged over 0.10–0.20 ms and divided by the difference between saturation and the initial liquid concentration. The last two columns express the difference between film and nose as a percentage of the nose flux. Frozen controls use the same flow grid, oxygen solver and velocity reconstruction as their moving counterparts.

| Flow cells across channel | Normal liquid velocity | Moving nose (mm/s) | Moving film (mm/s) | Moving film above nose | Frozen film above nose |
| ---: | --- | ---: | ---: | ---: | ---: |
| 40 | From volume continuity | 1.882 | 2.322 | 23.38% | 23.02% |
| 40 | From measured normal velocity | 2.155 | 2.285 | 6.01% | 0.62% |
| 64 | From volume continuity | 1.883 | 2.310 | 22.71% | 22.24% |
| 64 | From measured normal velocity | 2.141 | 2.294 | 7.16% | −0.11% |
| 88 | From volume continuity | 1.884 | 2.296 | 21.84% | 21.46% |
| 88 | From measured normal velocity | 2.169 | 2.290 | 5.59% | −2.19% |

Refining from 40 to 64 to 88 flow cells left a spread between the moving predictions of 17.36, 15.55 and 16.25 percentage points. Freezing the finest flow at the middle of the exposure reverses the regional ordering for the measured-normal reconstruction. The difference between the moving reconstructions is concentrated at the nose. At 0.8 µm from the gas, continuity predicts mean normal expansion of 1,547 s⁻¹ there, while the measured-normal reconstruction gives compression of 372 s⁻¹. In the wall film both give compression, 1,231 and 1,226 s⁻¹, respectively. This difference in the local liquid motion is consistent with the response to normal strain in the analytical check below. [Finest-grid oxygen records](reference/oxygen_n88.json) · [Six surface flux profiles](reference/oxygen_surface_n88.csv)

![Native liquid fraction across the mid-body film, film motion over the exposure, interface-speed residuals and moving and frozen oxygen flux contrasts at three flow resolutions.](reference/moving_interface.png)

The upper-left panel shows the native cell centres and the 0.5 and 0.9 liquid-fraction levels. The upper-right panel follows the gap through the gas centroid. The lower panels compare the velocity mismatch and the resulting film–nose flux difference across the three flow grids.

On the finest flow grid, halving the inner oxygen spacing from 0.10 to 0.05 µm changed the film enhancement by less than 0.10 percentage point for either reconstruction. Moving the tracked contour from 0.45 to 0.50 to 0.55 liquid fraction gave enhancements of 3.14%, 5.59% and 9.70% from the measured normal velocity, and 21.98%, 21.84% and 22.62% from continuity. At the 0.50 contour, halving and doubling the distance over which the measured velocity is corrected gave 9.69% and 3.48%, respectively. These deterministic sensitivity checks support the ordering at this exposure while leaving its magnitude uncertain. [Matched numerical comparisons](reference/assessment.json)

## Flow and interface motion

The periodic, three-dimensional OpenLB simulation starts from rest separately at each resolution. At a given grid size it uses the same momentum and phase-field equations, wall conditions and forcing as the original study. The channel width is scaled to 400 µm, the reference speed to 0.5 m/s, the reference Reynolds number is 8 and the capillary number is 0.08. The gas-to-liquid density ratio is 0.2. With the chosen oxygen diffusivity, the reference Péclet and Schmidt numbers are 100,000 and 12,500. Native times use channel width divided by reference speed. Eleven observations of the phase and velocity fields surround a 0.20 ms oxygen exposure centred at dimensionless flow age 2. [Numerical conditions](protocol.toml) · [Native build, output and replay](native/README.md)

Yue et al. measured channel-scale air–water uptake in a 400 µm square channel. They adopted a mid-wall film thickness of 0.02 channel widths because the film was below their imaging resolution. Section 3.2.1 reports liquid-slug Reynolds numbers of 180–830 in that channel. The present reduced-property scenario tests numerical resolution and local uptake. Comparison with their volumetric transfer coefficient requires the corresponding physical flows and an inlet/outlet oxygen calculation. [Yue et al., Sections 3.1–3.3](https://doi.org/10.1016/j.ces.2009.05.026) · [Experimental evidence record](../../../../literature/sources/yue2009/evidence.toml)

The gas surface is the contour where the liquid fraction equals 0.5. Its local normal speed is obtained by following crossings of that contour in adjacent snapshots, independently of the liquid velocity. Subtracting the instantaneous gas-centroid velocity puts the data into a common translating frame. We compare the measured interface speed with two interpolations of the velocity at the same points. One uses cells on the liquid side. The other uses cells on both sides of the diffuse interface. The measured difference tests how much correction each numerical velocity field needs to impose an impermeable material surface.

A prescribed translating circle and an accelerating, deforming ellipse test the contour tracker. On the 128-cell ellipse grid the RMS normal-speed error fell from 11.72 to 3.01 to 0.76 mm/s when the snapshot interval was halved twice, from 50 to 12.5 µs. For the simulated bubble we also compare two frame spacings and two nearby liquid-fraction contours. [Tracking method and controls](KINEMATICS.md)

The independent wall check works directly on axial velocity and phase fraction at native transverse cell centres. It measures wall-to-interface distance, the number of centres on the liquid side, the number above 90% liquid, axial velocity halfway across the gap and wall shear rate. The shear rate is the derivative of a quadratic passing through the stationary wall and its two nearest liquid centres. A linear estimate through the first centre gives a separate truncation check. Velocities and derivatives use the laboratory frame. The wall film is sampled between 0.10 and 0.30 channel widths forward of the gas centroid. The section through the gas centroid is reported separately. [Wall diagnostics](wall.py)

| Flow cells across channel | Mid-body gap at flow age 2 (µm) | Mid-body liquid centres / centres ≥90% liquid | Mean wall-region shear rate (s⁻¹) | RMS liquid–interface mismatch, nose / film (mm/s) |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 20.21 | 2 / 0 | 3,369 | 7.56 / 9.19 |
| 64 | 19.01 | 3 / 1 | 4,062 | 3.83 / 6.04 |
| 88 | 18.82 | 4 / 2 | 4,202 | 3.51 / 4.15 |

The speed mismatches in the table use liquid-side cells and include the full 0.20 ms exposure. From 64 to 88 cells the mid-body gap changed by 0.19 µm and the mean wall-region shear increased by 3.4%. At 88 cells the mismatch remained comparable to the diffusive velocity scale $\sqrt{D/t}$ of 3.16–4.47 mm/s during the reporting interval. [Native wall measurements](reference/wall.json) · [Measured interface speeds](reference/kinematics_n88.json)

Holding the phase interface at four flow cells lets its dimensional width decrease with grid refinement. A separate 40-cell simulation used a width of 2.5 cells, matching the 64-cell case at a nominal 25 µm. At flow age 2, narrowing the interface on the 40-cell grid changed the mid-body gap from 20.21 to 19.50 µm and increased the regional quadratic wall shear rate by 13.1%. Refining from 40 to 64 cells at matched dimensional width increased the regional shear rate from 3,811 to 4,063 s⁻¹ (6.6%). Refining with four cells across the phase interface at both resolutions increased the shear rate by 20.6%. The initial integrated gas fractions in the matched-width cases were 0.212230 and 0.212228. [Matched-width run and native wall measurements](native/reference/width_n40_w2p5.json)

## Oxygen on the moving surface

The moving finite-volume mesh follows the gas contour. Both reconstructions enforce zero liquid penetration relative to the interface. The first integrates liquid volume conservation away from the gas using the measured tangential flow and spanwise expansion. The second retains the measured normal velocity away from the interface, corrects the mismatch at the surface over a prescribed distance and closes the remaining volume balance through the spanwise term. The nominal correction decays to zero over one native flow cell. Halving and doubling this distance tests its influence. Frozen controls use the same geometry at the middle of the exposure, the same instantaneous centroid reference frame and the same reconstruction and oxygen discretization as their moving partners. [Transport equations and conservation checks](OXYGEN.md)

The gas holds the liquid surface at oxygen saturation. Liquid enters stripped of oxygen. With molecular diffusivity $2.0\times10^{-9}$ m²/s, the diffusion length $\sqrt{Dt}$ is 0.63 µm after 0.20 ms. The flow calculation must resolve the velocity gradient across the wall gap, while the oxygen grid must also resolve this thinner concentration layer. The inner 1.6 µm and a coarser outer liquid region extending to 12 µm share one flux. The oxygen solver follows the changing area of each gas face and stores oxygen mass in its changing cell volume. It reports local interfacial flux divided by the initial concentration difference, averaged over exposure ages 0.10–0.20 ms. This gives a velocity in mm/s. [Oxygen solver](oxygen_ale.py) · [Run settings](oxygen_study.py)

Across the finest-grid calculations on the 0.5 contour, the oxygen inventory residual stayed below $1.74\times10^{-15}$ of the budget scale. Discrepancies between swept and independently computed cell volume stayed below $1.22\times10^{-13}$ of the cell volume. Adding the measured spanwise velocity projected onto the inclined gas surface changed the uptake by less than $4\times10^{-9}$ in relative terms at the nose and in the wall film. The remaining transverse concentration variation would require a three-dimensional oxygen calculation. [Oxygen balances](reference/oxygen_n88.json) · [Spanwise velocity sensitivity](reference/oxygen_inclination_n88.json)

In a translating, stretching sheet the cell volumes increased by 24%. With zero gas flux, an initially uniform concentration of 0.37 stayed within $4.5\times10^{-13}$ of that value. This tests discrete geometric conservation. With gas held at saturation, the 0.1 µm mesh recovered the exact area-weighted flux to 0.21%. [Moving-sheet checks](reference/oxygen_controls.json) · [Free-stream preservation on moving grids](https://ntrs.nasa.gov/citations/19910005826)

A second check used a translating 8 µm-radius sphere with tangentially sliding surface stations. At 0.1 µm both reconstructions recovered the exact radial-diffusion flux to 0.19% while individual cell volumes changed by up to 24%. This tests both surface curvatures on a moving grid. [Sliding-sphere solution and numerical results](reference/oxygen_sliding_sphere.json)

### Analytical check for normal strain

For a flat surface moving at constant speed, prescribe normal liquid velocity $-an$ relative to the surface and spanwise expansion $a$, with distance $n$ into the liquid. Initially the liquid contains no oxygen. The coordinate change $Y=n\exp(at)$ and diffusion time $T=D\int_0^t\exp(2a\tau)\,d\tau$ give an error-function profile. Its normalized interfacial flux is

$$
\frac{J}{C^*-C_0} = \sqrt{\frac{D}{\pi}\frac{2a}{1-\exp(-2at)}} .
$$

At zero strain the flux is $\sqrt{D/(\pi t)}$. The simulated plane travels 4 µm during the exposure. For strains of −4000, 0 and +4000 s⁻¹, the exact interval means are 1.516, 2.090 and 2.727 mm/s. At 0.1 µm the flux errors were +0.50%, +0.21% and +0.24%, respectively. Both velocity reconstructions recovered the same rates to roundoff. [Analytical solution and solver comparison](strain_reference.py) · [Numerical records](reference/strain.json)

## Reproduction

From the repository root, activate the project environment. The retained native-plane moments support a complete replay of the contour tracking and oxygen computations. The native guide also gives commands to start each three-dimensional flow again from rest.

```sh
source scripts/env.sh
module=examples.mass_transfer.taylor_oxygen.moving_film
ref=examples/mass_transfer/taylor_oxygen/moving_film/reference
out=results/mass_transfer/taylor_oxygen/moving_film/replay
mkdir -p "$out"
for n in 40 64 88; do
    uv run python -m "$module.kinematics" "$ref/kinematic_input_n$n.npz" --output "$out" --levels 0.5 0.45 0.55
    uv run python -m "$module.oxygen_study" carrier --input "$out/kinematics_n$n.npz" --cells "$n" --full --compact "$out/oxygen_n$n.json"
    for level in 45 55; do
        uv run python -m "$module.oxygen_study" carrier --cells "$n" --level-test --input "$out/kinematics_n${n}_phi${level}.npz" --compact "$out/oxygen_n${n}_phi${level}.json"
    done
    uv run python -m "$module.compare_kinematics" "$out/kinematics_n${n}_phi45.npz" "$out/kinematics_n$n.npz" "$out/kinematics_n${n}_phi55.npz" --output "$out/kinematic_levels_n$n.json"
done
uv run python -m "$module.compare_kinematics" "$out/kinematics_n40.npz" "$out/kinematics_n64.npz" "$out/kinematics_n88.npz" --output "$out/kinematic_grids.json"
uv run python -m "$module.oxygen_study" controls --compact "$out/oxygen_controls.json"
uv run python -m "$module.oxygen_sphere" "$out/oxygen_sliding_sphere.json"
uv run python -m "$module.strain_reference" "$out/strain.json"
uv run python -m "$module.kinematic_controls" --output "$out/kinematic_controls.json"
uv run python -m "$module.wall" "$ref"/kinematic_input_n*.npz --output "$out/wall.json"
uv run python -m "$module.native.check_series"
uv run python -m "$module.oxygen_check" "$out"/oxygen_*.json --derived "$out"
uv run python -m "$module.oxygen_check" "$out/oxygen_n88.json" --surface "$out/oxygen_surface_n88.csv"
uv run python -m "$module.assessment"
uv run python -m "$module.plot_motion" "$out/moving_interface.png"
```

Each oxygen calculation prints its own output directory. The wall and strain commands above write new results under the replay directory. The paired assessment reads the published records and checks that the oxygen calculations, kinematics and wall diagnostics came from the same native flow on each mesh.
