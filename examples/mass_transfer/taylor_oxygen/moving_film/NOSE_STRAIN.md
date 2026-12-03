# Does the liquid stretch or compress ahead of the Taylor-bubble nose?

The OpenLB velocities show **stretching normal to the gas surface in the resolved liquid ahead of the nose**. The sign at the scale of the oxygen layer remains undetermined. On the 88-cell grid, the two estimates agree to within 3 s⁻¹ at 40 µm from the gas. At 0.8 µm they differ in sign and by about 2,090 s⁻¹. [Numerical record](reference/nose_strain.json)

## What the native velocities show

The table gives the mean over the first 80 µm of arclength from the tip on the central meridian, during the same 0.10–0.20 ms interval used to report oxygen flux. Distance into the liquid is measured along the outward normal to the 0.5 liquid-fraction contour. Positive strain denotes normal compression and negative strain denotes normal stretching. The last column gives the lowest midplane liquid fraction among the native cell centres supporting either measurement.

| Distance into liquid | From normal velocity (s⁻¹) | From transverse gradients (s⁻¹) | Minimum donor liquid fraction |
| ---: | ---: | ---: | ---: |
| 0.8 µm | +551 | −1,538 | 0.18 |
| 5 µm | −1,122 | −1,520 | 0.33 |
| 20 µm | −1,414 | −1,251 | 0.93 |
| 40 µm | −883 | −881 | 0.999 |

At 20 and 40 µm both estimates gave stretching at every sampled nose station and contributing frame on the finest grid. An independent check at the axial tip uses adjacent native velocity planes. At flow age two, the first pair with at least 90% liquid lay 12.65 and 17.19 µm ahead of the tip. Their axial laboratory velocities were 0.30490 and 0.31510 m/s. Two liquid elements at those positions would initially separate at 0.01020 m/s, giving a normal stretching rate of 2,243 s⁻¹. The same axial check gave stretching on all three grids with both the 90% and 99% liquid criteria. [Native tip pairs and interval ranges](reference/nose_strain.json)

![Signed normal strain versus distance from the gas surface on the finest flow grid, and the two estimates at 0.8 µm on three grids.](reference/nose_strain.png)

## Why the sign at 0.8 µm is unresolved

The finest flow cells are 4.55 µm wide. A one-cell difference centred 0.8 µm into the liquid spans −1.47 to +3.07 µm relative to the gas contour. The characteristic oxygen diffusion length during the reporting interval is 0.45–0.63 µm. The direct estimate at 0.8 µm changed from −567 to +23 to +551 s⁻¹ on 40, 64 and 88 flow cells across the channel. The transverse estimate stayed between −1,567 and −1,538 s⁻¹. On the finest grid, doubling the difference interval reduced the direct value to +195 s⁻¹. Tracking liquid-fraction contours of 0.45 and 0.55 gave +751 and +207 s⁻¹, respectively. [Grid and contour sensitivities](reference/nose_strain.json)

The diffuse-interface width also affects the direct estimate. At fixed 40-cell resolution and flow age two, reducing the nominal width from 40 to 25 µm changed the direct result at 0.8 µm from −560 to +1,884 s⁻¹. The transverse result changed from −1,567 to −1,548 s⁻¹. Both methods continued to indicate stretching at 20 and 40 µm. This is a single matched-time control. The earlier oxygen reconstructions gave −1,547 and +372 s⁻¹ at 0.8 µm on the finest grid. The raw flow supports stretching farther out. Choosing between the near-surface reconstructions still requires velocity information at the oxygen-layer scale. [Width-control run](native/reference/width_n40_w2p5.json) · [Oxygen comparison](README.md)

## Measurement and reproduction

The calculation starts with the stored laboratory velocities and phase fraction. For an outward unit normal $\boldsymbol n$, in-plane unit tangent $\boldsymbol t$ and rate-of-strain tensor $S=(\nabla\boldsymbol u+\nabla\boldsymbol u^T)/2$, the direct signed rate is $a_n=-\boldsymbol n^T S\boldsymbol n$. The transverse estimate is $a_\perp=\boldsymbol t^T S\boldsymbol t+\partial_z u_z$. In incompressible liquid these are equal. Their difference $a_\perp-a_n$ estimates the divergence residual. Normal stretching describes the separation of liquid particles in one direction and is compatible with conservation of liquid volume. [MIT fluid-kinematics notes, §1.2](https://ocw.mit.edu/courses/1-63-advanced-fluid-dynamics-of-the-environment-fall-2002/b30d6961dba0d1e694816708886d6dae_12kinematics.pdf)

At 65 positions along the nose, centred differences sample the uncorrected Cartesian velocities with the normal and tangent held fixed. The two native planes straddling the meridian give the spanwise derivative. Velocity interpolation retains all native donors and records their minimum phase fraction. The axial check uses differences between neighbouring axial stations, each averaged over the four channel-centre nodes. All derivatives are invariant to a uniform translation. The calculation uses the measured phase contour for position and orientation. It requires neither an oxygen field nor an imposed liquid speed at that contour. Manufactured velocity fields with prescribed positive and negative strain, rigid rotation, translation and nonzero divergence test both estimates. [Implementation](nose_strain.py) · [Regression tests](../../../../tests/mass_transfer/test_nose_strain.py)

From the repository root, use the project Python environment. The first command recomputes the results from the retained native inputs and checks the published record. The optional second command also reconstructs those inputs from the 33 original OpenLB snapshots and the terminal phase-width control.

```sh
module=examples.mass_transfer.taylor_oxygen.moving_film
python -m "$module.nose_strain"
python -m "$module.nose_strain" --raw-runs results/mass_transfer/taylor_oxygen/moving_film/runs
python -m "$module.plot_nose_strain" results/nose_strain.png
```

## Testing both methods on Bordel’s analytical bubble

Bordel’s cap gives a known tip stretching rate of **99.77 s⁻¹** over the first 0.8 µm of liquid. On the finest OpenLB spacing, the continuity reconstruction recovered **99.70 s⁻¹**. The reconstruction from sampled normal velocity gave **66.82 s⁻¹** on average and predicted compression at 12 of 32 starting positions. Positive numbers in this benchmark mean that two liquid particles separate in the direction perpendicular to the bubble. [Numerical results for every grid and starting position](reference/bordel_tip.json)

| Flow-cell width (µm) | Mean stretching from continuity (s⁻¹) | Mean stretching from normal velocity (s⁻¹) | Starting positions giving compression from normal velocity, out of 32 |
| ---: | ---: | ---: | ---: |
| 10.00 | 99.31 | 53.51 | 0 |
| 6.25 | 99.50 | 55.83 | 14 |
| 5.00 | 99.57 | 57.39 | 0 |
| 4.55 | 99.59 | 58.17 | 9 |
| 3.33 | 99.93 | 61.27 | 2 |
| 2.50 | 100.01 | 65.22 | 0 |
| 2.27 | 99.70 | 66.82 | 12 |

Continuity gave stretching at all 224 combinations of grid spacing and initial position. On the 2.27 µm grid its range was 99.31–100.09 s⁻¹. The results from normal velocity ranged from −67.55 to +209.52 s⁻¹. Each point in the right panel is an average over 0.10–0.20 ms for the same physical bubble. Only its starting position within one axial grid cell changes. Across the first 80 µm of the cap, the analytical rate was 97.47 s⁻¹ and the two finest-grid estimates averaged 97.42 and 67.31 s⁻¹.

![Mean stretching recovered on seven flow grids and the dependence of each tip estimate on the bubble’s starting position within a grid cell.](reference/bordel_tip.png)

### The reference flow and grid

Bordel, Kraakman and Muñoz give a 1 mm tube radius and 0.1 m/s mean liquid speed in Figure 1. I used the authors’ companion values for water at 25 °C, 0.00089 Pa s viscosity and 0.07199 N/m surface tension. The journal’s equations 77–78 give a bubble speed of 0.103189 m/s. Equations 3 and 5 then give a front-cap radius of 0.969495 mm. The two capillary numbers in these equations use the mean liquid and bubble speeds, respectively. These are model inputs and derived quantities. Figure 1 does not report a measured tip strain or uncertainty. The institutional PDF and current journal HTML display different surface conditions in equation 26. This benchmark uses the journal’s zero tangential stress condition and equations 24–31. The two coefficients in equation 31 agree with the authors’ `Kf` function. [Journal article](https://doi.org/10.1016/j.ces.2024.119949) · [Pinned companion code](https://github.com/SergioBordel/Taylor/blob/dd5b0c1c26afb9934d610cd2527228ba89d1607f/pyTaylor3.py) · [Institutional copy](https://uvadoc.uva.es/handle/10324/72936)

On the axis, the liquid speed relative to the bubble is $u_r=(2U_s-U_b)(1-R_F/r)$. It is zero at the surface. The outward velocity gradient there is $(2U_s-U_b)/R_F=99.857$ s⁻¹. The transport code measures the normal speed 0.8 µm into the liquid divided by that distance. Its first surface segment spans 0–2 µm of arclength and has a midpoint reference value of 99.773 s⁻¹. Supplying the analytical surface and velocities directly to both finite-volume reconstructions recovers this value within 0.0003 s⁻¹. The native-gradient check instead measures a derivative at a point. Its analytical target 0.8 µm ahead on the axis is 99.692 s⁻¹. [Benchmark implementation and analytical targets](bordel_tip.py)

The analytical liquid velocities are sampled at the same Cartesian cell widths and four transverse planes as the OpenLB study. The sampled spherical surface has the original four-cell phase-marker width. The existing cap extraction, liquid-only interpolation, one-cell normal-velocity correction and conservative moving-grid operator are used unchanged. The bubble translates past a fixed laboratory grid at the published-model speed. Snapshots are 25 µs apart. Halving this interval on the finest grid gave means of 99.70 and 66.82 s⁻¹ and the same 12 sign reversals. The paper’s cap retains its physical size, so each spacing resolves its curvature more finely than in our 0.4 mm square duct. [Cap extraction](nose_refinement/analysis.py) · [Moving-grid operator](oxygen_ale.py)

### Where the normal-velocity estimate loses accuracy

- **Sampling the liquid.** With the surface held fixed in the bubble frame, the normal-velocity estimate still averaged 66.82 s⁻¹ on the finest grid. Keeping the same surface and allowing interpolation across it using a smooth mathematical extension of the known liquid field gave 99.77 s⁻¹. The liquid-only interpolation loses part of the near-surface velocity gradient when the measurement sits inside one flow cell. With stationary-surface control spacings of 0.8, 0.4 and 0.2 µm, the mean liquid-only estimate recovered 99.78, 99.77 and 99.77 s⁻¹.
- **Tracking the moving surface.** At the finest spacing the tracked tip shifted by up to 0.0191 µm from its exact position. Supplying the known surface motion while retaining the same sampled liquid velocities gave 52.79–81.03 s⁻¹ across starting positions. All 32 then gave stretching. The mean stayed low. Surface tracking explains the reversals in this test, while the liquid sampling accounts for the low average.
- **Checking the velocities themselves.** A one-sided calculation using only exterior liquid cells recovered tip gradients of 99.832 s⁻¹ from axial speeds and 99.839 s⁻¹ from transverse gradients on the finest grid, against 99.857 s⁻¹ at the pole. At 0.8 µm the same checks gave 99.671 and 99.677 s⁻¹, against 99.692 s⁻¹. The original centred stencils also gave the correct sign in a smooth continuation of the field through the surface. The one-sided check uses three successive axial planes with a liquid fraction of at least 0.9. [Independent checks](../../../../tests/mass_transfer/test_bordel_tip.py)

The square-channel comparison now uses one-sided velocity differences along the full 80 µm nose. Those velocities support the continuity estimate of about 1.9 mm/s. [Liquid-side check on the OpenLB bubble](nose_refinement/README.md#oxygen-uptake-from-liquid-side-cells)

The Bordel benchmark can be replayed from the repository root.

```sh
source scripts/env.sh
module=examples.mass_transfer.taylor_oxygen.moving_film
.venv/bin/python -m "$module.bordel_tip"
.venv/bin/python -m "$module.plot_bordel_tip" results/bordel-tip.png
```

## Oxygen uptake at Bordel’s tip

The reference calculation gives **2.077 mm/s** at the tip. Sampling the flow on our 2.27 µm Cartesian grid gives the same value to three decimal places from continuity. Using the sampled normal velocity gives **2.083 mm/s** on average, 0.29% above the reference. Only the bubble’s starting position within a grid cell changes across the 32 runs. [Results for every position and oxygen grid](reference/bordel_oxygen.json)

| Flow supplied to the oxygen calculation | First 2 µm at the tip (mm/s) | First 80 µm along the nose (mm/s) |
| --- | ---: | ---: |
| Published analytical flow, independent spherical solver | 2.07717 | 2.07752 |
| Published analytical flow, moving-grid solver | 2.07703 | 2.07738 |
| Sampled flow, continuity (mean and range) | 2.07719 (2.07716–2.07723) | 2.07754 (2.07753–2.07756) |
| Sampled flow, normal velocity (mean and range) | 2.08319 (2.07154–2.09484) | 2.08291 (2.07902–2.08686) |

The entries are the oxygen flux into the liquid divided by the difference between the saturated surface concentration and the initial liquid concentration. They are time and arclength averages along the central meridian. We kept the square-channel oxygen conditions for this round-tube benchmark. The liquid starts oxygen-free, the gas surface stays saturated, and oxygen diffuses without reaction at 2.0 × 10⁻⁹ m²/s. Uptake was averaged from 0.10 to 0.20 ms after first contact. Bordel’s paper gives the flow and treats steady mass transfer. We calculated transient uptake over our own exposure interval. [Bordel et al., Eqs. 24–33](https://doi.org/10.1016/j.ces.2024.119949)

The reference solves axisymmetric advection and diffusion in spherical coordinates using the published radial and tangential velocities throughout the liquid. Halving its radial spacing from 0.025 to 0.0125 µm changed the tip rate by 0.00063 mm/s. Extending the domain from 8 to 12 µm into the liquid and from 112 to 144 µm along the cap gave the same reported rates on the matched grid. With the flow switched off, the numerical tip rate was 2.09251 mm/s, within 0.011% of the exact transient diffusion result for a saturated sphere, 2.09229 mm/s. The analytical time-mean flux per concentration difference is $D/R_F + 2\sqrt{D/\pi}/(\sqrt{t_1}+\sqrt{t_2})$. [Reference solver and boundary conditions](bordel_oxygen.py) · [Regression tests](../../../../tests/mass_transfer/test_bordel_oxygen.py)

In the moving-grid solver, halving the inner oxygen-cell width from 0.05 to 0.025 µm shifted each method’s mean tip rate by 0.0009 mm/s. Their separation stayed at 0.0060 mm/s. Compared with giving that solver the analytical velocities directly on the same oxygen grid, sampling raised the mean tip rate by 0.008% for continuity and 0.30% for normal velocity. All oxygen balances closed within 8 × 10⁻¹⁵ of cumulative gas uptake. [Oxygen refinement and balances](reference/bordel_oxygen.json)

Diffusion accounts for most of the short-time uptake in this case. Switching on Bordel’s flow reduces the tip rate by only 0.72% relative to still liquid. This explains how an error in the direction of liquid motion can give a relatively small uptake error here. Our square-channel bubble has much stronger near-surface strain, and its two nose uptake estimates differ by 9.7–21.7% on the finest local flow grid, depending on the interface and velocity-correction widths. An independent estimate using the velocities of exterior liquid cells favors the lower rate in both comparisons. [Square-channel nose comparison](nose_refinement/README.md#oxygen-uptake-from-liquid-side-cells)

To replay the oxygen benchmark from the repository root, use the project environment.

```sh
source scripts/env.sh
.venv/bin/python -m examples.mass_transfer.taylor_oxygen.moving_film.bordel_oxygen
```
