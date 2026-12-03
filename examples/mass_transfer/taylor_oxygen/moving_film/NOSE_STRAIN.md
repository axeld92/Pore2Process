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
