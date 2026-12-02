# Motion of the gas–liquid interface

The carrier calculation supplies eleven snapshots of the moving bubble. The channel width is $H=400$ µm and the reference speed is $U_0=0.5$ m/s in the oxygen scenario. The 0.20 ms exposure runs from $t^*=1.875$ to $2.125$, with $t^*=tU_0/H$. Two guard frames bracket the exposure. Each measurement uses the recorded native time. Rounding a target time to an integer OpenLB step changes the exact spacing slightly.

## Interface and liquid velocity

The native snapshots record the liquid fraction $\phi$ and three laboratory velocity components on four adjacent $z$ planes of the square channel. The compact source stores five double-precision quantities per cropped grid point. They are the mean $\phi$ of the two inner planes, the mean $\phi$ of the two outer planes, the inner-plane means of $u_x/U_0$ and $u_y/U_0$, and the difference in $u_z/U_0$ between the inner planes. The inner pair is at $z/H=\pm1/(2N)$ and the outer pair at $\pm3/(2N)$. The source retains exact laboratory grid alignment, unwrapped gas centroid, native times, gas inventories and checksums of every native slice.

The existing contour tracer follows the $\phi=0.5$ line in the forward, lower quadrant of the central plane from the nose to the transverse line through the gas centroid. The outward unit normal $\boldsymbol n$ points from gas into liquid. The tangent points towards the wall film. The 257 stations share a normalized arc coordinate. Their physical arc lengths and positions evolve with the contour. Gradients of the native phase field give the normal and both signed curvatures. The symmetry-plane approximation uses the two central $z$ planes. The native series manifest reports their measured reflection asymmetry.

At a station at time $t_i$, the algorithm fixes its position and normal in the laboratory frame. On each neighboring snapshot it bisects along that fixed ray to locate the new crossing, giving the signed distance $d_j$ in units of $H$. A quadratic derivative at the recorded timestamps gives the local normal speed $V_{\Gamma,n}^{\rm lab}=H\,d'(t_i)$. An outward-moving gas surface has positive normal speed. The centroid speed $U_c$ comes from the derivative of the unwrapped periodic gas centroid. The transformed normal speed is $V_{\Gamma,n}^{\rm lab}-U_c n_x$. Repeating the crossing search in centroid-aligned fields gives an independent check. Two further checks differentiate matched arc-station coordinates and repeat the crossing search on every second native snapshot. The doubled-cadence comparison uses only times with fully centered support in both series.

Two interpolations of the carrier velocity sample each normal. The first renormalizes bilinear weights on nodes where $\phi>\theta$, including a zero-velocity laboratory wall. The second uses all phase donors. Both sample the same underlying velocity. The difference $u_n-V_{\Gamma,n}$ is invariant under translation of the reference frame. It measures how closely the sampled liquid follows the chosen level surface. The discrepancy combines donor interpolation, spatial and temporal resolution, and the motion of a finite-width phase marker. Its value alone cannot identify a physical interfacial mass flux. The $\theta=0.45$ and $0.55$ controls move the sampled contour and change donor eligibility together. Holding $\theta$ fixed while switching to the all-donor field isolates the donor choice.

One velocity sample across the nine grid and level combinations initially had no liquid donor. At $N=88$, $\theta=0.45$, $t^*=2.03123$ and $s/H=0.60744$, interpolation along the polygon placed the zero-offset sample at native $\phi=0.449515$. Locating the exact bilinear crossing along its normal moved the velocity query 0.00966 µm outward. The stencil there has positive liquid weight. The gas-surface geometry and its measured speed use the traced contour throughout. Each per-level JSON records any corrected sample, including its actual liquid fraction and support weight. A regression test varies every gas-side velocity and checks that all liquid-donor results remain identical. [Corrected N88 shoulder sample](reference/kinematics_n88_phi45.json)

The ray measurement gives the motion of the intersection with the central plane. If the three-dimensional interface normal has spanwise component $n_z$, its normal speed is $V_{\rm cut}\sqrt{1-n_z^2}$. The three-dimensional liquid-minus-interface residual is

$$
r_{3D}=r_{\rm cut}\sqrt{1-n_z^2}+u_z n_z.
$$

This follows by taking the time derivative of the same level function at fixed $z$. Both expressions use the same laboratory or translating frame. A global loss of reflection symmetry can occur away from the oxygen patch, so this projection needs local checks. At the middle $N=64$ frame, the native unsymmetrized inner planes give $n_z=8.46\times10^{-7}$ near nose $s/H=0.101$ and $9.51\times10^{-7}$ near wall-film $x/H=0.201$. At both stations the liquid-donor term $|u_z n_z|$ is below $5\times10^{-11}$ mm/s. Its maximum over both regions and the full exposure is $1.4\times10^{-7}$ mm/s. [N64 native reflection record](native/reference/reflection_n64.json)

Nose averages use $0\leq s/H\leq0.20$. Wall-film averages use $0.10\leq x/H\leq0.30$, where $x$ is measured forward from the instantaneous gas centroid. Within each snapshot, first and second moments weight each station by its physical meridional arc per unit transverse width and divide by the total arc of the region. The reported values average these moments over the exposure. Pairwise comparisons use common physical $s/H$ in the nose and common $x/H$ in the film, then interpolate at the same nine physical times. Their RMS measures changes at matched locations. The midpoint clearance and liquid-node count are measured separately at $x/H=0$. The native phase-field width is four flow cells on every grid, so its physical width falls with refinement. Between-grid changes include both the spatial discretization and the change in diffuse-interface thickness.

## Compact replay

Run the commands below from the repository root using the project Python environment. The first command regenerates time-resolved profiles and JSON in the ignored results directory in a few seconds. Each further grid requires its own compact source file.

~~~sh
python -m examples.mass_transfer.taylor_oxygen.moving_film.kinematics \
  examples/mass_transfer/taylor_oxygen/moving_film/reference/kinematic_input_n40.npz \
  --levels .5 .45 .55
python -m examples.mass_transfer.taylor_oxygen.moving_film.kinematic_controls \
  --output results/mass_transfer/taylor_oxygen/moving_film/kinematics/controls.json
python -m pytest -q tests/mass_transfer/test_moving_kinematics.py
~~~

The extraction command also accepts a completed native run directory. It checks the SHA-256 of the history and of every binary slice before creating the compact input. An optional records directory receives the retained compact source and statistical JSON. The profiles remain under the results directory by default. The published per-grid JSON carries the file hashes of the compact source, native manifest, derived profile and both extraction modules.

In each derived NPZ, time is the outermost dimension and the meridional station is next. Velocities also have a normal coordinate $\eta/H$ from zero to 0.08 in increments of 0.001. Samples beyond the wall carry NaN. The $x/H$ coordinate is relative to the instantaneous centroid. Adding the recorded centroid $x/H$ recovers the lab position. Tangential and normal fluid velocities are normalized by $U_0$ and refer to the translating centroid frame. The transverse gradient is normalized by $U_0/H$. All interface speeds carry m/s. The compact source is double precision throughout. The six derived velocity and gradient arrays use single precision after interpolation.

## Verification and resolution

A circle translating at 0.300 m/s tests the frame transform on a fixed lab grid. At a 25 µs cadence the RMS laboratory normal-speed errors are 2.19, 0.336 and 0.067 mm/s at $N=32,64,128$. An accelerating translating ellipse independently changes both semiaxes. Its analytical normal speed follows from $-\partial_t F/|\nabla F|$ for the elliptical level function. At $N=128$ the RMS lab errors are 11.72, 3.01 and 0.758 mm/s at 50, 25 and 12.5 µs. The regression tests require decreasing errors under spatial and temporal refinement, with an RMS speed error below 2 mm/s on the finest space–time ellipse calculation. An inclined planar marker checks the displacement sign. An irregular time grid checks quadratic differentiation. At the middle $N=40$ frame the traced positions reproduce the frozen reference within $10^{-12}H$. After matching arc stations and recovering laboratory velocities, the RMS normal differences are 0.272 mm/s at the interface and 0.043 mm/s at 4 µm.

The $\theta=0.50$ midpoint clearance changes by 0.19 µm between the two finest flow grids. In that refinement the wall-film liquid-donor normal-velocity mismatch falls from 6.04 to 4.15 mm/s. All velocity columns below are RMS values in mm/s. The cadence columns give the change in laboratory interface speed when the snapshot interval is doubled.

| Cells across channel | Mean midpoint clearance (µm) | Liquid centres | Nose liquid donors | Nose all donors | Film liquid donors | Film all donors | Cadence change, nose / film |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 20.21 | 2 | 7.56 | 8.51 | 9.19 | 0.82 | 1.91 / 0.11 |
| 64 | 19.02 | 3 | 3.83 | 3.04 | 6.04 | 0.91 | 0.38 / 0.19 |
| 88 | 18.83 | 4 | 3.51 | 1.75 | 4.15 | 0.70 | 0.58 / 0.24 |

At matched positions, the RMS change in laboratory interface speed between 64 and 88 cells is 2.95 mm/s at the nose and 1.00 mm/s in the wall film. The liquid-donor residual changes by 1.29 and 4.52 mm/s respectively. At $N=88$, changing $\theta$ from 0.45 through 0.50 to 0.55 gives mean midpoint clearances of 19.79, 18.83 and 17.86 µm and film liquid-donor RMS residuals of 3.08, 4.15 and 6.43 mm/s. For scale, $\sqrt{D/t}=3.16$–4.47 mm/s at $D=2\times10^{-9}$ m²/s over 0.10–0.20 ms. Interpolating the liquid velocity at the finite-width phase field still matters to the oxygen calculation at the finest mesh. [Matched-grid comparisons](reference/kinematic_grids.json) · [N88 marker comparison](reference/kinematic_levels_n88.json)
