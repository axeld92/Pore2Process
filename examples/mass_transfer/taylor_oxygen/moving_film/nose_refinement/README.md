# Local OpenLB flow refinement at the Taylor-bubble nose

The two oxygen reconstructions remain separated as the OpenLB flow grid is refined around the nose. On an independent 4.55 µm background, refining to 2.27 µm increased the difference from 15.2% to 21.7%. On the 10 µm background, four successive spacings gave differences of 14.7%, 13.8%, 17.0% and 20.0%. The continuity-based rate changed by 0.7% across that series. The rate reconstructed from normal velocity first fell and then rose. The table uses four flow cells across the diffuse phase interface and one flow cell for the normal-velocity correction. The signed difference is relative to the continuity result. [Native inputs, fluxes and controls](reference/summary.json)

| Background flow cell (µm) | Local flow cell (µm) | From continuity (mm/s) | From normal velocity (mm/s) | Difference |
| ---: | ---: | ---: | ---: | ---: |
| 10.00 | 10.00 | 1.882 | 2.158 | 14.7% |
| 10.00 | 5.00 | 1.886 | 2.147 | 13.8% |
| 10.00 | 3.33 | 1.891 | 2.212 | 17.0% |
| 10.00 | 2.50 | 1.895 | 2.273 | 20.0% |
| 4.55 | 4.55 | 1.884 | 2.170 | 15.2% |
| 4.55 | 2.27 | 1.895 | 2.305 | 21.7% |

![Nose uptake from continuity and from normal liquid velocity on two background grids. Solid lines use grid-dependent interface and correction widths. Dashed lines show their fixed-dimensional controls.](reference/uptake.png)

On the 2.27 µm grid, halving the inner oxygen spacing from 0.10 to 0.05 µm gave a 21.74% difference. Increasing the number of native flow snapshots fourfold gave 21.64%. At 0.8 µm into the liquid, the raw normal-velocity gradient gives compression of 2,165 s⁻¹, while the transverse gradients give stretching of 1,502 s⁻¹. The nominal diffuse-interface thickness is 9.09 µm on this grid. The oxygen diffusion length over the reporting interval is 0.45–0.63 µm. Using either local nose rate in a channel-scale oxygen balance would carry this choice of interfacial velocity into the result.

Keeping the 88-cell parent's 18.18 µm phase thickness and 4.55 µm velocity-correction length on the 2.27 µm grid gave 1.908 and 2.092 mm/s. The difference narrowed from 15.18% to 9.65% under this fixed-parameter refinement. One refinement on this background establishes the direction of this change. A common limiting rate remains unresolved.

Tracking the 0.45 or 0.55 liquid-fraction contour on this fine grid gave differences of 19.39% and 21.89% with the original cell-based widths. All 83 paired oxygen calculations kept normalized concentrations between 0 and 0.983. The largest oxygen inventory residual was $3.76\times10^{-15}$ of the budget scale, and the largest discrepancy between swept and independently calculated cell volumes was $4.66\times10^{-14}$ of a cell volume.

At 2.50 µm, halving the oxygen spacing changed the difference from 19.97% to 20.05%. Keeping the normal-velocity correction at the original 10 µm reduced it to 15.66%. The native velocity gradients on this flow grid also give opposite signs at 0.8 µm from the gas. The direct estimate gives normal compression of 1,888 s⁻¹ and the transverse gradients give normal stretching of 1,488 s⁻¹. This measurement uses the uncorrected native velocities. The oxygen calculation separately enforces impermeability at the moving gas surface.

With the nominal phase thickness fixed at 40 µm and the velocity correction fixed at 10 µm, the differences were 14.67%, 13.09% and 12.78% on the 10, 5 and 2.5 µm grids. Between the last two, the continuity rate changed from 1.909 to 1.917 mm/s and the measured-normal rate from 2.158 to 2.162 mm/s. Both raw strain measures then gave stretching at 0.8 µm, at 1,304 and 1,372 s⁻¹ on the 2.5 µm grid. Agreement on this local strain sign still leaves a difference in the two reconstructed uptake rates. In the same 40 µm-thick phase field, shortening the normal correction to 2.5 µm raised the difference to 29.58%.

The inverse phase gradient at the 0.5 contour gives widths of 45.73, 41.78 and 40.65 µm in the fixed-width series. At the finest of these spacings the root-mean-square difference between normal liquid speed and contour speed was 7.47 mm/s. Both reconstructions impose an impermeable gas surface, and the distance over which the measured velocity is corrected therefore matters to the predicted oxygen supply.

Enlarging the 2.5 µm patch from 120 × 84 × 56 to 148 × 100 × 80 cells increased its share of the channel from 3.45% to 7.23%. The two rates changed by 0.18% and 0.17%, respectively. The difference between them was 19.96% in the larger patch. At 5 µm, starting the local flow 0.10 ms earlier gave a 13.96% difference, and doubling the interval between coarse boundary snapshots gave 14.03%, compared with 13.83% in the nominal run.

At their original spacing, the local patches reproduced both rates calculated from the corresponding full-channel velocity fields to within 0.02%. The from-rest parent runs also reproduced every retained phase and velocity moment at 10,164 overlapping space-time stations on the 40-cell grid and 47,520 on the 88-cell grid. The earlier full-length oxygen strip on the 88-cell flow gave 1.884 and 2.169 mm/s. The common 112 µm buffered strip used here gave 1.884 and 2.171 mm/s on that original full-channel flow.

## Oxygen uptake from liquid-side cells

**The liquid velocities support the lower, continuity-based nose uptake of about 1.9 mm/s.** On the 2.27 µm flow grid, the original estimates were 1.895 mm/s from continuity and 2.305 mm/s from normal velocity. The table gives a third estimate based on the slope of the measured normal velocity outside the diffuse interface. Rates are oxygen flux divided by the initial concentration difference, averaged from 0.10 to 0.20 ms after oxygen exposure began. The nose covers the first 80 µm of arclength along the central meridian. [Numerical results and inputs](reference/liquid_side.json)

| Minimum liquid fraction of every velocity donor | Distance to first sample (µm) | Measured normal stretching across the nose (s⁻¹) | First 2 µm at the tip (mm/s) | First 80 µm of nose (mm/s) |
| ---: | ---: | ---: | ---: | ---: |
| 90% | 5.68–7.95 | 1,695 | 1.774 | 1.866 |
| 95% | 6.82–9.66 | 1,524 | 1.802 | 1.891 |
| 99% | 10.23–13.64 | 1,305 | 1.835 | 1.922 |

The resolved liquid stretched at every sampled nose station and contributing snapshot at all three cutoffs. At flow age $t^*\simeq 2$, for example, two adjacent axial planes 5.69 and 7.97 µm ahead of the tip gave laboratory speeds of 0.29489 and 0.30115 m/s. The liquid farther from the surface was moving faster, giving 2,755 s⁻¹ of stretching. In the first 0.8 µm, the original oxygen reconstructions implied mean nose stretching of 1,496 s⁻¹ from continuity and compression of 1,197 s⁻¹ from normal velocity. The raw liquid-side velocities establish the direction farther out. The nearest qualifying donor lay 5.05 µm from the surface along the local normal, while the oxygen diffusion length was 0.45–0.63 µm. The inferred uptake therefore depends on how the velocity varies across the unsampled gap. [Axial cell pairs, donor distances and strain](reference/liquid_side.json)

Each surface station used four velocity samples along its outward normal, one flow-cell width apart. Each sample required all eight contributing OpenLB cells to meet the cutoff, including both cells straddling the central plane. We excluded the patch’s prescribed boundary cells. The phase field locates the moving surface. The liquid cells alone supply the velocities. For the table we fitted a line with a free intercept, used its normal velocity differences, and imposed zero relative normal flow at the gas surface. A second fit fixed the intercept to the independently tracked surface speed. We tested both versions with a quadratic profile and moved the sampling band one cell farther into the liquid. All 16 fits on the finest nominal grid gave rates closer to continuity. They spanned 1.690–2.003 mm/s. This spread describes sensitivity to extrapolation choices. [Implementation](liquid_side.py) · [Individual-cell masks](reference/liquid_side_masks.npz)

The same preference held at flow spacings of 5.00, 4.55, 3.33 and 2.50 µm. On the 2.27 µm grid, increasing the number of velocity snapshots from 11 to 41 changed the 90% linear estimate from 1.8660 to 1.8657 mm/s. Halving the inner oxygen-cell width from 0.10 to 0.05 µm gave 1.8614 mm/s. Holding the dimensional phase width and original velocity-correction length fixed on this grid gave 1.913 mm/s from the liquid-side fit, compared with 1.908 from continuity and 2.092 from sampled normal velocity. [Grid, time and interface-width checks](reference/liquid_side.json)

We also applied the fits to Bordel’s analytical round-tube flow at eight starting positions on the 2.27 µm grid. At the same 0.10 µm oxygen spacing, supplying the analytical velocities directly gave 2.08187 mm/s over the first 80 µm. All 64 one-sided fits recovered that rate to within 0.091%. [Bordel et al.](https://doi.org/10.1016/j.ces.2024.119949) · [Matched oxygen reference](../reference/bordel_oxygen.json) · [Regression tests](../../../../../tests/mass_transfer/test_liquid_side_nose.py)

The first command below replays the study from the retained velocities and individual-cell phase masks. The second also verifies those masks against the original OpenLB slices.

```sh
source scripts/env.sh
module=examples.mass_transfer.taylor_oxygen.moving_film.nose_refinement.liquid_side
.venv/bin/python -m "$module"
.venv/bin/python -m "$module" --raw-runs results/mass_transfer/taylor_oxygen/nose_refinement
```

## Measurement

The quantity of interest is oxygen flux into the liquid divided by the difference between interfacial saturation and the initial liquid concentration. The calculation follows the first 80 µm of arclength from the gas tip on the central meridian of the 400 µm square duct. The gas holds the liquid surface at saturation for 0.20 ms. Rates in mm/s are weighted by gas-face length and time over the second half of the exposure. All grid sizes use the same physical times, diffusivity and scalar mesh. The two reconstructions use the same moving gas surface and tangential liquid flow. One obtains normal flow from volume continuity and the measured spanwise gradient. The other uses the measured normal velocity with a correction that enforces zero penetration at the moving gas surface. [Parent oxygen study](../README.md) · [Numerical protocol](protocol.toml)

## Local flow solve

The original periodic three-dimensional OpenLB simulation starts from rest. At 85 physical times it records pressure, liquid fraction, laboratory velocity and the departures of both D3Q19 populations from their respective equilibria in a volume enclosing the moving nose. The nominal fine patch spans approximately 0.70 channel widths axially, 0.51 transversely in the central plane and 0.33 across that plane. It stays fixed in the laboratory frame while the bubble moves through it. The global channel supplies the two outer layers on every face through trilinear interpolation in space and linear interpolation of the reconstructed populations in time. Inside the patch, the stock multiphase TRT momentum lattice and conservative Allen–Cahn lattice collide and stream at every fine step. OpenLB recomputes phase gradients, density and interfacial force there. Coupling is one-way, so the fine solution cannot change the parent pressure field or overall bubble trajectory. [Parent observer](parent.cpp) · [Fine flow solver](patch.cpp) · [OpenLB 1.9r0 release and source](https://www.openlb.net/download/) · [Two-lattice phase-field formulation](https://doi.org/10.1103/PhysRevE.97.033309)

The phase-force stencil at the outermost prescribed node reaches outside the patch. On the 10 µm same-spacing replay, its largest velocity error was 0.91 m/s. Both outer population layers are prescribed again after streaming. The corresponding maximum errors on the four observation planes were 0.033 mm/s in the inner prescribed layer and 0.228 mm/s among evolved nodes. The full 80 µm nose measurement was at least 5.2 native spacings from the outermost in-plane centres on the 10 µm grid and 22.5 spacings away on the 2.5 µm grid, including its normal sampling depth. [Per-layer checks and sample clearance](reference/summary.json)

For a spatial refinement ratio $r$, the fine grid takes $r^2$ steps per parent step. Under this diffusive scaling both grids use the same lattice viscosity, phase mobility and even and odd relaxation times. Lattice velocity scales as $1/r$, pressure as $1/r^2$, force per unit mass as $1/r^3$ and surface tension as $1/r$. In the bulk, even and odd momentum departures are transferred at orders $r^{-2}$ and $r^{-3}$. The corresponding even and odd phase departures scale as $r^{-2}$ and $r^{-1}$. These leading-order transfers prescribe the startup state and outer shell. The four-cell interface refinement also sharpens the injected phase profile using the parent's tanh distance coordinate, preserving its 0.5 contour. The fixed-dimensional-width control transfers the parent phase profile directly. [Transfer and time stepping](patch.cpp) · [Run schedule](run.py)

The first trial used acoustic scaling, which changes the lattice relaxation times on each level. A homogeneous accelerating-liquid test exposed a change in the force applied by the stock TRT/Liang combination. In uniform liquid the odd collision relaxes the half-force velocity at rate $\omega_-$, while the explicit force uses $\omega_+$. The momentum increment per step is therefore $[1+(\omega_--\omega_+)/2]g$. The parent relaxation times give a factor of 0.5250984252. Diffusive scaling preserves that response on all tested levels. The native acceleration test compares the same elapsed time and velocity units at 1×, 2×, 3× and 4×. [Native test](uniform.py)

Eleven snapshots of the fine liquid fraction and velocities supply the moving oxygen calculation. Each snapshot includes the four native planes straddling the channel meridian. The 0.5 contour, normals and spanwise curvature are extracted afresh at each resolution. Liquid-side donors provide velocities along the outward normal. The inner oxygen spacing is 0.10 µm, and the liquid region extends 12 µm from the gas. Extending the computed strip to 112 µm of arclength leaves a 32 µm buffer after the reported nose. Separate calculations halve the inner oxygen spacing, shorten the buffered strip, use alternate velocity snapshots and hold the measured-normal correction length fixed in physical units. The unmasked native velocities also supply independent estimates of signed strain at 0.8 µm from the gas. [Cap extraction and oxygen integration](analysis.py) · [Independent velocity-gradient method](../NOSE_STRAIN.md)

## Reproduction

From the repository root, the following commands replay the published oxygen data from the retained native moments and run the analytical transport tests.

```sh
source scripts/env.sh
module=examples.mass_transfer.taylor_oxygen.moving_film.nose_refinement
.venv/bin/python -m "$module.study"
.venv/bin/python -m "$module.plot" results/nose-uptake.png
.venv/bin/python -m pytest -q tests/mass_transfer/test_local_nose_refinement.py
```

The native replay uses the pinned OpenLB installation described in the parent study. This example runs a 2× patch on the 40-cell background. The equivalent command-line options include `--fixed-width` to retain the dimensional interface width, `--wide` to enlarge the domain, `--start-age 1.5` for an earlier start and `--stride 2` for alternate coarse boundary snapshots. Each native run writes to a fresh directory under the ignored results tree. [Native setup](../native/README.md)

```sh
.venv/bin/python -m "$module.run" build --target parent
.venv/bin/python -m "$module.run" build --target patch
.venv/bin/python -m "$module.uniform"
.venv/bin/python - <<'PY'
from examples.mass_transfer.taylor_oxygen.moving_film.nose_refinement import run, study
parent = run.parent(40, threads=8)
patch = run.patch(parent, ratio=2, threads=4)
study.publish([patch], run.RUNS/"replay-n40-r2")
PY
```

The 2× patches on the 88-cell background also use `--dense-output`. This stores 41 native observations over the same interval. Selecting every fourth observation restores the common 11-frame comparison before differentiating the centroid motion. Replaying 21 and 41 frames tests time resolution on the finest local grid.
