# Frozen Taylor-bubble flow for local oxygen calculations

The local oxygen calculation uses the lower symmetry-plane meridian of the baseline OpenLB Taylor bubble. The reference contains liquid velocities and geometry from the forward tip to the centre of the wall film. The 16-, 24- and 32-cell inputs come from the earlier carrier simulations. A 40-cell carrier was run from rest with the same model, forcing and final dimensionless time. A separate 24-cell input tests the thickness of the diffuse phase interface. The [source and geometry record](reference/audit.json) contains each native field and history digest, the producing binary digest, and checksums for the scalar solver inputs.

## Flow-grid refinement

The table uses the scenario scaling of 400 µm for channel width $H$ and 0.5 m/s for reference speed $U_0$. The carrier has reference Reynolds number 8, capillary number 0.08 and gas-to-liquid density ratio 0.2. The dimensional film thicknesses depend on this choice. The local phase and velocity fields are numerical predictions on that carrier.

| Cells across the channel | Film thickness at the bubble centre (µm) | Liquid centres in film | Surface speed along film, $u_t/U_0$ | $u_t/U_0$ at 12 µm into film | Tip distance ahead of centroid, $x/H$ | Tip curvature, $H\kappa$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 27.238 | 1 | 0.4777 | 0.4777 | 0.89655 | 3.756 |
| 24 | 23.302 | 1 | 0.5243 | 0.5243 | 0.86431 | 3.475 |
| 32 | 21.451 | 2 | 0.4598 | 0.5208 | 0.85879 | 3.377 |
| 40 | 20.205 | 2 | 0.4900 | 0.5313 | 0.85720 | 3.323 |

Refining from 32 to 40 cells reduced the central wall gap by 5.81% and increased the surface tangential speed there by 6.55%. The tip location changed by 0.19% and its principal curvatures by 1.62%. On the 40-cell grid the integrated gas volume drifted by at most 0.162%. Its bubble speed was $0.57664 U_0$ and the last two quarter-window estimates differed by 1.31%. Surface liquid velocities on this snapshot point toward the nose at $s/H=0.25$ and toward the centre of the bubble at the wall film. The sign reversal occurs at approximately $s/H=0.3775$.

At fixed 24-cell resolution, reducing the phase-interface width from four to three lattice cells changed the central gap from 23.30 to 21.19 µm. On the 40-cell grid, interpolating velocity with donors from both phases gives a central film surface speed of $0.4553 U_0$, compared with $0.4900 U_0$ for the liquid-only extraction. With only two liquid centres across the 40-cell film, the shear within a few micrometres of the surface remains uncertain. A finer oxygen grid still inherits this velocity uncertainty.

## Profile convention

- The velocity frame moves at the slope of the unwrapped gas-centroid trajectory over the last quarter of the native run. Axial $x/H=0$ passes through the final gas-volume Fourier centroid. The duct centre is $y/H=z/H=0$, and the lower wall is at $y/H=-0.5$.
- The extractor interpolates the phase fraction to $z=0$, traces its 0.5 contour and samples that polyline at arc-length increments no larger than $0.004H$. The tangent points from the forward tip toward the centre of the bubble along the lower side. The normal points from gas into liquid. Both principal curvatures come from derivatives of the phase field on the native grid and are positive for a sphere with its outward normal.
- At each station the normal-coordinate samples run to $0.08H$ in increments of $0.001H$. Velocity interpolation uses the centre-plane averages of the two native $z$ neighbours and bilinear weights renormalized on liquid donors. The wall contributes its exact bubble-frame no-slip velocity. Samples beyond the wall are marked NaN. The underlying velocity resolution is set by the native lattice.
- The exported spanwise strain comes from the difference between $u_z$ at the native planes immediately above and below $z=0$. The raw normal velocity at the reconstructed interface is retained. A transport solver applying no penetration at a frozen interface should impose it consistently when constructing its face fluxes.

| NPZ field | Meaning |
| --- | --- |
| `s_H`, `x_H`, `y_H` | Arc length from the tip and Cartesian surface coordinates, all scaled by $H$ |
| `tangent_xy`, `normal_xy` | In-plane unit vectors, one row per station |
| `curvature_s_H`, `curvature_z_H` | $H\kappa$ in the meridional and perpendicular directions |
| `eta_H`, `wall_distance_H` | Normal offsets and distance along each outward normal to the duct wall. The tip ray is parallel to the wall |
| `ut_U0`, `un_U0`, `duz_dz_H_U0` | Tangential velocity, normal velocity and spanwise strain on the station-by-offset grid |
| `ub_U0`, `cells_across_H` | Bubble speed and native carrier resolution |

## Reproduce or verify

From the repository root, verify the compact inputs and run the independent spherical geometry check.

```sh
source scripts/env.sh
uv run python -m examples.mass_transfer.taylor_oxygen.carrier_audit.check
```

For the synthetic sphere, the meridian radius, quarter-circle length and both principal curvatures converge under refinement. The maximum relative radius, length and curvature errors at 40 cells are 0.157%, 0.0900% and 0.232%, respectively. Constant velocity and imposed spanwise strain recover their prescribed components within floating-point roundoff.

To regenerate the profiles from a clean source checkout, first build the native binary and run the [baseline matrix](../README.md). Set `baseline_dir` to the printed full run directory containing `hydro.bin` and `hydro.csv` for the 16-, 24- and 32-cell calculations. The following commands run the additional 40-cell carrier into a fresh directory and regenerate all profiles.

```sh
refinement_dir="results/mass_transfer/taylor_oxygen/runs/flow-refinement-40"
uv run python -m examples.mass_transfer.taylor_oxygen.carrier_audit.refine --output "$refinement_dir"
uv run python -m examples.mass_transfer.taylor_oxygen.carrier_audit.extract --input "$baseline_dir" --extra "$refinement_dir" --output "$refinement_dir/profiles"
uv run python -m examples.mass_transfer.taylor_oxygen.carrier_audit.check "$refinement_dir/profiles"
```

On the original machine, omitting `--input` reuses the baseline files recorded in the [Taylor-bubble study](../reference/summary.json). The retained 40-cell native folder is `results/mass_transfer/taylor_oxygen/runs/20261202T143909Z-carrier-n40-5748d0f4`.
