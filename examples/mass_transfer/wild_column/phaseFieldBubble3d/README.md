# Air bubbles in water with OpenLB

The **[gravity-on study](RISE.md)** reached 100 ms on both grids without a prescribed drag law. The bubble rose at 158–159 mm/s over the last 10 ms and was still accelerating. The [water velocity fields](reference/rise_water.png) show upward flow ahead of the bubble in the periodic box. A terminal drag coefficient remains undetermined.

## Can OpenLB keep an air bubble still in water?

**[Conservative Allen–Cahn kept the air density and integrated gas volume stable for 50 ms](ALLEN_CAHN_50MS.md).** Refinement from 48 to 72 cells across the bubble reduced peak artificial water speed over the final 5 ms from 0.414 to 0.186 mm/s. The pressure jump on the finer grid averaged 1.06% below the Laplace reference during this interval. Residual currents remained.

The [initial 15 ms study](ALLEN_CAHN.md) compares the two phase models with and without flow. It also checks the effect of surface tension and the startup transient.

With gravity off, a spherical bubble at equilibrium should leave the water still. The initial diffuse interface can take time to relax. To trust a rising-bubble calculation we need the artificial motion to decay, the gas volume to settle and the result to hold on finer grids.

This test uses OpenLB 1.9r0 for both phases, surface tension, velocity and diagnostics. It takes no drag, rise speed, flow field or holdup from the [earlier hybrid study](../free_rise/REPORT.md). It does not calculate drag, column holdup or oxygen transfer.

The [5 ms refinement study](REFINEMENT.md) follows the liquid speed, density and gas volume on grids with up to 48 cells per diameter. It also tests starting at the target gas volume, initializing the pressure difference across the interface and using regularized momentum collision.

The [flat-interface study](FLAT_INTERFACE.md) removes curvature and tests whether the starting phase profile drives the flow. It includes a separate 2D check against Ju et al. and a 3D air–water comparison with the same OpenLB application used for the bubble.

The [DTU benchmark](DTU_BENCHMARK.md) repeats the 48-cell refinement case on a Mac and on a DTU compute node. It compares OpenMP and MPI timings, checks the bubble diagnostics over 5 ms and compares the fields across MPI partitions at step 36.

**The Cahn–Hilliard [50 ms test](RELAXATION_50MS.md) stopped at 7.996 ms.** The lightest cell reached a negative density even though gas volume had stayed within 0.268% of its initial value. The separate flat-interface control completed 50 ms. These Cahn–Hilliard settings cannot support a longer rise or drag calculation.

The [native penalty test](PENALTY.md) delayed the first rejected sample from 7.996 to 8.246 ms. The low-density shell remained inside the bubble. The seven shared peaks in water speed agreed to three decimal places.

**The [zero-velocity control](PHASE_ONLY.md) reproduced the density collapse at 8.038 ms.** Evolving only the Cahn–Hilliard lattice produced the same low-density shell while conserving the integrated gas volume. The flat control kept positive density through 15 ms.

The [72-cell refinement](PHASE_REFINEMENT.md) also failed at zero velocity. Keeping the physical interface thickness fixed gave a first negative density at 7.871 ms. Thinning the interface by one third on the same grid moved it to 3.956 ms.

## Original 1 ms test

At the target surface tension of 0.07005 N/m the table shows the time of the first failed **sample** or completion of the requested 1 ms. The actual final time rounds to 0.9995 ms. TRT and interface TRT are two stock OpenLB momentum collision models.

| Cells across diameter | Interface width in cells | TRT | Interface TRT | Initial minimum density (kg/m³) |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 4 | Completed | Completed | 6.95 |
| 16 | 4 | Stopped at 0.416 ms | Stopped at final sample | 1.93 |
| 24 | 4 | Stopped at 0.208 ms | Stopped at 0.292 ms | 1.15 |
| 16 | 6 | Completed | Completed | 9.60 |
| 24 | 6 | Stopped at 0.666 ms | Completed | 1.73 |

At 24 cells and width 4 the minimum density is close to the specified air density of 1.138 kg/m³. Neither model completes that run. The 12-cell runs last longer, but the diffuse transition occupies so much of the bubble that even its lightest fluid is six times as dense as the specified air.

The default case uses interface TRT at 24 cells with width 6. This keeps the same physical interface width as 16 cells with width 4, about 0.417 mm. The highest sampled liquid speed reaches **7.84 mm/s** and ends at **1.25 mm/s**. The integrated gas volume falls by **0.36%**. Initially the diffuse gas volume already exceeds that of a sharp sphere of the nominal diameter by **15.4%**. This initial size bias is separate from the subsequent drift.

Both 16-cell controls with surface tension removed remain still to numerical precision. Halving the time step at 16 cells with width 4 does not restore stability. At 24 cells with width 4, varying the interface TRT relaxation time from 1 to 0.6 or 1.6 also fails. These checks implicate the coupled interface calculation. They do not isolate a specific operator or establish a limitation of OpenLB.

## Physical and numerical inputs

- [Wild, Mast and Takors, Fig. 4 and §2.4](../../../../literature/sources/wild2023/evidence.toml) give a Sauter diameter of about 1.67 mm for deionized water at 37 °C and 0.59 cm/s superficial gas velocity. They measured bubble sizes in a separate optical chamber. No distinct uncertainty bar is visible for this point. We use the digitized diameter for one nominal sphere. There is no gas feed in this test.
- The [material scenarios](../free_rise/protocol.toml) use water density 993.3 kg/m³, water kinematic viscosity 6.96 × 10⁻⁷ m²/s, air density 1.138 kg/m³ and air dynamic viscosity 1.90 × 10⁻⁵ Pa s. These are property inputs, separate from Wild’s measurements.
- The periodic cube spans three nominal diameters. Both lattices use D3Q19. The initial velocity and hydrodynamic pressure are zero. OpenLB’s `SphericalInterface3D` sets the liquid phase field φ. The first sample follows the first force evaluation, so its reported velocity can already include a half-step force correction.
- The [application](openlb/phaseFieldBubble3d.cpp) follows the installed `contactAngle3d`, `flatInterfaceEOC2d` and `bubbleChannel2d` examples. It uses `WellBalancedCahnHilliardBGKdynamics` for the phase field, `ChemPotentialPhaseFieldProcessor`, `WellBalancedCahnHilliardPostProcessor` with `LinearTauViscosity`, and either `MultiPhaseIncompressibleTRTdynamics` or `MultiPhaseIncompressibleInterfaceTRTdynamics` for momentum.
- The phase relaxation time is 0.8. The liquid relaxation times 0.500375, 0.5005 and 0.50075 at 12, 16 and 24 cells keep the velocity conversion constant. The corresponding sampling intervals are 12, 16 and 24 steps. The half-step checks use 0.50025 and 32 steps at 16 cells.

## Reproduction

Use the project’s existing external build helper from the repository root. It checks the OpenLB distribution and uses its `onlysample` target. All generated files stay outside OpenLB.

```sh
source scripts/env.sh
case_dir=examples/mass_transfer/wild_column/phaseFieldBubble3d
build_dir="$PWD/.local/wild_column/phaseFieldBubble3d"
result_dir="$PWD/results/mass_transfer/wild_column/phaseFieldBubble3d"
.venv/bin/python -c "from pore2process_demo.runtime.openlb import build_case; build_case('$case_dir/openlb', '$build_dir', '$result_dir/build')"
mkdir -p "$result_dir/repeat"
cd "$result_dir/repeat"
export OMP_NUM_THREADS=1
"$build_dir/phaseFieldBubble3d" > default.log
"$build_dir/phaseFieldBubble3d" --RESOLUTION 16 --LATTICE_RELAXATION_TIME 0.5005 --LATTICE_STAT_ITER_T 16 --INTERFACE_WIDTH 4 --SURFACE_TENSION 0 > control.log
```

The [original reference record](reference/rest.json) contains the exact argument lists, build hashes, exit codes and sampled outputs for the 16 runs made at commit `3cba5fc`. Append any run’s `options` to the same executable. An empty list uses the defaults. The application returns 1 if a diagnostic detects a nonfinite state, nonpositive density or peak lattice speed at least 0.1. Nine runs triggered a stop. A normal exit means only that the case ran to the end.

Each row records the step, physical time, cell count, integrated gas volume in cell units, extrema of φ, minimum physical density from the momentum lattice, maximum speed anywhere and maximum speed in liquid cells (φ > 0.99). Gas volume is the sum of 1 − φ times the cell volume. The density and velocity reductions use OpenLB functors. For a zero velocity field, the maximum functor returns its positive initialization value of about 2.23 × 10⁻³⁰⁸ m/s.

The application appends the mean density within d/8 of the bubble centre, the number of sampled cells, both extrema of chemical potential in Pa and total kinetic energy in J. The flat mode uses a band of air in place of the central sphere. The original first nine columns are unchanged. The slab, phase relaxation, volume matching and pressure initialization options are off by default.

With `--PHASE_ONLY 1` the momentum lattice stays idle throughout the run. Cahn–Hilliard skips the coupling. With `--USE_ALLEN_CAHN 1` OpenLB keeps the phase flux active even when velocity is zero, as described in the [Allen–Cahn protocol](ALLEN_CAHN.md#what-changed). In phase-only mode OpenLB applies the same mixture rule to the current phase field for the density diagnostics and checks that the phase velocity and source remain zero. With VTK enabled, `--LATTICE_VTK_ITER_T` optionally sets a positive interval for intermediate field exports. The default of zero preserves final output only.
