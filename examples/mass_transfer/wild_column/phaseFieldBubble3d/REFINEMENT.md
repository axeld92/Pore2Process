# Does a stationary bubble stay still on a finer grid?

**The gas volume and core density stayed close to their targets on the finest grid. The liquid kept moving.** At 48 cells per diameter the peak liquid speed was 1.55 mm/s in the first millisecond and 1.54 mm/s in the fifth. The root mean square of the sampled speed maxima fell from 1.16 to 1.00 mm/s. Neither measure approached zero over 5 ms.

Eight of the 13 OpenLB runs reached 5 ms. Five hit the numerical speed limit. None demonstrated decay to rest with the correct air density and volume. The result applies to these settings and this time window. We have no evidence yet for a reliable drag prediction.

![Comparison of liquid motion, core density and integrated gas volume over five milliseconds for the two finest grids](reference/refinement.png)

The figure compares the two fine grids at the larger time steps, with the same physical phase mobility and the same method of initialization. Speed points represent maxima over successive groups of six samples. The lower panels show every sample. The density target is the air property input. The volume target is the sharp sphere with the nominal diameter.

| Quantity over 5 ms | 40 cells | 48 cells |
| --- | ---: | ---: |
| Cells sampled in the central region | 552 | 912 |
| Mean density in that region, range (kg/m³) | 1.1571–1.1722 | 1.1379–1.1420 |
| Largest absolute error in mean density | 3.01% | 0.36% |
| Lightest cell observed (kg/m³) | 1.1284 | 1.1321 |
| Largest absolute volume error | 0.232% | 0.268% |
| Volume error at the end | +0.101% | +0.076% |
| Peak liquid speed in each successive millisecond (mm/s) | 1.47, 1.50, 1.37, 1.30, 1.20 | 1.55, 1.76, 1.69, 1.49, 1.54 |

The lightest cell on the 48-cell grid fell 0.52% below the air input. The minimum phase field reached −5.97 × 10⁻⁶. The large air–water density difference amplifies even this small excursion below zero. A good mean density can hide this local error.

## Why the first millisecond was misleading

The first refinement series used the original initialization. At 24 cells, peak liquid speeds in successive milliseconds were 7.84, 7.89, 7.51, 6.96 and 7.08 mm/s. The much lower instantaneous reading of 1.25 mm/s at the end of the original 1 ms run was part of an oscillation.

| Cells per diameter | Initial minimum density (kg/m³) | Excess gas at time zero | Peak liquid speed in first ms (mm/s) | Outcome |
| ---: | ---: | ---: | ---: | --- |
| 24 | 1.7305 | 15.42% | 7.84 | Completed 5 ms |
| 32 | 1.1792 | 8.67% | 11.81 | Speed limit at 1.79 ms |
| 40 | 1.1409 | 5.55% | 15.03 | Speed limit at 4.21 ms |

At 32 cells, matching only the starting gas volume delayed the stop to 1.87 ms. Adding a capillary pressure profile to the volume-matched run cut the first millisecond’s peak from 12.11 to 0.56 mm/s, yet the numerical check failed at the same 1.87 ms. The larger time step let this case complete 5 ms with up to 0.155% volume error and a final-millisecond peak of 1.05 mm/s.

At 40 cells the volume-matched run with the pressure profile and original time step had liquid speed peaks of 0.405, 0.412 and 0.385 mm/s in the first three milliseconds. By 4.71 ms the liquid reached 61.5 mm/s. The next sample at 4.75 ms triggered the speed limit. The integrated gas volume had moved by at most 0.052% up to the last accepted sample. The same case at four times the time step completed the test. This sensitivity prevents a claim of time-step convergence.

## Regularized momentum collision

At 32 cells and a six-cell interface, OpenLB’s regularized model completed the run that stopped at 1.87 ms with interface TRT. Volume changed by at most 0.012%. Peak liquid speeds were 0.236, 0.251, 0.225, 0.225 and 0.230 mm/s in successive milliseconds. The smallest density recorded was 1.155 kg/m³. The broad transition between phases prevented the gas from reaching the air density even at its lightest point.

Reducing the width to four cells at the same grid spacing brought the initial central mean density to 1.142 kg/m³. At 5 ms the mean was 1.160 kg/m³ but the minimum had fallen to **0.757 kg/m³**, 33% below the air target. The volume stayed within 0.054% of target throughout. With this density ratio, a phase-field undershoot of only 0.000384 can produce a local density error of 0.381 kg/m³.

The next pair isolates grid spacing by keeping the physical interface width, time step and mobility fixed. Both runs start with the target gas volume and the capillary pressure profile.

| Cells per diameter | Interface cells | Peak speed in first ms (mm/s) | Peak speed in fifth ms (mm/s) | Largest volume error | Lowest density (kg/m³) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 4 | 1.079 | 0.956 | 0.0531% | 0.757 |
| 40 | 5 | 0.866 | 0.708 | 0.0491% | 0.767 |

Refining the grid reduced the fifth-millisecond peak by 26%. The local density error remained about a third of the target. On the 32-cell grid we also tried the native negative-φ penalty in `ChemPotentialPhaseFieldProcessor`, with `--descriptors::ADDEND 0.05` as a numerical sensitivity test. The minimum density improved to 0.960 kg/m³, still 16% low. The fifth-millisecond peak was 0.956 mm/s with or without the penalty.

**Next diagnostic.** Keep gravity off and compare the sphere with a flat periodic interface at the same material properties, time step and interface width. Record the spatial variation of chemical potential and the liquid speed together. A quiet flat interface would point toward the curved interface and its initial pressure profile. Persistent motion in both cases would make the shared phase and momentum coupling the first place to investigate. This test should precede using a rising bubble to extract drag.

## What we checked

This is a numerical test of the [OpenLB application](openlb/phaseFieldBubble3d.cpp). A sphere at mechanical equilibrium has zero velocity. The volume target is πd³/6 = **2.43041 µL**. The air density input is **1.138 kg/m³**. The only input from [Wild, Mast and Takors, Fig. 4 and §2.4](../../../../literature/sources/wild2023/evidence.toml) is the digitized Sauter diameter of 1.668 mm for water at the high feed setting. Their reported value is 1.67 mm. The point has no separately visible uncertainty bar. The diameter comes from a separate optical chamber. We use one sphere of that size, the [37 °C property scenarios](../free_rise/protocol.toml) and a periodic cube three diameters wide. Gravity and gas feed are off.

- **Liquid motion** is the maximum speed over cells where the liquid phase field φ exceeds 0.99. We compare the highest readings in successive intervals so an oscillation passing through zero cannot be mistaken for rest. The maximum over all cells is a separate stability check.
- **Air density** comes from the momentum lattice. The lightest cell is a useful check for unphysical values. We also average over the central sphere of radius d/8 in the finest paired tests. Its position and size are fixed in physical units. This avoids selecting only cells whose density is close to the target.
- **Gas volume** is the integral of 1 − φ. We report the initial difference from the nominal sphere separately from changes relative to the initial value. The integral counts the diffuse transition between phases.

## Numerical choices

The original runs start with the midpoint of the phase transition at d/2, zero hydrodynamic pressure and zero velocity. The main refinement series keeps the interface six cells wide. All runs retain both physical viscosities. Surface tension is 0.07005 N/m except in the explicit zero-tension checks. No parameter comes from a drag calculation.

| Cells per diameter | Spacing (µm) | Six-cell width (µm) | Original time step (µs) | Fourfold time step (µs) |
| ---: | ---: | ---: | ---: | ---: |
| 24 | 69.50 | 417 | 1.735 | — |
| 32 | 52.13 | 313 | 1.301 | 5.206 |
| 40 | 41.70 | 250 | 1.041 | 4.165 |
| 48 | 34.75 | 209 | — | 3.471 |

**Matching the starting volume.** A smooth spherical profile with midpoint radius d/2 contains more gas than a sharp sphere of diameter d. With `--MATCH_INITIAL_VOLUME 1`, OpenLB’s `util::BisectStepper` selects the midpoint radius before initialization. For each trial, `SphericalInterface3D`, `SuperLatticeFfromAnalyticalF3D` and `SuperSum3D` evaluate the gas volume on the actual grid. There is no correction, clipping or bubble reset during the run. Matching the volume moves the midpoint inward, so the two geometric definitions of diameter still differ.

**Starting pressure.** With `--INITIALIZE_CAPILLARY_PRESSURE 1`, OpenLB’s `LaplacePressure3D` supplies a smooth pressure profile at the selected midpoint radius. The well-balanced coupling uses the force −φ∇μ. Applying the product rule gives −φ∇μ = μ∇φ − ∇(φμ). We therefore initialize the hydrodynamic pressure as the Laplace profile minus φμ, with μ evaluated by OpenLB’s `ChemPotentialPhaseFieldProcessor` and converted to pressure units. This is an approximate initial condition for a curved diffuse interface. It does not guarantee exact balance on the lattice. Pressure evolves freely afterward. [Ju et al., equations 2.5–2.8 and §3.2](https://arxiv.org/pdf/2311.10827) give the force convention and a related two-dimensional droplet test. Their test does not validate this three-dimensional air bubble.

**Time step and collision model.** The original step uses liquid relaxation time 0.5 + N/32000 for N cells per diameter, with phase relaxation time 0.8. The fourfold step multiplies the excess liquid relaxation time above 0.5 by four. OpenLB converts the gas viscosity and surface tension at each setting. We reduced the phase relaxation time to 0.575 at N = 32 and 40 to keep the product (τφ − 0.5)Δt fixed within each time-step comparison. That product sets the physical mobility scale for this chemical-potential conversion, following [Ju et al., equation 2.27](https://arxiv.org/pdf/2311.10827). At N = 48 we used 0.59 to match the 40-cell mobility. The original 24, 32 and 40 runs share a lattice phase relaxation time, so physical phase mobility changes across these grids. They test practical refinement with a thinning interface. They cannot establish a formal order of convergence.

Interface TRT uses `MultiPhaseIncompressibleInterfaceTRTdynamics` with τ₋ = 1. The regularized model uses `MultiPhaseIncompressibleRLBdynamics`. The controlled comparison uses 32 cells per diameter with four interface cells and 40 with five. Both have an interface width of 208.5 µm, a 1.30144 µs time step and a phase relaxation time of 0.8. The liquid relaxation times are 0.501 and 0.5015625 respectively. All runs use OpenLB’s well-balanced Cahn–Hilliard phase dynamics. Changes to the initial conditions and collision model are optional. The original defaults remain available.

## Reproduce the test

Build and enter the output folder using the [existing external build instructions](README.md#reproduction). For example, run the following commands from that folder. Each command uses the same D3Q19 lattices and the same surface tension. All velocities in the log are in m/s.

```sh
"$build_dir/phaseFieldBubble3d" --MAX_PHYS_T 0.005 > original_24.log

"$build_dir/phaseFieldBubble3d" --MAX_PHYS_T 0.005 --RESOLUTION 40 \
  --LATTICE_RELAXATION_TIME 0.50125 --LATTICE_STAT_ITER_T 40 \
  --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1 > pressure_40.log

"$build_dir/phaseFieldBubble3d" --MAX_PHYS_T 0.005 --RESOLUTION 48 \
  --LATTICE_RELAXATION_TIME 0.506 --RELAXATION_TIME_PF 0.59 \
  --LATTICE_STAT_ITER_T 12 --MATCH_INITIAL_VOLUME 1 \
  --INITIALIZE_CAPILLARY_PRESSURE 1 > pressure_48.log

"$build_dir/phaseFieldBubble3d" --MAX_PHYS_T 0.005 --RESOLUTION 40 \
  --LATTICE_RELAXATION_TIME 0.5015625 --LATTICE_STAT_ITER_T 32 \
  --INTERFACE_WIDTH 5 --USE_RLB 1 --USE_INTERFACE_TRT 0 \
  --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1 > regularized_40.log
```

For the full matrix see the [run settings and checks](reference/refinement.json). Each `options` list can be passed verbatim to the application. We used the external serial executable and OpenLB’s CPU_SISD OpenMP build, with the thread count recorded for each run. Both build the stock core and application outside the OpenLB tree. For the parallel build, compile the same five core translation units with `-DPARALLEL_MODE_OMP -fopenmp` and invoke the existing `onlysample` target with `PARALLEL_MODE=OMP OMPFLAGS=-fopenmp`.

The [sampled OpenLB output](reference/refinement.csv.gz) retains each diagnostic, including the sample that caused a stop. The core-density columns are blank for runs made before that diagnostic was added. The sample interval is about 41.65 µs. The five time windows contain 24 evenly spaced samples each, excluding time zero and any final partial interval. The last window ends at 4.998 ms. The requested stop time is rounded to the nearest lattice step. Extrema and drift use every valid sample, including the final partial interval. The timing of a failed check gives the first detected failure. No failed sample enters a physical comparison.

**Rechecks.** The final application reproduced the nine original fields of the archived 24-cell default through 1 ms. It also reproduced all sampled values in the first 0.125 ms of seven runs made during development. The parallel and serial 40-cell baseline simulations agreed at all 48 shared samples through 1.96 ms, after which we stopped the duplicate serial process. Both collision models kept the water at rest to numerical precision in 1 ms checks with zero surface tension, matched starting volume and the pressure option enabled. We checked the build against 2,070 files in the original OpenLB archive.
