# How close does the bubble come to rest after 50 ms?

**Refining the grid reduced artificial motion and brought the pressure closer to its expected value. Both bubbles kept their air density and gas volume.** Residual currents were still measurable. At 72 cells across the diameter, the highest water speed during the last 5 ms was **0.186 mm/s**, compared with **0.414 mm/s** at 48 cells. The very last reading on the fine grid was only 0.074 mm/s. Using that reading alone would understate the remaining motion.

![OpenLB comparison of two grids. Artificial speeds and kinetic energy decay, pressure oscillates around a slightly low mean and the volume enclosed by the interface changes less on the finer grid.](reference/allen_cahn_50ms.png)

## How much motion remains?

With gravity off, the equilibrium velocity is zero. We tracked the highest speed in water cells (φ > 0.99) and the total kinetic energy of both phases. The energy decreased in every successive 5 ms window on both grids. The highest water speed rose slightly in the last window on each grid. The runs show substantial decay, with insufficient evidence to tell whether the currents will vanish or approach a small residual value.

| Coupled 3D simulation | 48 cells | 72 cells |
| --- | ---: | ---: |
| Peak water speed over the first 5 ms (mm/s) | 2.623 | 0.720 |
| Peak water speed over 40–45 ms (mm/s) | 0.383 | 0.167 |
| Peak water speed over 45–50 ms (mm/s) | 0.414 | 0.186 |
| Water speed maximum at the final step (mm/s) | 0.239 | 0.074 |
| RMS of sampled water speed maxima over 45–50 ms (mm/s) | 0.268 | 0.095 |
| Peak speed anywhere over 45–50 ms (mm/s) | 1.207 | 0.579 |
| Mean kinetic energy over the first 5 ms (pJ) | 14.55 | 1.188 |
| Mean kinetic energy over the last 5 ms (pJ) | 0.613 | 0.078 |
| Decline in mean energy | 95.8% | 93.4% |

Refinement reduced the late peak water speed by 55% and the late mean energy by 87%. A large change with grid size means we have yet to establish grid independence. The speed data are spatial maxima sampled in time. The RMS above averages those maxima over time.

## How well did the bubble retain its physical properties?

| Quantity | Reference | 48 cells | 72 cells |
| --- | ---: | ---: | ---: |
| Minimum density at 50 ms (kg/m³) | 1.138 | 1.13826 | 1.13837 |
| Mean core density at 50 ms (kg/m³) | 1.138 | 1.14034 | 1.14114 |
| Mean pressure difference over 45–50 ms (Pa) | 170.16 | 165.25 | 168.36 |
| Pressure difference range over 45–50 ms (Pa) | — | 159.83–171.51 | 164.76–172.45 |
| Integrated gas volume at 50 ms (µL) | 2.4304 | 2.4304 | 2.4304 |
| Largest absolute change in volume enclosed by the surface at saved times | 0% | 0.503% | 0.110% |
| Final change in volume enclosed by the surface | 0% | +0.0938% | +0.0022% |

**Density.** Neither grid developed the [low-density shell observed with Cahn–Hilliard](PHASE_ONLY.md). The lowest sampled densities were 1.1271 and 1.1382 kg/m³ respectively. A separate [startup check](ALLEN_CAHN.md#controls-and-limits) sampled every step on the coarse grid and found a slightly lower transient minimum of 1.1256 kg/m³. The core mean stayed within 0.31% of the air target after the first millisecond on both grids. The final mean core density is slightly higher on the fine grid.

**Pressure.** The reference is the Laplace jump 2σ/R with σ = 0.07005 N/m and R = 0.82334 mm, the initial radius where φ = 0.5. We initialized that jump and then measured the pressure in the air core relative to the remote water. The late mean was 2.89% low on the original grid and 1.06% low on the fine grid. The quoted ranges describe temporal fluctuations. Using the nominal volume-equivalent diameter of 1.66812 mm gives a different reference of 167.97 Pa. The fine-grid mean is 0.23% above that value.

**Volume.** The integral of 1 − φ times cell volume stayed within 10⁻⁸% of the initial value at the precision of the printed diagnostics. The largest sampled values of φ were 1.000501 and 1.000092. Values above one in the water count negatively in the integral. We therefore also measured the volume enclosed by the φ = 0.5 surface. All 22 post-start snapshots showed one closed bubble. The listed changes compare each grid to its own initial surface. Larger excursions between snapshots remain possible.

The initial condition matches the integrated gas volume of a sharp sphere. Some gas lies in the diffuse interface beyond its midpoint. On the fine grid the midpoint surface enclosed **2.33681 µL initially and 2.33686 µL at 50 ms**, about 3.85% below the nominal 2.43041 µL at both times. That difference is present from the start. The final midpoint diameter was 1.6464 mm. It matters when comparing an optical diameter or a drag coefficient to a sharp-interface result.

## What this supports

The 72-cell case is a reasonable starting point for a gravity-on single-bubble test. Use the zero-gravity speed as a baseline and compare rise speed and shape across resolutions. Recheck the effect of interface thickness and the diameter definition before extracting drag. The residual velocity could still matter for oxygen transport near the interface. This stationary test does not determine drag, gas holdup or oxygen transfer.

## Reproduction

We used the [unchanged OpenLB case](openlb/phaseFieldBubble3d.cpp) from commit `1128c96` with the [same physical inputs](README.md#physical-and-numerical-inputs) and [native conservative Allen–Cahn coupling](ALLEN_CAHN.md#what-changed). The nominal diameter is from [Wild et al., Fig. 4](../../../../literature/sources/wild2023/evidence.toml) for deionized water at 37 °C and a superficial gas velocity of 0.59 cm/s, measured in a separate optical chamber. This periodic sphere has zero gravity and no gas feed. There is no oxygen equation, imposed rise speed, phase clipping, limiter, or volume correction during the runs.

| Setting | Original grid | Refined grid |
| --- | ---: | ---: |
| Physical cells | 144³ | 216³ |
| Cells across the nominal diameter | 48 | 72 |
| Interface width in cells | 6 | 9 |
| Physical interface width (µm) | 208.51 | 208.51 |
| Cell spacing (µm) | 34.7525 | 23.1683 |
| Time step (µs) | 3.47051 | 1.54245 |
| Liquid and phase relaxation times | 0.506, 0.59 | 0.506, 0.59 |
| Steps between diagnostics | 12 | 27 |
| Steps between field exports | 1,440 | 3,240 |
| Final step | 14,407 | 32,416 |
| Final physical time (ms) | 49.99957 | 49.99995 |
| Local parallel mode | 9 OpenMP threads | 8 MPI ranks |
| Elapsed process time | 1 h 13 min | 5 h 22 min |

**Scaling.** Both lattices use D3Q19 in double precision. Interface TRT advances the momentum and OpenLB’s conservative phase dynamics advances φ. We kept the physical interface thickness and Δx²/Δt fixed. For conservative Allen–Cahn the lattice mobility is (τφ − 0.5)/3, following [Li et al., Eq. 16 and §II.C.2](https://arxiv.org/pdf/2511.11360#page=8). Multiplying by Δx²/Δt gives 1.044 × 10⁻⁵ m²/s on both grids. The phase relaxation time of 0.7025 in the earlier [Cahn–Hilliard refinement](PHASE_REFINEMENT.md) applies to a different equation.

**Verification.** The 48-cell simulation started from time zero and continued through 50 ms without a reset. All 16 printed quantities matched the 361 regular samples shared with the [15 ms trajectory](ALLEN_CAHN.md). The original stop at step 4,322 was between regular samples. A separate 144-step MPI run on the 48-cell grid reproduced all 13 shared OpenMP readings within roundoff. The largest discrepancy in water speed was below 10⁻¹³ m/s. The 72-cell run started from its own volume-matched sphere. Its initial diagnostics matched a separate zero-step export.

We compared 1,201 coincident readings, including time zero, at 41.646 µs spacing. Each of the ten windows contains 120 samples excluding its start and spans 4.99753 ms. The last window ends at 49.97527 ms. We report the rounded terminal step separately. The figure shows the mean pressure and range for each window. The volume trace uses the first nine regular snapshots and the final snapshot. The archive also includes the snapshot at 49.97527 ms.

The [surface measurement](ALLEN_CAHN.md#what-changed) uses VTK 9.7.2 only for analysis of the native OpenLB fields. We placed the eight MPI blocks at integer offsets from each VTI origin and spacing and verified that each of 10,077,696 sites was included once. We checked the closed surface, gas volume, lowest density and velocity extrema against the double-precision diagnostics. The surface volume and area are measured with `vtkFlyingEdges3D` and `vtkMassProperties`. No results from VTK enter the simulation.

**Commands.** Build the sample outside the OpenLB source tree as in the [OpenMP instructions](REFINEMENT.md#reproduce-the-test). The MPI build uses OpenLB’s `config/cpu_gcc_openmpi_apple_homebrew.mk` copied to the external application folder with the extra core library path and without `-mtune=native`. We used GCC 15.2.0 with `-O3 -march=native -std=c++20` and Open MPI 5.0.8. For the MPI core use the same five translation units with `mpic++`, `-DPARALLEL_MODE_MPI` and the MPI version of the `onlysample` target. Set `omp_app` and `mpi_app` to the absolute executable paths. Run from a new output folder using Bash.

```bash
set -e
common=(--LATTICE_RELAXATION_TIME 0.506 --RELAXATION_TIME_PF 0.59
        --MAX_PHYS_T 0.05 --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1
        --PHASE_ONLY 0 --USE_ALLEN_CAHN 1 --USE_LIANG_SINGLE 0
        --descriptors::ADDEND 0 --VTK_ENABLED 1)
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
mkdir n48 n72
(
  cd n48
  OMP_NUM_THREADS=9 "$omp_app" "${common[@]}" --RESOLUTION 48 \
    --INTERFACE_WIDTH 6 --LATTICE_STAT_ITER_T 12 --LATTICE_VTK_ITER_T 1440 > run.log
)
(
  cd n72
  OMP_NUM_THREADS=1 mpirun --bind-to none -np 8 "$mpi_app" "${common[@]}" \
    --RESOLUTION 72 --INTERFACE_WIDTH 9 --LATTICE_STAT_ITER_T 27 \
    --LATTICE_VTK_ITER_T 3240 > run.log
)
```

The [run record](reference/allen_cahn_50ms.json) includes full arguments, time windows, field checks and hashes. The [OpenLB diagnostic archive](reference/allen_cahn_50ms.csv.gz) contains the two trajectories, the MPI check and the zero-step export. From the repository root run `python -m pytest -q tests/mass_transfer/test_allen_cahn.py` to check the comparisons.
