# Why the stationary bubble stopped near 8 ms

**The 50 ms run stopped at 7.996 ms when the density became negative in at least one cell.** OpenLB also reported a peak speed above the case’s stability limit. Gas volume stayed within 0.268% of its starting value through the previous sample. Volume alone would have missed the problem.

The water was still moving. Its peak speed fell from 1.55 mm/s in the first millisecond to 1.47 mm/s in the seventh. In a separate flat-interface run the corresponding peaks were 0.605 and 0.135 mm/s. The bubble calculation cannot tell us whether the motion would eventually decay with physically credible air density.

![The minimum density falls sharply after 5 ms while the core mean and integrated gas volume change little. Peak water speed and chemical potential range remain higher for the bubble than for a flat interface.](reference/relaxation_50ms.png)

## What happened after the earlier 5 ms test?

Both lattices evolved continuously from the same initial conditions as the [DTU benchmark](DTU_BENCHMARK.md). The first 121 shared samples matched all 14 printed quantities exactly. The earlier run also reported its final step 1,441. The longer run continued its regular 12-step sampling from step 1,440 to 1,452.

| Time (ms) | Step | Minimum density (kg/m³) | Mean in the core (kg/m³) | Gas volume change | Chemical potential range (Pa) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 1.1382 | 1.1415 | 0 | 256.95 |
| 4.998 | 1,440 | 1.1321 | 1.1404 | +0.075% | 210.60 |
| 5.997 | 1,728 | 0.8437 | 1.1474 | +0.092% | 208.86 |
| 6.997 | 2,016 | 0.4368 | 1.1605 | −0.035% | 207.06 |
| 7.954 | 2,292 | 0.0162 | 1.1778 | +0.173% | 205.93 |

The air input was 1.138 kg/m³. The first sampled minimum more than 10% below that value occurred at 5.456 ms. By 6.705 ms it had fallen below half the target. The core average covers 912 cells within one quarter of the nominal radius. A positive density was enough to pass the density check even when it was already physically implausible.

## How a small phase error caused a large density error

OpenLB’s `LinearTauViscosity::computeRho` in `src/dynamics/phaseFieldCoupling.h` assigns air to φ = 0 and water to φ = 1. For this case the linear rule in physical units is

**ρ = 1.138 + (993.3 − 1.138) φ** in kg/m³.

This gives zero density at φ = −0.00114699. The minimum φ reached −0.00113064 at step 2,292 and −0.00115017 at step 2,304. The measured density minima from the momentum lattice agree with the linear rule within 5.1 × 10⁻¹² kg/m³ over all 193 samples. The mapping explains the density loss. The source of the phase undershoot still needs investigation.

The [case](openlb/phaseFieldBubble3d.cpp) rejected step 2,304. The lightest cell had density −0.003155 kg/m³ and the peak speed anywhere in the box reached 1.096 m/s, or 0.1094 lattice units against a limit of 0.1. Those extrema can occur in different cells. The readings bracket the onset of nonpositive density to one sampling interval of 41.65 µs. The rejected sample is excluded from all summaries of the preceding flow.

## Where the density dropped

**The largest errors formed a shell inside the air.** To locate them, we ran the same case again to step 2,292 on DTU (job 30768736). All 14 logged quantities matched the first run at all 192 samples. OpenLB wrote the phase and velocity fields at this step, 41.65 µs before the failed sample.

![The largest negative phase values form a shell inside the bubble. The core sample misses this shell.](reference/phase_2292.png)

We used φ < −0.001 to highlight cells with density below 0.146 kg/m³ under the model’s linear rule. All **3,528** such cells lay between 13.07 and 14.52 grid spacings from the centre, about 54–61% of the nominal radius. The core sample extends only six spacings. The minimum occurred at a radius of 13.96 spacings. The shell was visible across eight MPI blocks, with 2,880 of the 3,528 cells away from internal block faces. The pattern extends well beyond the parallel boundaries.

For the spatial check we used the 16 native OpenLB VTI files with no overlapping cells. Each of the 2,985,984 locations appeared exactly once. Gas volume and peak water speed from the Float32 export agreed with the double-precision log to within 3.1 × 10⁻⁸ relative error. This snapshot shows the state just before the stop. The last exported field cannot identify the very first cell to reach zero density.

## What the flat interface tells us

The [flat case](FLAT_INTERFACE.md) used the same grid spacing, time step, material properties, interface width, collision models and pressure convention. The periodic box had 4 × 144 × 4 cells and two planar interfaces. It reproduced the earlier flat run at all 132 shared samples. At 7.954 ms its chemical potential range was 9.30 Pa, compared with 205.93 Pa for the bubble. This range measures spatial variation. It cannot establish whether the capillary force balances the pressure gradient locally.

The flat case completed 50 ms with a minimum density of 1.1262 kg/m³ over the run and a peak water speed of 0.0325 mm/s in the last complete window. Each window uses 24 readings of the maximum speed in water (φ > 0.99), spaced 12 steps apart. Extra early samples in the flat case and incomplete windows are excluded from that comparison. Geometry and gas fraction also differ between the two cases, so curvature alone cannot be assigned the entire difference.

## Next test

Keep gravity off and repeat the failing interval with OpenLB’s existing negative-φ penalty in `ChemPotentialPhaseFieldProcessor`. The [earlier sensitivity test](REFINEMENT.md#regularized-momentum-collision) used `--descriptors::ADDEND 0.05` on a different grid and collision model. Treat this as a numerical sensitivity test. Check the phase minimum, both density measurements, volume and water speed together before attempting drag or oxygen transfer. Reaching 50 ms with the wrong air density would still fail the rest test.

## Reproduction

Use the [benchmark build and folder layout](DTU_BENCHMARK.md#reproduction). The gravity-free sphere has 48 cells per diameter, a six-cell interface and a 144³ periodic box. The [material properties and nominal diameter](README.md#physical-and-numerical-inputs) are unchanged. Neither run clips the phase field or adjusts volume during the simulation.

```sh
bsub -J olb-rest48-50ms-mpi -W 01:30 -R 'select[model==XeonGold6226R] span[hosts=1] rusage[mem=1GB]' < dtu/benchmark.lsf
```

DTU job 30768519 used 16 MPI ranks on one Xeon Gold 6226R node. The job took 512 seconds including the build. The application returned exit code 1 after its numerical check failed. To export the last positive sample, the verification job changed only the end time in the submitted script.

```sh
sed 's/" 0\.05 1$/" 0.00795439771095 1/' dtu/benchmark.lsf > probe2292.lsf
bsub -J olb-rest48-50ms-mpi -W 00:30 -R 'select[model==XeonGold6226R] span[hosts=1] rusage[mem=1GB]' < probe2292.lsf
```

For the flat control use the same source and [external OpenMP build](REFINEMENT.md#reproduce-the-test) in a new output directory.

```sh
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE "$app" \
  --RESOLUTION 48 --LATTICE_RELAXATION_TIME 0.506 \
  --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
  --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.05 \
  --INITIALIZE_CAPILLARY_PRESSURE 1 --FLAT_INTERFACE 1 --DOMAIN_EXTENT '[4 144 4]'
```

The [run record](reference/relaxation_50ms.json) stores settings, hashes, timing, comparisons and extrema. The [diagnostic archive](reference/relaxation_50ms.csv.gz) keeps the rejected row under `bubble_rejected`. From the repository root run `python -m pytest -q tests/mass_transfer/test_dtu_benchmark.py` to verify the records.
