# Does OpenLB’s negative-phase penalty prevent the density collapse?

**At a penalty of 0.05 the bubble failed at 8.246 ms, only 0.250 ms later than before.** At the last time shared with the original run, the lightest cell still had less than a tenth of the target air density. The artificial water motion persisted.

![The penalty slightly delayed the density collapse. Both cases show the low-density shell inside the bubble and nearly identical peak water speeds.](reference/penalty_005.png)

## Matched comparison

We used the [stationary bubble](RELAXATION_50MS.md) at 48 cells per diameter, with the same pressure initialization, matched initial gas volume, six-cell interface, time step and material properties. The [case description](README.md#physical-and-numerical-inputs) gives the source of the nominal diameter and the water and air assumptions at 37 °C. Both lattices evolved continuously at zero gravity.

We changed one model setting, `--descriptors::ADDEND 0.05`. This is the [earlier numerical sensitivity value](REFINEMENT.md#regularized-momentum-collision). In OpenLB 1.9r0, `ChemPotentialPhaseFieldProcessor` in `src/dynamics/phaseFieldCoupling.h` adds 0.05 φ to the lattice chemical potential wherever φ is negative. The phase field can still cross zero. The source code, density law and numerical stop checks were unchanged.

The two 16-rank DTU runs used the original executable source. We requested 15 ms for the main trial to cover the previous failure interval before scheduled maintenance. We ran the second job to step 2,292 to export the field at exactly the same time as the [previous snapshot](RELAXATION_50MS.md#where-the-density-dropped). All 14 logged quantities matched between the two penalized runs at all 192 shared samples.

| At 7.954 ms | No penalty | Penalty 0.05 |
| --- | ---: | ---: |
| Minimum φ | −0.001131 | −0.001034 |
| Lowest density (kg/m³) | 0.0162 | 0.1117 |
| Mean density in the core (kg/m³) | 1.1778 | 1.1790 |
| Cells below half the air density | 7,888 | 7,624 |
| Gas volume change from the start | +0.1730% | +0.1718% |
| Chemical potential range (Pa) | 205.93 | 205.43 |
| Peak water speed in the seventh millisecond (mm/s) | 1.4660 | 1.4660 |

The air density target was **1.138 kg/m³**. The penalty removed 8.5% of the error in the minimum density at 7.954 ms. The maximum absolute gas volume change up to that time was 0.268% in both runs.

The dashed line in the density plot marks the common snapshot. We checked the native Float32 phase and velocity exports at all 2,985,984 owned locations. The most negative φ was at a radius of 13.96 grid spacings in both runs. All 7,624 cells below half the target density in the penalty run were also below that threshold in the original run. They lay outside the six-cell core. Using the stricter cutoff φ < −0.001, the count fell from 3,528 to 2,256. The extreme values improved while most of the low-density shell remained.

The speed plot uses the largest recorded speed in water (φ > 0.99) in each complete window of 24 samples spaced 12 steps apart. Across seven shared windows the largest difference in these peaks was 0.0000732 mm/s. The range of chemical potential across the box also changed very little.

## When the test failed

| First recorded event | No penalty | Penalty 0.05 |
| --- | ---: | ---: |
| Minimum density below 90% of target | 5.456 ms | 5.497 ms |
| Minimum density below 50% of target | 6.705 ms | 6.830 ms |
| Rejected sample | 7.996 ms | 8.246 ms |

The stop moved by 72 steps, or six sampling intervals. At the last positive reading, step 2,364, the minimum density had already fallen to 0.0113 kg/m³. At step 2,376 it reached −0.0883 kg/m³ and the peak lattice speed exceeded 0.1. The application returned exit code 1. The archive retains that row as `bubble_rejected` and excludes it from the physical comparisons.

A separate flat-interface control completed 50 ms on the Mac. Across that run the minimum density increased from 1.1262 to 1.1278 kg/m³ with the penalty. Peak speed in the last complete window changed from 0.03247 to 0.03243 mm/s. The flat result cannot establish stability for a curved bubble.

## Next diagnostic

Use the same sphere and hold velocity at zero while evolving only OpenLB’s Cahn–Hilliard lattice. The [current application](openlb/phaseFieldBubble3d.cpp) restricts that preparation to flat slabs, so the spherical control still needs to be added. A repeat of the negative shell under zero velocity would show that phase evolution alone can produce it. If the shell disappears, investigate how the evolving velocity and interface are coupled. The current test leaves drag, holdup and oxygen transfer unverified.

## Reproduction

Use the [DTU setup](DTU_BENCHMARK.md#reproduction) with the files at commit `edba846`. The commands below create submission copies of the original batch script. They leave the application, the base launcher and the OpenLB distribution unchanged. The shorter job writes the phase and velocity fields at the same step as the [unpenalized snapshot](RELAXATION_50MS.md#where-the-density-dropped).

```sh
sed -e 's/olb-rest48-50ms-mpi/olb-penalty48-15ms-mpi/g' \
    -e 's/--MATCH_INITIAL_VOLUME 1/--descriptors::ADDEND 0.05 --MATCH_INITIAL_VOLUME 1/' \
    -e 's/" 0\.05 1$/" 0.015 1/' \
    -e 's/01:30\. Keep both lattices evolving for the full 50 ms/00:18. Test the native penalty through 15 ms/' \
    dtu/benchmark.lsf > penalty48-15ms.lsf
bsub -J olb-penalty48-15ms-mpi -W 00:18 -R 'select[model==XeonGold6226R] span[hosts=1] rusage[mem=1GB]' < penalty48-15ms.lsf

sed -e 's/olb-penalty48-15ms-mpi/olb-penalty48-probe-mpi/g' \
    -e 's/" 0\.015 1$/" 0.00795439771095 1/' \
    -e 's/00:18\. Test the native penalty through 15 ms/00:13. Export fields at step 2292/' \
    penalty48-15ms.lsf > penalty48-probe.lsf
bsub -J olb-penalty48-probe-mpi -W 00:13 -R 'select[model==XeonGold6226R] span[hosts=1] rusage[mem=1GB]' < penalty48-probe.lsf
```

For the flat control, run the same [OpenMP build](REFINEMENT.md#reproduce-the-test) on one thread in a new output directory.

```sh
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE "$app" \
  --RESOLUTION 48 --LATTICE_RELAXATION_TIME 0.506 \
  --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
  --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.05 \
  --INITIALIZE_CAPILLARY_PRESSURE 1 --FLAT_INTERFACE 1 \
  --DOMAIN_EXTENT '[4 144 4]' --descriptors::ADDEND 0.05
```

The [run record](reference/penalty_005.json) includes arguments, hashes, job IDs, comparison statistics and field counts. The [compressed diagnostics](reference/penalty_005.csv.gz) use the same columns as the [baseline archive](reference/relaxation_50ms.csv.gz). Run `python -m pytest -q tests/mass_transfer/test_dtu_benchmark.py` from the repository root to verify the archived comparisons.
