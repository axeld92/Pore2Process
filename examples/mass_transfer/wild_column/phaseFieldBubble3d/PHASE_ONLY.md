# Can the density collapse with the liquid held still?

**Yes.** With the velocity fixed at zero, the Cahn–Hilliard phase field alone produced the same low-density shell inside the air bubble. The minimum density calculated from that field first went negative at **8.038 ms**. With flow enabled the first negative sample was at **7.996 ms**.

![Lowest density over time for the coupled and motionless bubble. At 7.954 ms both central slices show a low-density ring inside the bubble.](reference/phase_only.png)

## Where the density went

In this model the phase variable φ equals zero in pure air and one in pure water. The [OpenLB mixture rule](openlb/phaseFieldBubble3d.cpp) gives the density in kg/m³ as

$$
\rho(\phi) = 1.138 + (993.3 - 1.138)\,\phi.
$$

A small dip to **φ = −0.001147** is enough to make the density vanish. The phase field can dip that far while it redistributes locally and preserves its integral. This is an unphysical density assigned by the model. The simulation does not show air physically disappearing or expanding.

At 7.954 ms, before either unpenalized run stopped, the strongest drop appeared about 14 grid spacings from the center. The nominal bubble radius is 24 spacings. The central average missed the shell entirely.

| At step 2,292, without a penalty | With flow | Zero velocity |
| --- | ---: | ---: |
| Lowest density (kg/m³) | 0.0162 | 0.0323 |
| Mean density in the core (kg/m³) | 1.1778 | 1.1762 |
| Cells below half the target air density | 7,888 | 7,624 |
| Change in integrated gas volume | +0.1730% | less than 0.000001% |

Every one of the 7,624 low-density cells in the motionless bubble also fell below half the target in the coupled calculation. None were inside the core. The native Float32 field exports covered all 2,985,984 locations once per run. Every velocity component in the motionless sphere was zero. The plot shows one of the two grid planes closest to the center. The bubble outline follows φ = 0.5.

## When the density became nonpositive

| OpenLB phase penalty | With flow | Zero velocity | First rejected density at zero velocity (kg/m³) |
| --- | ---: | ---: | ---: |
| 0 | 7.996 ms | 8.038 ms | −0.00575 |
| 0.05 | 8.246 ms | 8.288 ms | −0.01122 |

In both cases the first rejected reading moved by just one sampling interval of 12 steps (0.04165 ms). The precise crossing time lies between readings. The [penalty](PENALTY.md) delayed the loss of positive density by 0.250 ms with either flow setting. It left 7,528 low-density cells in the motionless sphere at 7.954 ms.

## What to test next

The momentum solver is unnecessary for this failure to occur. The comparison leaves open how much comes from the initial curved profile, the phase model or its discretization. The next useful check is to refine the motionless sphere from 48 to 72 cells across the diameter. At 72 cells, a nine-cell interface preserves the original physical width. A six-cell interface makes it one third thinner. Match physical phase mobility and compare minimum density, the shell and gas volume at equal physical times before reintroducing flow. The present setup is unsuitable for predicting drag, holdup or oxygen transfer.

## How we held velocity at zero

The [case](openlb/phaseFieldBubble3d.cpp) uses the same 1.668 mm sphere, matched initial gas volume, six-cell interface, 48 cells across the diameter and periodic 144³ box as the [coupled test](RELAXATION_50MS.md). We kept the [material properties](README.md#physical-and-numerical-inputs), time step of 3.470505 µs, phase relaxation time of 0.59 and zero gravity. We ran the new controls locally using OpenLB 1.9r0 in double precision. The coupled comparison uses the archived DTU results.

With `--PHASE_ONLY 1`, the momentum lattice is initialized and then left idle. The code skips the coupling even at step zero. It advances OpenLB’s `WellBalancedCahnHilliardBGKdynamics` and updates the phase statistics and chemical potential each step. There is no preliminary relaxation, clipping or volume adjustment. Every diagnostic checks the sums of speed and absolute source over all cells of the phase lattice. Both sums must be zero. The velocity export also reads this lattice.

We report the density that the flow solver would receive from OpenLB’s `LinearTauViscosity::computeRho`. The stored density on the idle flow lattice stays at its initial value. Since the mixture rule is linear, applying it to the mean phase in the central sphere gives its mean density. The core contains 912 cells within six grid spacings of the center.

The flat control uses the [same slab](FLAT_INTERFACE.md) as before, with the phase lattice alone in a periodic 4 × 144 × 4 box. Its lowest density over 15 ms was 1.1261 kg/m³. A short run with the flow solver enabled reproduced all 14 values at each of the four samples in the [original 36-step benchmark](DTU_BENCHMARK.md).

## Reproduction

Use the [external OpenMP build](REFINEMENT.md#reproduce-the-test) with the current source. Set `app` to the absolute path of the executable and start from a new output directory. Run each sphere separately. Both return status 1 on the first sampled nonpositive density. The intermediate VTK output at step 2,292 allows a direct comparison with the earlier coupled fields.

```sh
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
for penalty in 0 0.05; do
  (
    mkdir "sphere-$penalty" && cd "sphere-$penalty" || exit 2
    OMP_NUM_THREADS=6 "$app" \
      --RESOLUTION 48 --LATTICE_RELAXATION_TIME 0.506 \
      --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
      --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.015 \
      --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1 \
      --PHASE_ONLY 1 --descriptors::ADDEND "$penalty" \
      --VTK_ENABLED 1 --LATTICE_VTK_ITER_T 2292 > run.log
  )
done
```

For the slab use one thread, omit `--MATCH_INITIAL_VOLUME 1` and the two VTK options and add `--FLAT_INTERFACE 1 --DOMAIN_EXTENT '[4 144 4]'`. Use zero penalty. The [run record](reference/phase_only.json) contains the arguments, hashes, exit codes and field checks. The [diagnostic archive](reference/phase_only.csv.gz) separates the two rejected rows from the positive-density samples. From the repository root run `python -m pytest -q tests/mass_transfer/test_dtu_benchmark.py` to check the records.
