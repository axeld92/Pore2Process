# Does conservative Allen–Cahn prevent the air density collapse?

**Yes, through 15 ms on the 48-cell grid.** Both motionless spheres and the sphere with flow enabled kept a positive density near the air target of 1.138 kg/m³. With the same grid and fluid properties, well-balanced Cahn–Hilliard had developed a low-density shell and stopped near 8 ms.

**The water is still moving.** With gravity off, the peak water speed fell from 2.52 mm/s in the first millisecond to 1.21 mm/s in the last. The mean pressure jump was about 3% low. These results justify a longer stationary run and a grid check before using a rising bubble to predict drag. This test does not establish a terminal velocity, gas holdup or oxygen transfer rate.

![At 7.95 ms the low-density ring found with Cahn–Hilliard is absent with conservative Allen–Cahn. The water still moves and the pressure oscillates.](reference/allen_cahn.png)

## What happened near 8 ms?

At step 2,292 (7.954 ms), the [previous motionless bubble](PHASE_ONLY.md) had 7,624 cells below half the air density. The [previous coupled bubble](RELAXATION_50MS.md) had 7,888. Both Allen–Cahn variants at rest and the coupled bubble had **zero** such cells across the entire 144³ grid. Each field contains 2,985,984 unique locations.

| Model and motion | Lowest density at 7.954 ms (kg/m³) | Lowest density at 15 ms (kg/m³) | Mean air core at 15 ms (kg/m³) |
| --- | ---: | ---: | ---: |
| Cahn–Hilliard, zero velocity | 0.0323 | Stopped at 8.038 ms | — |
| Allen–Cahn, phase lattice alone | 1.1381 | 1.1381 | 1.1402 |
| Allen–Cahn, velocity switched off in coupling | 1.1383 | 1.1383 | 1.1404 |
| Cahn–Hilliard, with flow | 0.0162 | Stopped at 7.996 ms | — |
| Allen–Cahn, with flow | 1.1383 | 1.1383 | 1.1403 |

The older stop times mark the first sampled nonpositive density. Both motionless Allen–Cahn calculations gave zero velocity at every diagnostic and in both field exports. The images compare the older motionless sphere to the velocity-off coupling, with the same color scale capped at the air target. The interface outline marks φ = 0.5.

## How well did the coupled sphere hold its size?

The integrated gas amount stayed at 2.4304 µL to the printed precision. The field slightly exceeded φ = 1 in the water, where the expression 1 − φ then counts a negative contribution. We therefore measured the volume enclosed by the bubble surface independently. Each saved field showed a single closed bubble.

| Time | Change in enclosed volume with flow | Excess above φ = 1 as a fraction of initial gas volume |
| --- | ---: | ---: |
| Start | 0 | 0 |
| 7.954 ms | +0.497% | 0.480% |
| 15.000 ms | +0.176% | 0.179% |

The two motionless surfaces each lost about 0.031% of their original enclosed volume by 15 ms. The surface measurements cover three instants. They do not bound the largest change between snapshots.

## Is the water coming to rest?

Mean kinetic energy fell by 85% between the first and last millisecond, from 19.55 to 2.93 pJ. The peak water speed fluctuated during the decay. It reached 2.62 mm/s in the second millisecond, above the 1.76 mm/s peak of the earlier coupled Cahn–Hilliard run in the same interval. The peak was still 1.21 mm/s over the last millisecond even though the final reading alone was 0.66 mm/s.

| Time window | Peak water speed (mm/s) | RMS of sampled water speed maxima (mm/s) | Mean kinetic energy (pJ) | Mean pressure jump (Pa) |
| --- | ---: | ---: | ---: | ---: |
| First 5 ms | 2.62 | 1.58 | 14.55 | 165.24 |
| Middle 5 ms | 1.86 | 1.07 | 6.76 | 164.64 |
| Last 5 ms | 1.61 | 0.80 | 3.84 | 165.15 |

Water speed refers to cells with φ > 0.99. Kinetic energy includes both phases. The pressure jump averaged **165.01 Pa** over the 15 windows, with readings between 147.57 and 178.97 Pa. The pressure was initialized to the Laplace value, so agreement at step zero only verifies initialization. The reference 2σ/R is 170.16 Pa for the starting half-height radius of 0.82334 mm. Using the nominal volume-equivalent diameter instead gives 167.97 Pa.

The next useful check is a 50 ms coupled run at the same resolution. Track the speed and pressure over successive time windows and save more interface snapshots to check the volume. A 72-cell run with nine cells across the interface would then test spatial sensitivity at the same physical interface width. The present result applies to this periodic sphere and leaves the earlier electrochemical wetting choice unchanged.

## Controls and limits

- The three flat-interface controls in a periodic 4 × 144 × 4 box all completed 15 ms. Each kept its lowest density above 1.1379 kg/m³. With flow enabled, the peak speed in water fell from 1.295 mm/s in the first millisecond to 0.226 mm/s in the last. The mean pressure jump over the last millisecond was 0.032 Pa, close to the expected zero.
- A separate coupled sphere with surface tension set to zero had zero kinetic energy through 36 steps. Its phase extrema and volume matched the motionless `rest` control over that interval. This implicates the capillary calculation in the early motion. It does not isolate a particular discretization error.
- Sampling every step through step 24 caught a short dip to 1.1256 kg/m³ at step 14 (48.6 µs), 1.09% below the target. The ordinary 12-step sampling would give 1.1271 kg/m³ as the lowest value. Every shared startup reading matched the longer coupled run. The phase briefly left its nominal range of 0 to 1. The largest observed value on the water side was 1.000501.
- With the default Cahn–Hilliard model, we repeated 36 steps both with and without flow. All 14 printed quantities at all four samples matched the [previous records](reference/phase_only.json) in both runs.

## What changed

The [OpenLB case](openlb/phaseFieldBubble3d.cpp) now has an opt-in conservative Allen–Cahn mode. The default remains well-balanced Cahn–Hilliard. The new case follows OpenLB 1.9r0’s `bubbleChannel2d` and `flatInterfaceEOC2d` examples using `ConservativePhaseFieldBGKdynamics` in 3D. Both lattices use D3Q19. The momentum collision remains `MultiPhaseIncompressibleInterfaceTRTdynamics`.

| Run | Native OpenLB operation | What evolves |
| --- | --- | --- |
| `single` | `LiangSinglePostProcessor` | Phase alone at zero velocity |
| `rest` | `LiangPostProcessor` with `SWITCH = 0` | Phase alone at zero velocity, using the same interface calculation as the coupled run |
| `flow` | `LiangPostProcessor` with `SWITCH = 1` | Phase and momentum together, without gravity |

All three retain the Allen–Cahn flux along the interface normal. In regions of nearly uniform phase, the single-lattice operator zeros the normal for gradient magnitudes below 10⁻¹⁴. The coupled operator adds 10⁻⁷ to the gradient magnitude in the denominator. The zero-velocity pair checks whether that difference changes the result. Both check the sum of speed and the sum of absolute scalar source on the phase lattice at every recorded step. The separate `FORCE` field used for Allen–Cahn remains active.

For comparison with [Cahn–Hilliard at rest](PHASE_ONLY.md) and [with flow](RELAXATION_50MS.md), we used the [same physical inputs](README.md#physical-and-numerical-inputs), 144³ periodic domain, matched initial volume, 34.75 µm grid spacing, 3.471 µs time step and 208.5 µm interface. The nominal diameter comes from [Wild et al., Fig. 4](../../../../literature/sources/wild2023/evidence.toml) for deionized water at 37 °C and a superficial gas velocity of 0.59 cm/s. The diameter was measured in a separate optical chamber. This periodic test has no gas feed. We used the same numerical phase relaxation time of 0.59. The two phase equations have different mobilities, so matching this numerical parameter does not equate their physical relaxation rates.

The linear mixture law assigns a density of 1.138 + 992.162φ kg/m³, with φ = 0 for air and φ = 1 for water. We measure the lowest density over the whole box and the mean within the central 912 cells. With flow off, density is inferred from the phase. With flow on, the diagnostic reads the momentum lattice’s `RHO`. Integrated volume sums 1 − φ over the grid and multiplies by the cell volume. A second diagnostic counts cells with φ < 0.5. The starting volume is matched once. There is no limiter, clipping, penalty or subsequent volume correction.

The coupled Allen–Cahn force uses μ∇φ, so its pressure starts from OpenLB’s `LaplacePressure3D` profile directly. The well-balanced Cahn–Hilliard force uses −φ∇μ and retains the original pressure shift of −φμ. In Allen–Cahn runs, `ChemPotentialPhaseFieldProcessor` supplies a diagnostic at output times only. The native Liang coupling computes its own force. We measure the pressure difference with `SuperLatticePhysIncPressure3D` from the bubble core to a water cube of side one eighth of the diameter in the box corner. For the slab we use air near the periodic boundary and water at the center. No pressure reading is reported when momentum is frozen.

We independently check the volume enclosed by the φ = 0.5 surface on saved fields. For the `initial` run the time request of 0.1 µs rounds to zero steps, so OpenLB writes the starting field. All its printed quantities match the coupled run at step zero. VTK 9.7.2 reads the OpenLB `.vti` files at unit spacing and extracts the surface with `vtkFlyingEdges3D`. We verify a single component without open or nonmanifold edges using `vtkConnectivityFilter` and `vtkFeatureEdges`, then measure its volume with `vtkMassProperties`. The initial surface encloses 55,643.35 cell volumes, while the integral gives 57,905.84. The diffuse transition accounts for much of that difference. Each change is relative to its own initial measure. VTK is used only after the simulation.

## Reproduction

Use the [external OpenMP build](REFINEMENT.md#reproduce-the-test) of the current case. Set `app` to its absolute path and start from a fresh output directory. These commands use the thread counts of the archived runs.

```sh
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
for run in single rest flow; do
  phase_only=1
  single=0
  threads=6
  if [ "$run" = single ]; then single=1; threads=5; fi
  if [ "$run" = flow ]; then phase_only=0; fi
  (
    mkdir "$run" && cd "$run" || exit 2
    OMP_NUM_THREADS="$threads" "$app" \
      --RESOLUTION 48 --LATTICE_RELAXATION_TIME 0.506 \
      --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
      --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.015 \
      --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1 \
      --PHASE_ONLY "$phase_only" --USE_ALLEN_CAHN 1 \
      --USE_LIANG_SINGLE "$single" --descriptors::ADDEND 0 \
      --VTK_ENABLED 1 --LATTICE_VTK_ITER_T 2292 > run.log
  )
done
```

The three flat controls use one thread and `--FLAT_INTERFACE 1 --DOMAIN_EXTENT '[4 144 4]'` in place of the initial volume match and VTK options. The [run record](reference/allen_cahn.json) lists the full command arguments, thread counts, source hashes and field checks for each case. The [diagnostic archive](reference/allen_cahn.csv.gz) combines the original 14 columns with the new interface count and pressure readings. Empty entries denote inactive diagnostics.

The main runs sample every 12 steps and at the final step. The slab also records powers of two. For the time windows we take 24 regularly spaced readings per 288 steps (0.9995 ms), excluding the start of each window. The last two steps contribute to the final reading only. The runs used double precision on a Mac with OpenMP. The native VTK fields at steps 0, 2,292 and 4,322 use Float32.

From the repository root, run `python -m pytest -q tests/mass_transfer/test_allen_cahn.py` to verify the archived comparisons.
