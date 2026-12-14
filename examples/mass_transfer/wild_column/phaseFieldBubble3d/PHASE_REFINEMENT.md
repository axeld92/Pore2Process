# Does grid refinement prevent the density collapse?

**No. Both motionless bubbles developed a negative local density.** At 72 cells across the diameter, the six-cell interface failed at **3.956 ms** and the nine-cell interface at **7.871 ms**. The flat controls kept positive density through 15 ms.

![Minimum density against time for the original grid and both refined grids. At 3 ms the thinner interface has a low-density ring inside the bubble.](reference/phase_refinement.png)

## What changed the failure time?

| Cells across diameter | Interface cells | Physical width (µm) | First below half air density (ms) | Last positive sample (ms) | First negative sample (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| [48](PHASE_ONLY.md) | 6 | 208.5 | 6.747 | 7.996 | 8.038 |
| 72 | 9 | 208.5 | 6.663 | 7.829 | 7.871 |
| 72 | 6 | 139.0 | 3.123 | 3.915 | 3.956 |

**Refining at fixed physical width** moved the first negative reading earlier by 0.167 ms, about 2.1%. The two runs tracked each other closely for most of the test. At the last shared positive sample, 7.829 ms, the minimum density was 0.0894 kg/m³ on the original grid and 0.0082 kg/m³ on the refined grid. Both were far below the air density of 1.138 kg/m³.

**Thinning the interface on the same grid** cut the time to the first negative reading by 49.7%. At 3.915 ms the six-cell case was down to 0.0017 kg/m³, while the nine-cell case still had 1.1347 kg/m³. At the next reading, the six-cell case reached −0.0276 kg/m³. The nine-cell case eventually reached −0.0121 kg/m³. The actual crossings lie between samples.

A finer grid alone did not fix this setup. Before returning to a rising bubble, we need a phase evolution that keeps the gas density near its target as the curved interface relaxes. These results apply to the tested OpenLB Cahn–Hilliard setup. They leave other native phase models open.

## Where the low density appeared

At 3.00 ms the six-cell interface had a shell of 35,128 cells below 90% of the target air density. Its lowest value was 0.634 kg/m³ about 0.580 mm from the center. At the same time the nine-cell interface had a minimum of 1.138 kg/m³ and no cells below that threshold.

By 6.00 ms the nine-cell case also had a shell. The minimum was 0.848 kg/m³ at a radius of 0.470 mm. Both shells lay outside the 0.209 mm central sampling radius. The central mean alone would miss the failure. The plot uses the nearest grid plane to the center and takes φ = 0.5 as the bubble boundary. Counts and extrema use the entire three-dimensional box.

Across both spheres the integrated gas volume stayed within 0.000001% of its initial value. The native velocity exports showed zero at every one of the 10,077,696 locations in each saved field. The density loss is local. The evolving phase field can assign a nonphysical density even when the total gas volume is conserved.

As a check, we evolved a flat interface at each width on the same refined spacing. Both completed the requested 15 ms. The lowest densities were 1.1263 kg/m³ for six cells and 1.1350 kg/m³ for nine cells. The strong drop is associated with the spherical cases in these tests. They do not distinguish the starting profile from the subsequent phase dynamics as the cause.

## How we kept the comparison fair

The [same OpenLB application](openlb/phaseFieldBubble3d.cpp) advances only the Cahn–Hilliard lattice. The momentum lattice and flow coupling are inactive from step zero. The phase velocity and the source from the flow remain zero. The case checks both quantities across all cells at each diagnostic. We kept the [original air and water properties and diameter](README.md#physical-and-numerical-inputs), zero gravity, no penalty and the periodic box three diameters wide. The initial gas volume is matched once to the 1.668 mm sphere. There is no subsequent clipping or volume correction.

| Setting | Original | Refined |
| --- | ---: | ---: |
| Cells across one diameter | 48 | 72 |
| Grid | 144³ | 216³ |
| Cell spacing (µm) | 34.7525 | 23.1683 |
| Time step (µs) | 3.47051 | 1.54245 |
| Liquid relaxation time for unit conversion | 0.506 | 0.506 |
| Phase relaxation time | 0.5900 | 0.7025 |
| Steps between readings | 12 | 27 |

We followed the [mobility scaling in the earlier refinement study](REFINEMENT.md#what-we-checked). The time step decreases by a factor of 4/9 with the smaller cells. Increasing the phase relaxation time keeps (τφ − 0.5)Δt equal to 0.312345 µs. The two grids report at identical physical intervals of 0.041646 ms. We compare the samples directly, without interpolation. One refinement is insufficient to establish convergence.

The density is the value that OpenLB’s linear mixture rule assigns to the evolving phase. Pure air has φ = 0 and density 1.138 kg/m³. A local dip to φ ≈ −0.001147 makes the assigned density zero. We keep the first nonpositive reading separately and stop the run. The mean over the central region, within one quarter of the nominal radius, uses 3,112 cells on the refined grid.

## Reproduction

The runs use the [OpenMP build](REFINEMENT.md#reproduce-the-test) of the [zero-velocity case](PHASE_ONLY.md#reproduction) at commit `7af9ea8`. Set `app` to its absolute path and run from an empty results directory. Each invocation requests 15 ms. The application returns status 1 when a density check fails. The VTK interval of 648 steps gives a field about every millisecond.

```sh
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
for width in 6 9; do
  threads=6
  if [ "$width" = 9 ]; then threads=7; fi
  (
    mkdir "w$width" && cd "w$width" || exit 2
    OMP_NUM_THREADS="$threads" "$app" \
      --RESOLUTION 72 --LATTICE_RELAXATION_TIME 0.506 \
      --RELAXATION_TIME_PF 0.7025 --LATTICE_STAT_ITER_T 27 \
      --INTERFACE_WIDTH "$width" --MAX_PHYS_T 0.015 \
      --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1 \
      --PHASE_ONLY 1 --descriptors::ADDEND 0 \
      --VTK_ENABLED 1 --LATTICE_VTK_ITER_T 648 > run.log
  )
done
```

For the flat controls, use one thread in separate directories. Replace `--MATCH_INITIAL_VOLUME 1` with `--FLAT_INTERFACE 1 --DOMAIN_EXTENT '[4 216 4]'` and omit both VTK options. The slab also records powers of two in lattice steps. The [run record](reference/phase_refinement.json) contains the exact inputs, hashes, checks of the native field exports and matched comparisons. The [compressed CSV](reference/phase_refinement.csv.gz) stores all diagnostic readings. Run `python -m pytest -q tests/mass_transfer/test_dtu_benchmark.py` from the repository root to verify the records.
