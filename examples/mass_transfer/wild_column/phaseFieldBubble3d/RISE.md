# Does the bubble reach terminal speed?

**The final interval speeds from tracking the bubble agree to within 0.5% across grids. The bubble was still accelerating at 100 ms.** The 72-cell bubble rose at 159 mm/s relative to the water over the last 10 ms. It was 3.5% wider than tall at the end. We can predict transient motion and deformation with OpenLB alone. We cannot yet assign a terminal drag coefficient.

## What the two grids show

| Quantity | 48 cells across diameter | 72 cells across diameter |
| --- | ---: | ---: |
| Center speed, 40–50 ms | 130.4 mm/s | 130.7 mm/s |
| Center speed, 80–90 ms | 151.8 mm/s | 152.4 mm/s |
| Center speed, 90–100 ms | 158.3 mm/s | 159.0 mm/s |
| Increase between last two intervals | 4.28% | 4.34% |
| Mean gas speed, 90–100 ms | 138.9 mm/s | 150.4 mm/s |
| Center speed above mean gas speed | 13.94% | 5.74% |
| Width / height after 100 ms | 1.0353 | 1.0347 |
| Width × height after 100 ms | 1.679 × 1.621 mm | 1.676 × 1.619 mm |
| Rise distance in the fixed box frame | 11.90 mm | 11.95 mm |
| Final change in enclosed volume | +1.89% | +1.40% |

Both center and gas speeds in the table are relative to the **box-wide mean water velocity**. The intervals follow the saved fields, so the last complete one runs from 89.955 to 99.951 ms. Final shape and volume use the separate 100 ms export. Each grid shows a peak width/height ratio near 1.048 at 40 ms and slight rounding afterwards.

![Bubble speed, aspect ratio and volume on both grids](reference/rise.png)

### Which speed describes the bubble?

Tracking the surface answers how fast the bubble travels. The fine-grid top, center and bottom rose at **159.18, 158.99 and 158.93 mm/s** over the last interval. This agreement rules out a change in bubble height as the main explanation of the measured rise. The mean over the gas uses the computed velocity throughout the diffuse bubble. It differs by 7.6% between grids, relative to the finer value. Refining narrowed the gap with the traveling surface, but both grids still miss our 5% agreement target. We have not established the source of that gap.

### Why the water ahead matters

The bubble traveled about 2.4 box lengths. A bubble leaving through the top reappears at the bottom, and the moving water also crosses that boundary. We sampled the water halfway between successive bubble centers, 1.5 diameters ahead. We averaged the vertical velocity across a disk one diameter wide, centered on the bubble path, and separately over locations at least one diameter away from the axis in the same plane.

![The upward stream through the periodic box and its development over time](reference/rise_water.png)

On the fine grid the disk average rose from **4.4 mm/s at 10 ms to 56.6 mm/s at 50 ms and 150.6 mm/s at 100 ms**. At 100 ms the outer water was moving downward at 17.5 mm/s. The corresponding coarse-grid values were 145.2 mm/s upward on the path and 17.5 mm/s downward off it. The smallest liquid fraction on any sampled plane was 0.99967 to five decimal places.

These are local measurements in the fixed box frame. The whole-plane average on the fine grid was only 3.3 mm/s at 100 ms. Halving the sampling disk radius raised the average to 193.5 mm/s because the flow is faster near the axis. That sensitivity makes a local disk average unsuitable as a substitute for the mean water velocity in the drag definition.

This flow is consistent with wake interactions in an ordered array. [Loisy, Naso and Spelt (2017), Figs. 5–6](https://auroreloisy.github.io/files/Loisy2017b_JFluidMech_bubbly-flows.pdf#page=16) found that vertically aligned bubbles can accelerate again as they encounter the wake of a preceding bubble. Their parameters differ from ours. A single box size cannot establish how much of the continued acceleration comes from periodicity.

### What this means for drag

For this periodic array the nominal upward drive is **23.20 µN per bubble** at full gravity. That value follows from the density contrast, gas fraction and imposed pressure gradient. Inferring a steady drag coefficient would require a stable relative speed and a defensible steady force balance. Both grids fail the speed test. We therefore leave terminal drag undetermined.

**Next test.** Double the vertical period from three to six diameters at 48 cells per diameter, keeping the horizontal width, physical properties, interface width and start ramp fixed. Compare the water ahead and the center speed at equal times and travel distances. The imposed array fraction would fall from 1.94% to 0.97%, so this is a spacing sensitivity test. A separate horizontal-size and interface-thickness study would still be needed before using a single-bubble result for the Wild column.

## Numerical checks

* **Stability.** Both grids reached 100 ms. The minimum density at the end was 1.1383 and 1.1384 kg/m³ against a target of 1.138 kg/m³. The absolute net applied body force over the whole box never exceeded 1.42 × 10⁻¹⁶ N at the logged samples. This checks the imposed gravity balance only.
* **Volume.** The integrated gas fraction drifted by less than 10⁻⁸% at printed precision. All 102 surfaces from the two long runs were single closed bubbles. The volume they enclosed increased slightly. Values of φ above one in the water contribute negatively to the integrated gas volume and offset that increase. At 100 ms the excess totaled 1.80% and 1.32% of the nominal gas volume on the two grids.
* **Repeatability.** The 50 and 100 ms runs started independently on different MPI partitions. Across 1,201 shared samples per grid, the maximum differences in the phase-weighted relative speed were 0.00119 mm/s at 48 cells and 0.000335 mm/s at 72. The largest difference in vertical position over 25 shared fields was below 0.018 µm. Repeating the same grid gives a closer match than changing the grid.
* **Startup.** The short four-rank run and the sixteen-rank run reproduced the archived zero-gravity case through step 36. With gravity on, their gas speeds relative to water agreed within 10⁻¹² m/s through 0.5 ms. The original [interim histories](reference/rise_initial.csv.gz) and [measurements](reference/rise_initial.json) remain available.
* **Surface extraction.** VTK Flying Edges returned a nonfinite area at step 13,248 of the first 48-cell run. VTK Marching Cubes and Mass Properties recovered a finite area at the same center, volume and dimensions. The analysis uses the latter procedure throughout.

## What the test represents

The nominal bubble diameter is **1.668 mm**, the water Sauter mean digitized from [Wild, Mast and Takors, Fig. 4, §2.4](../../../../literature/sources/wild2023/evidence.toml) at 37 °C and 0.59 cm/s superficial gas velocity. The authors measured diameters in a separate optical chamber. No distinct error bar is visible for that point. We use one representative diameter. The [property scenario](../free_rise/protocol.toml) uses liquid and gas densities of 993.3 and 1.138 kg/m³, water kinematic viscosity of 6.96 × 10⁻⁷ m²/s, air dynamic viscosity of 1.90 × 10⁻⁵ Pa s and uniform surface tension of 0.07005 N/m.

The 5.004 mm cube repeats in every direction. One bubble per cube gives an ordered array with gas fraction π/162 ≈ 1.939% by construction. Its wake can return through the boundary. There is no column wall, sparger, gas feed, prescribed rise speed or drag law. The measured column holdup plays no role. No flow field or numerical result from the [earlier hybrid work](../free_rise/REPORT.md) enters OpenLB.

### Gravity

Gravity alone would accelerate the periodic box. We use the mean pressure gradient of [Loisy, Naso and Spelt (2017), §2.3, Eq. 2.8](https://auroreloisy.github.io/files/Loisy2017b_JFluidMech_bubbly-flows.pdf#page=8). With liquid fraction φ and density ρ = ρg + (ρl − ρg)φ, the applied force per volume is (ρ − ⟨ρ⟩) **g**. OpenLB averages the initialized density over the box. The conserved phase integral keeps this average fixed. Water feels a small downward force and the air feels a much larger upward force per unit volume.

The [OpenLB case](openlb/phaseFieldBubble3d.cpp) retains both lattices and the [matched initial sphere and Laplace pressure](ALLEN_CAHN_50MS.md). It uses OpenLB 1.9r0 D3Q19, interface TRT for momentum, conservative Allen–Cahn for the phase and the stock Liang coupling for capillarity, phase transport and velocity. The only case-specific coupling supplies the pressure-compensated vertical acceleration to the existing external force field. The stock uniform gravity option lacks the mean-pressure term. OpenLB’s polynomial start increases gravity smoothly from zero to 9.81 m/s² downward over the first 5 ms to limit the initial pressure transient. Both phases start at rest. The bubble speed, shape and flow then evolve together. There is no clipping or volume adjustment during the run.

| Input | 48 cells across diameter | 72 cells across diameter |
| --- | ---: | ---: |
| Periodic grid | 144³ | 216³ |
| Cell length | 34.75 µm | 23.17 µm |
| Time step | 3.471 µs | 1.542 µs |
| Interface width | 6 cells | 9 cells |
| Liquid and phase relaxation times | 0.506, 0.59 | 0.506, 0.59 |
| Steps between flow samples | 12 | 27 |
| Steps between 3D fields | 576 | 1,296 |
| Independent run durations | 50 and 100 ms | 50 and 100 ms |

This comparison holds the model interface width at D/8 (209 µm). It tests grid sensitivity at that width. A separate thickness study is needed to approach a sharp interface. As in the [stationary check](ALLEN_CAHN_50MS.md), the initial surface at φ = 0.5 encloses about 3.85% less volume than the diffuse integral of 1 − φ. Both measures are tracked.

### How we decide whether the speed has settled

* **Flow.** OpenLB sums vertical velocity weighted by 1 − φ for gas and φ for liquid, divided by each phase's volume. Slip is the gas mean minus the liquid mean. The unweighted mean inside φ < 0.5 is also archived.
* **Motion.** [VTK postprocessing](dtu/rise_surface.py) checks that all MPI blocks cover the box exactly once, shifts the periodic cut away from the bubble and extracts the φ = 0.5 surface. VTK checks that it is a single closed object and integrates its centroid, area and volume. We unwrap the vertical centroid across periodic faces and subtract the mean liquid displacement. The ratio of mean horizontal span to vertical span is one for a sphere and greater than one for a flattened bubble.
* **Terminal test.** We compare adjacent intervals of about 10 ms ending near 40 and 50 ms and again near 90 and 100 ms. Each spans five field intervals and 240 flow intervals. Our screening targets are less than 2% change between intervals in both speed estimates and in mean aspect ratio, less than 5% disagreement between the two speed estimates in the last interval, and less than 5% difference across grids in final interval speed and shape. We also inspect the trend inside the last interval, density, volume and the actual distance travelled. These numerical checks are study choices. They give no estimate of experimental uncertainty.
* **Force.** At terminal motion the mean interphase resistance per bubble would balance (ρl − ρg)(1 − α)gV, where α is the gas volume fraction and V = πD³/6. The periodic pressure gradient accounts for the factor 1 − α. The coefficient based on slip U and nominal area A = πD²/4 is 2F/(ρl U² A). This extends the [periodic momentum balance of Gillissen et al., Appendix A](https://multiphase.princeton.edu/sites/g/files/toruqf1791/files/gillissen.pdf#page=19) to finite air density. The simulation has no solid bubble boundary on which to apply a wall drag functor. The force balance by itself cannot establish a terminal speed or measure drag during acceleration.

## DTU reproduction

The [batch script](dtu/rise.lsf) builds inside each DTU allocation, using the [benchmark setup](DTU_BENCHMARK.md) and untouched OpenLB archive. The simulations used GCC 15.2.0 and Open MPI 5.0.8, double precision and one CPU thread per rank. We used 16 and 14 MPI ranks for the 50 ms pair, then 13 and 32 for the 100 ms pair. The 100 ms runs restart at time zero. The final 72-cell run used four nodes.

```bash
bsub -J olb-rise48 -n 16 -W 02:00 < dtu/rise.lsf
bsub -q milan -J olb-rise72 -n 10,16 -W 16:00 -R 'span[hosts=1] rusage[mem=2GB]' < dtu/rise.lsf
sed 's/runBubble "n$n" 0.05 -9.81 1/runBubble "n$n" 0.10 -9.81 1/' dtu/rise.lsf | bsub -J olb-rise48 -n 12,20 -W 04:00
sed 's/runBubble "n$n" 0.05 -9.81 1/runBubble "n$n" 0.10 -9.81 1/;s/span\[hosts=1\]/span[ptile=8]/' dtu/rise.lsf | bsub -J olb-rise72 -n 32 -W 14:00
```

In a separate DTU compute allocation load `VTK/9.3.1-python-3.12.4` and use the run folder for the appropriate grid. The [water measurement](dtu/rise_midplane.py) reuses the [surface analysis](dtu/rise_surface.py) and verifies each field hash. The plane is the closest lattice plane to the halfway position. The optional axial images use the nearest vertical section to the center of the bubble, recentered by whole cells.

```bash
run=runs/30779493/n72
python3 dtu/rise_surface.py "$run" > "$run/shape.jsonl"
python3 dtu/rise_midplane.py "$run" --slices "$run/sections" > "$run/midplane.jsonl"
```

The [run record](reference/rise.json) gives the arguments, source and VTI hashes, timings, surfaces, water samples and interval averages. The [compressed OpenLB history](reference/rise.csv.gz) contains 7,223 diagnostic rows. From the repository root run `python -m pytest -q tests/mass_transfer/test_rising_bubble.py` to verify the archived comparisons without launching a solver.
