# Rising air bubble in water

**Interim result, 15 December 2026.** The bubble rose in OpenLB without a drag correlation. At 50 ms on the 48-cell grid the bubble was still accelerating. Terminal speed and drag remain open.

| Interval | Cells per diameter | Speed from center motion | Mean gas speed | Width / height at end | Enclosed volume change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0–10 ms | 48 | 23.85 mm/s | 20.08 mm/s | 1.010 | +0.75% |
| 0–10 ms | 72 | 23.86 mm/s | 21.86 mm/s | 1.009 | +0.10% |
| 30–40 ms | 48 | 122.71 mm/s | 107.03 mm/s | 1.048 | +1.59% |
| 40–50 ms | 48 | 130.37 mm/s | 113.99 mm/s | 1.046 | +1.68% |

Speeds are relative to the water. The 10 ms windows each span five saved field intervals (9.995 ms). The last dimensions use the exact final export at 49.9996 ms. The first 10 ms gave almost identical center displacements of 0.2384 and 0.2385 mm. The discrepancy with the mean gas velocity fell from 18.8% to 9.2% on refinement.

During 40–50 ms the top and bottom traveled at 130.54 and 130.27 mm/s, consistent with the center. The integrated gas volume remained constant to printed precision apart from roundoff. The small excess of φ above one in the water offsets growth in the enclosed volume. At 50 ms the minimum density was 1.1383 kg/m³. All 26 exported surfaces for this 48-cell run were closed. VTK Flying Edges gave a nonfinite surface area at step 13,248. VTK Marching Cubes with Mass Properties recovered a finite area and reproduced the same center, volume and dimensions.

The [diagnostic histories](reference/rise_initial.csv.gz) and [field measurements](reference/rise_initial.json) include the complete 48-cell trajectory, the first 10 ms of the 72-cell trajectory and a separate 0.5 ms run with four ranks. The four- and sixteen-rank runs reproduced the archived stationary control through step 36 and agreed on slip to within 10⁻¹² m/s at the shared startup samples. The longer 100 ms runs need separate checks before inferring drag.

## What the test represents

The nominal bubble diameter is **1.668 mm**, the water Sauter mean digitized from [Wild, Mast and Takors, Fig. 4, §2.4](../../../../literature/sources/wild2023/evidence.toml) at 37 °C and 0.59 cm/s superficial gas velocity. The authors measured diameters in a separate optical chamber. No distinct error bar is visible for that point. We use one representative diameter. The [property scenario](../free_rise/protocol.toml) uses liquid and gas densities of 993.3 and 1.138 kg/m³, water kinematic viscosity of 6.96 × 10⁻⁷ m²/s, air dynamic viscosity of 1.90 × 10⁻⁵ Pa s and uniform surface tension of 0.07005 N/m.

The 5.004 mm cube repeats in every direction. One bubble per cube gives an ordered array with gas fraction π/162 ≈ 1.939% by construction. Its wake can return through the boundary. There is no column wall, sparger, gas feed, prescribed rise speed or drag law. The measured column holdup plays no role. No flow field or numerical result from the [earlier hybrid work](../free_rise/REPORT.md) enters OpenLB.

### Gravity

Gravity alone would accelerate the periodic box. We use the mean pressure gradient of [Loisy, Naso and Spelt (2017), §2.3, Eq. 2.8](https://auroreloisy.github.io/files/Loisy2017b_JFluidMech_bubbly-flows.pdf#page=8). With liquid fraction φ and density ρ = ρg + (ρl − ρg)φ, the applied force per volume is (ρ − ⟨ρ⟩) **g**. OpenLB averages the initialized density over the box. The conserved phase integral keeps this average fixed. Water feels a small downward force and the air feels a much larger upward force per unit volume.

The [OpenLB case](openlb/phaseFieldBubble3d.cpp) retains both lattices and the [matched initial sphere and Laplace pressure](ALLEN_CAHN_50MS.md). It uses OpenLB 1.9r0 D3Q19, interface TRT for momentum, conservative Allen–Cahn for the phase and the stock Liang coupling for capillarity, phase transport and velocity. The only case-specific coupling supplies the pressure-compensated vertical acceleration to the existing external force field. The stock uniform gravity option lacks the mean-pressure term. OpenLB's polynomial start increases gravity smoothly from zero to 9.81 m/s² downward over the first 5 ms to limit the initial pressure transient. Both phases start at rest. The initial rise speed, the bubble shape and the flow then evolve together. There is no clipping or volume adjustment during the run.

| Input | 48 cells across diameter | 72 cells across diameter |
| --- | ---: | ---: |
| Periodic grid | 144³ | 216³ |
| Cell length | 34.75 µm | 23.17 µm |
| Time step | 3.471 µs | 1.542 µs |
| Interface width | 6 cells | 9 cells |
| Liquid and phase relaxation times | 0.506, 0.59 | 0.506, 0.59 |
| Steps between flow samples | 12 | 27 |
| Steps between 3D fields | 576 | 1,296 |
| Requested duration | 50 ms | 50 ms |

This comparison holds the model interface width at D/8 (209 µm). It tests grid sensitivity at that width. A separate thickness study is needed to approach a sharp interface. As in the [stationary check](ALLEN_CAHN_50MS.md), the initial surface at φ = 0.5 encloses about 3.85% less volume than the diffuse integral of 1 − φ. Both measures are tracked.

### How we decide whether the speed has settled

* **Flow.** OpenLB sums vertical velocity weighted by 1 − φ for gas and φ for liquid, divided by each phase's volume. Slip is the gas mean minus the liquid mean. The unweighted mean inside φ < 0.5 is also archived.
* **Motion.** [VTK postprocessing](dtu/rise_surface.py) checks that all MPI blocks cover the box exactly once, shifts the periodic cut away from the bubble and extracts the φ = 0.5 surface. VTK checks that it is a single closed object and integrates its centroid, area and volume. We unwrap the vertical centroid across periodic faces and subtract the mean liquid displacement. The ratio of mean horizontal span to vertical span is one for a sphere and greater than one for a flattened bubble.
* **Terminal test.** We compare the two adjacent intervals of about 10 ms ending near 40 and 50 ms. Each spans five field intervals and 240 flow intervals. Our screening targets are less than 2% change between intervals in both speed estimates and in mean aspect ratio, less than 5% disagreement between the two speed estimates in the last interval, and less than 5% difference across grids in final interval speed and shape. We also inspect the trend inside the last interval, density, volume and the actual distance travelled. These are numerical checks chosen for this study, not experimental uncertainty bounds.
* **Force.** At terminal motion the mean interphase resistance per bubble would balance (ρl − ρg)(1 − α)gV, where α is the gas volume fraction and V = πD³/6. The periodic pressure gradient accounts for the factor 1 − α. The coefficient based on slip U and nominal area A = πD²/4 is 2F/(ρl U² A). This extends the [periodic momentum balance of Gillissen et al., Appendix A](https://multiphase.princeton.edu/sites/g/files/toruqf1791/files/gillissen.pdf#page=19) to finite air density. We do not integrate stresses on a solid boundary. The force balance by itself cannot establish a terminal speed or measure drag during acceleration.

## DTU reproduction

Use the [DTU batch script](dtu/rise.lsf) alongside the unmodified release archive and the project directories as in the [benchmark](DTU_BENCHMARK.md). The script builds on the allocated compute node. The 48-cell run also checks the stationary case first. For the 100 ms repeats change the final duration argument from 0.05 to 0.10 before submission. Allocate sufficient wall time and keep results in each job's own directory.

```bash
bsub -J olb-rise48 -n 16 -W 02:00 < dtu/rise.lsf
bsub -q milan -J olb-rise72 -n 10,16 -W 16:00 -R 'span[hosts=1] rusage[mem=2GB]' < dtu/rise.lsf
```

In a separate compute allocation load `VTK/9.3.1-python-3.12.4` and run `python3 dtu/rise_surface.py runs/JOB/n48` or select the corresponding `n72` folder. Each line gives one surface measurement. The top and bottom velocity samples use VTK probes of the native OpenLB velocity. The field hashes cover the VTI blocks concatenated in filename order.
