# Does the water move when the interface is flat?

**Yes, at first. The motion then becomes very small.** In the fifth millisecond the peak liquid speed was **0.144 mm/s** beside a flat interface and **1.54 mm/s** around the bubble at the same grid spacing and sampling times. In the last 50 ms of a three-second flat run the peak was **0.000623 mm/s**. The mean density in the air finished at **1.13866 kg/m³** against a target of **1.138 kg/m³**.

A curved interface is therefore unnecessary for the initial motion. The continuum shape used to start the calculation leaves an imbalance on the discrete grid. Letting the phase field relax before starting the flow sharply reduced that motion. The bubble retained much stronger currents over the five milliseconds we can compare. Its longer-term behaviour remains open.

![The bubble and slab over the first five milliseconds and the flat interface over three seconds](reference/flat_interface.png)

## Comparing the same air and water with and without curvature

We replaced the sphere by a water layer occupying the middle half of a periodic box. Air fills the remaining half. The two interfaces are flat and have zero Laplace pressure jump. Gravity, gas feed and external forces are off. The expected equilibrium velocity is zero everywhere.

The [OpenLB application](openlb/phaseFieldBubble3d.cpp) uses the same D3Q19 momentum and Cahn–Hilliard lattices for both shapes. The [earlier bubble study](REFINEMENT.md) supplies the spherical comparison. The [37 °C scenarios](../free_rise/protocol.toml) use densities of 993.3 and 1.138 kg/m³, water kinematic viscosity of 6.96 × 10⁻⁷ m²/s, air dynamic viscosity of 1.90 × 10⁻⁵ Pa s and surface tension of 0.07005 N/m. The [Wild et al. water diameter](../../../../literature/sources/wild2023/evidence.toml) sets the grid scale only. Their high-feed optical measurement in Fig. 4 and §2.4 gives 1.67 mm, digitized here as 1.668 mm. No separate error bar is visible for that point. The slab dimensions and all preparation times are numerical choices.

For the main pair the spacing is 34.75 µm, the time step is 3.471 µs, and the transition spans six cells. The momentum collision is OpenLB's interface TRT. We retain the sphere's starting pressure convention, with the curvature term set to zero for the slab. The largest speed among liquid cells with φ > 0.99 is sampled every 41.65 µs. Each column below uses 24 successive readings. The five windows end at 4.998 ms. Time zero, extra early samples and the final partial interval are excluded.

| Geometry and grid | First ms | Second ms | Third ms | Fourth ms | Fifth ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sphere, 48 cells per diameter | 1.547 | 1.756 | 1.693 | 1.494 | 1.539 |
| Flat, same spacing | 0.605 | 0.206 | 0.178 | 0.159 | 0.144 |
| Sphere, 40 cells per diameter | 1.474 | 1.500 | 1.370 | 1.301 | 1.204 |
| Flat, same spacing | 0.561 | 0.230 | 0.179 | 0.156 | 0.153 |

All speeds are in mm/s. Sampling **every step** in the finest flat case gave 0.974 mm/s in the first window and 0.165 mm/s in the fifth. The matched comparison understates short peaks. A separate test using OpenLB's regularized momentum collision also gave lower fifth-window speeds for flat interfaces. At 32 cells and a four-cell transition the pair was 0.00790 versus 0.956 mm/s. At 40 cells and a five-cell transition it was 0.00956 versus 0.708 mm/s.

## Where the motion starts

OpenLB computes the chemical potential μ from the local phase field and its discrete Laplacian. Its coupling applies a capillary force density −φ∇μ. A uniform μ removes that force. We measure the range max(μ) − min(μ) over the whole box in pressure units. A range diagnoses nonuniformity but gives neither the local force nor its cancellation by pressure. The initial populations use zero velocity. The reported step-zero velocity includes OpenLB's force correction after coupling.

- At the finest spacing the flat interface began with a **69.28 Pa** range despite its smooth analytical profile. After 5 ms it was **12.61 Pa**. Setting surface tension to zero made the range and kinetic energy zero and left the water at rest. That control also removes the free-energy contribution driving phase relaxation.
- With uniform initial pressure, the first and fifth matched peaks were **1.651 and 0.257 mm/s**. With the transformed initial pressure −φμ they were **0.605 and 0.144 mm/s**. Both runs evolved freely. Changing the starting pressure alone left a residual.
- We reran the 32-cell sphere to measure μ. Its range fell from **252.55 to 227.64 Pa** in 5 ms. For the flat case at that spacing it fell from **46.19 to 14.32 Pa**. The corresponding fifth-window speeds were **1.052 and 0.133 mm/s**. This coarser sphere also had an overly dense core, so the comparison diagnoses the numerical problem.

Curvature, pressure balance, gas fraction and the flow paths all change when a sphere becomes a slab. The difference in peak speeds cannot be assigned entirely to curvature or subtracted as a correction to a rising-bubble calculation.

## Letting the interface relax

With both lattices evolving from the start, the finest flat case reached a μ range of **0.0111 Pa** at 3 s. The largest sampled change in the integrated gas volume over the long run was **0.00065%**. The lightest cell dipped to 1.1262 kg/m³ near 14 ms. The mean in a fixed air band reached 1.1593 kg/m³ near 0.30 s before returning to within 0.06% of the target at 3 s. A small volume error can coexist with a transient density error.

We also let **only the native Cahn–Hilliard lattice** evolve at zero velocity for a prescribed number of steps before the first coupling. This isolates the starting profile. The momentum lattice began with uniform pressure in every preparation test. Both lattices then advanced together. We never clipped the phase field or rescaled gas volume. These preparatory steps are excluded from elapsed flow time.

| Phase steps before coupling | Initial μ range (Pa) | Initial mean air density (kg/m³) | Peak over the next 50 ms (mm/s) |
| ---: | ---: | ---: | ---: |
| 0 | 69.285 | 1.138003 | 1.469 |
| 1,440 | 12.648 | 1.138007 | 0.444 |
| 14,400 | 1.909 | 1.136849 | 0.121 |
| 144,000 | 0.304 | 1.156205 | 0.0207 |
| 864,000 | 0.0111 | 1.138666 | 0.000749 |
| 3,456,000 | 0.00000102 | 1.138004 | 0.000000130 |

For this table we used the 600 shared readings at intervals of 24 steps, covering 49.98 ms. Sampling twice as often in the first and last rows gave peaks of 1.651 and 1.31 × 10⁻⁷ mm/s. The longest preparation takes about 12 s in equivalent phase-field time. The gas volume was within 0.00000024% of half the box throughout the subsequent 50 ms. The 144,000-step result shows why speed alone cannot determine when to stop preparation.

## What we checked against Ju et al.

[Ju et al., §3.1, equation 3.1 and Figs. 1–2](https://arxiv.org/pdf/2311.10827#page=8) placed a liquid layer between y = 32 and 96 on a 32 × 128 periodic grid. They followed kinetic energy, chemical potential and spurious velocity to equilibrium. They report late velocities of order 10⁻¹⁵ and energies of order 10⁻²⁵. These quantities are in lattice units. Their benchmark has different transport properties from the physical case above.

The [2D OpenLB case](juFlat2d/juFlat2d.cpp) follows the stock `flatInterfaceEOC2d` Cahn–Hilliard example. We used D2Q9, BGK for both lattices, ρᵥ = 1, νᵥ = νₗ = 0.1, σ = 0.005, W = 4, τ = τφ = 0.8 and α = 1, giving mobility 0.1 by equation 2.27. The liquid density is 10 or 1,000 as in the caption of Fig. 2. OpenLB's `SmoothIndicatorFactoredCuboid2D` uses the nearer tanh interface. At these dimensions omitting the opposite tail changes the initial phase fraction by at most 1.3 × 10⁻¹⁴. We used uniform starting pressure.

| Density ratio | Peak speed at step 10⁶, full grid | Total energy at step 10⁶, full grid | Largest sampled speed over steps 9–10 million, narrow grid | Final μ range, narrow grid |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 2.50 × 10⁻¹⁴ | 3.03 × 10⁻²⁴ | 3.02 × 10⁻¹⁴ | 4.44 × 10⁻¹² |
| 1,000 | 6.77 × 10⁻¹⁶ | 3.36 × 10⁻²⁶ | 1.93 × 10⁻⁶ | 7.40 × 10⁻⁷ |

The long runs used a 2 × 128 periodic strip since the initial fields are uniform along x. Through 10⁶ steps the full grid and strip agreed at all 121 common samples in velocity, μ extrema and minimum density. Energy and integrated liquid amount agreed to relative tolerance 10⁻¹² after scaling by the number of columns. The smaller domain excludes long waves along the interface. The energy is ½ Σρ|u|² using the physical mixture field on the momentum lattice.

**The benchmark is a partial reproduction.** Both ratios became quiet, then moved again. At ratio 10 the strip returned to very low speeds by 10⁷ steps. At 1,000 it still showed motion. We have no full-width result beyond 10⁶ steps and cannot claim Ju et al.'s final equilibrium at high ratio. The physical 3D runs have different viscosities, lattice parameters, collision rules and durations. Their low velocities over the tested period give no guarantee of indefinite stability.

## Checks and reproducibility

- The 3D slab uses `PlanarInterface3D` with the same nearest-interface convention. The default offset places the interfaces at one and three quarters of the normal span. For the main case the span is 144 cells, equal to the side of the sphere box. The two in-plane spans of 2, 4 and 8 cells gave identical printed speeds and μ extrema at all 133 shared samples through 5 ms. The long run uses 2 × 144 × 2 and samples every 120 steps plus powers of two and the endpoint. The 50 ms blocks use those sampled speeds. The short and long runs start independently from identical fields per column.
- Moving the interfaces half a cell changed the fifth-window peak from 0.144 to 0.145 mm/s and the last 50 ms peak at 3 s from 0.000623 to 0.000619 mm/s. Normal spans of 128 and 288 cells gave 0.155 and 0.137 mm/s in the fifth window. The spacing tests check sensitivity to the box and interface placement.
- Gas volume is Δx³ Σ(1 − φ). We compare it with half the periodic box and also track its change relative to the starting value. The air sample covers 0 ≤ y ≤ Ly/16. Minimum density uses every cell. The 3D chemical potential is in Pa and kinetic energy in J for the actual domain. Compare energies only for like volumes. For a zero speed field the OpenLB maximum returns its initialization value of about 2.23 × 10⁻³⁰⁸ m/s.
- We checked 2,070 original OpenLB files against the archive. All 18 short flat cases reproduced every printed field after adding optional phase relaxation. The 32-cell bubble repeated all nine original fields at all 121 archived samples. The final build repeated every new field through its first four outputs. Both full-width 2D cases repeated through 100,000 steps after correcting the signed μ maximum. All full-width μ ranges straddled zero. The long strips use the signed diagnostic throughout.

Build from the project root. Both applications use the stock OpenLB build through the existing project helper.

```sh
source scripts/env.sh
case_dir=examples/mass_transfer/wild_column/phaseFieldBubble3d
build_dir="$PWD/.local/wild_column/flat_replay"
result_dir="$PWD/results/mass_transfer/wild_column/phaseFieldBubble3d/flat_replay"
mkdir -p "$result_dir"
.venv/bin/python -c "from pore2process_demo.runtime.openlb import build_case; build_case('$case_dir/juFlat2d', '$build_dir/juFlat2d', '$result_dir/build2d')"
.venv/bin/python -c "from pore2process_demo.runtime.openlb import build_case; build_case('$case_dir/openlb', '$build_dir/phaseFieldBubble3d', '$result_dir/build3d')"
cd "$result_dir"
export OMP_NUM_THREADS=1
"$build_dir/juFlat2d/juFlat2d" --RHO_LIQUID 1000 --DOMAIN_EXTENT '[32 128]' \
  --MAX_LATTICE_T 1000000 --LATTICE_STAT_ITER_T 10000 > full_1000.log
bubble="$build_dir/phaseFieldBubble3d/phaseFieldBubble3d"
"$bubble" --FLAT_INTERFACE 1 --DOMAIN_EXTENT '[4 144 4]' --RESOLUTION 48 \
  --LATTICE_RELAXATION_TIME 0.506 --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
  --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.005 --INITIALIZE_CAPILLARY_PRESSURE 1 > slab.log
"$bubble" --FLAT_INTERFACE 1 --DOMAIN_EXTENT '[2 144 2]' --RESOLUTION 48 \
  --LATTICE_RELAXATION_TIME 0.506 --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 120 \
  --INTERFACE_WIDTH 6 --MAX_PHYS_T 3 --INITIALIZE_CAPILLARY_PRESSURE 1 > long.log
"$bubble" --FLAT_INTERFACE 1 --DOMAIN_EXTENT '[2 144 2]' --RESOLUTION 48 \
  --LATTICE_RELAXATION_TIME 0.506 --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
  --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.05 --PHASE_RELAXATION_STEPS 3456000 > prepared.log
```

The [run record](reference/flat_interface.json) gives the effective options, source hashes, checks and extrema for each run. Use brackets around vector arguments as shown and confirm the dimensions printed by OpenLB. The [2D output](reference/ju_flat.csv.gz) includes all reported samples. The [3D output](reference/flat_interface.csv.gz) retains short comparisons and selected longer-run samples including extrema. The [previous sphere records](reference/refinement.csv.gz) supply the 40- and 48-cell curves.

## Next test

Keep gravity off. Test whether a curved interface can approach equilibrium with the appropriate pressure jump while retaining the specified bubble volume and air density. Track μ, pressure, peak liquid speed and the gas volume together. A spherical bubble can change size during phase relaxation, so the flat preparation time cannot simply be transferred to it. Drag and oxygen transfer remain unverified.
