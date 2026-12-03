# Oxygen uptake from a Taylor bubble in a square channel

The short-exposure $k_La$ is **6.03 s⁻¹ per total channel volume**, or **7.66 s⁻¹ per liquid volume**, in the moving 64-cell OpenLB case. One bubble transfers **1.54 ng/s for each 1 mg/L of initial oxygen deficit**. The nose accounts for 2.4% of the total. The broad front shoulder contributes the largest share, and the wall-facing and corner-facing body surfaces together supply 47.1%.

| Interface region | Mean area (mm²) | Flux per initial deficit (mm/s) | Share of oxygen | Example oxygen rate (ng/s) |
| --- | ---: | ---: | ---: | ---: |
| Nose, first 80 µm | 0.0194 | 1.900, prescribed | 2.39% | 0.30 |
| Front shoulder | 0.2336 | 2.243 | 34.00% | 4.33 |
| Four wall-facing films | 0.1677 | 2.173 | 23.65% | 3.01 |
| Four corner-facing sectors | 0.1723 | 2.094 | 23.42% | 2.98 |
| Rear cap | 0.1349 | 1.890 | 16.55% | 2.11 |
| **Whole surface** | **0.7279** | **2.117** | **100%** | **12.73** |

The mass rates illustrate an air bubble in initially oxygen-free fresh water at 25 °C and 760 mm Hg. The tabulated equilibrium concentration is 8.26 mg/L. During the 0.10–0.20 ms interval, 1.27 pg enters the liquid per bubble, including 1.24 pg outside the nose. All mass rates scale linearly with the initial deficit. The flow calculation uses simplified fluid properties, with reference $Re=8$, $Ca=0.08$ and gas-to-liquid density ratio 0.2. [USGS National Field Manual, table 6.2-2](https://pubs.usgs.gov/tm/09/a6.2/tm9a6.2.pdf#page=29)

![Computed gas surface colored by the five regions and their shares of oxygen transfer over 0.10–0.20 ms](reference/uptake.png)

## Which area belongs to each region

One 400 µm square channel contains one gas bubble per 1.60 mm periodic length. The cross-section and both caps come from the full three-dimensional OpenLB field. The nose extends 80 µm along the surface from the tip at each azimuth. The calculation applies the prescribed 1.9 mm/s there during the reporting interval. The front shoulder lies between the nose and the bubble body. The rear cap begins where the body ends behind the bubble centroid.

The body spans the axial positions at which the gas cross-section is at least 90% of its maximum. On the body, each of the four sectors within 22.5° of a wall centreline faces a flat wall. The four sectors between them face the corners. For this breakdown, a corner share counts oxygen crossing the gas surface alongside a corner. Water can subsequently carry that oxygen elsewhere. The uptake calculation counts each piece of surface once. [Region definitions and numerical settings](protocol.toml)

The mean distance to the nearest wall is 21.2 µm on the wall-facing body and 44.7 µm on the corner-facing body. Each corner supplies about 5.85% of the whole-bubble total. Using wall sectors of 15° or 30° moves the wall-film share from 15.8% to 31.4% and the corner share from 31.2% to 15.6%. Their sum stays at 47.1% under this angular change. Defining the body by 85% or 95% of the peak cross-section instead gives combined body shares of 55.3% and 33.3%. All four regional partitions return the same whole-bubble uptake.

## Checks on the rate

| OpenLB case | Flow spacing (µm) | $k_La$ per total volume (s⁻¹) |
| --- | ---: | ---: |
| Moving, 40 cells across channel | 10.00 | 6.017 |
| Moving, 64 cells across channel | 6.25 | 6.034 |
| Frozen final field, 64 cells | 6.25 | 6.034 |
| Frozen final field, 88 cells | 4.55 | 6.046 |

On the moving 64-cell grid, the independent earlier oxygen calculation in a narrow wall-centre strip gave 2.310 mm/s. The whole-surface solver gives 2.315 mm/s over the same axial interval and a narrow sector around that meridian. The wider wall-facing body region averages 2.173 mm/s. The calculated nose would give 1.916 mm/s before imposing 1.900 mm/s. [Earlier moving-film oxygen calculation](../moving_film/README.md#regional-oxygen-uptake)

The material surface area agrees within 0.051% and its gas volume within 0.070% with independent marching-cubes reconstructions on the moving 64-cell grid. The smallest interface-to-wall gap is 14.6 µm. The largest normalized oxygen concentration at the outer edge of any modeled layer is $1.5\times10^{-10}$ or less. Before the prescribed nose correction, every column's accumulated oxygen supply agrees with its independently summed liquid inventory to within $6\times10^{-15}$ relative.

Halving the oxygen spacing and time step from 0.05 µm and 0.5 µs gives 6.030 s⁻¹. Reducing the surface mesh from 20,480 to 5,120 triangles gives 6.024 s⁻¹. Halving the surface tracking step, using every second OpenLB observation, or sampling tangential velocities 0.63 µm farther into the liquid changes the baseline coefficient by less than 0.004% in each case. The normal diffusion solver also matches analytical interval doses for a plane, a sphere, a closed finite film, and sheets undergoing expansion and contraction. At the reported oxygen resolution the largest difference across these five checks is 0.12% or less. [Verification cases and sensitivities](reference/summary.json)

## How far the result applies

Over this window the mean gas–liquid area is 2,844 m² per m³ of total channel volume. The mean flux of 2.117 mm/s per initial concentration deficit gives 6.020 s⁻¹ on that initial driving force. Accounting for the rise of the mean liquid concentration from 0.182% to 0.259% of the initial deficit gives 6.034 s⁻¹. Over the first 0.10 ms of exposure the same model, using its calculated nose flux, gives 14.39 s⁻¹. The oxygen-enriched layer thickens quickly even while the bulk liquid is far from saturation.

The result describes fresh liquid exposed to an established periodic bubble. A coefficient for a full contactor also depends on the contact time, the bubble spacing and oxygen carried between the wall film, corners and liquid slug. Yue et al. measured about 3.1–7.8 s⁻¹ across a 400 µm square air–water contactor in Fig. 12. Their reported liquid-slug Reynolds numbers were 180–830, and their points represent inlet-to-outlet absorption. These differences in flow properties and exposure prevent a matched validation of the present rate. [Yue et al., 2009](https://doi.org/10.1016/j.ces.2009.05.026) · [Experimental conditions and figure extraction](../../../../literature/sources/yue2009/evidence.toml)

## How the calculation follows oxygen

OpenLB provides the liquid volume fraction and three velocity components on its native grid. Each of the 11 complete native fields on each moving grid reproduces the four central planes archived in the earlier study byte for byte. In the translating gas-centroid frame, 20,480 triangles follow the surface at liquid fraction 0.5. Their normal speed follows the observed phase contour. Their tangential velocity comes from neighboring cells with liquid fraction above 0.5, projected to each observation's own interface before time interpolation. The material triangles move around the bubble, so a patch can visit more than one region. Time integration assigns oxygen to the region where it actually crosses. [OpenLB flow case](../moving_film/native/README.md) · [Earlier liquid-side nose check](../moving_film/nose_refinement/README.md#oxygen-uptake-from-liquid-side-cells)

Every patch begins with the same liquid concentration. The gas maintains a constant equilibrium concentration and there is no reaction. We normalize the dissolved concentration by the initial deficit, ΔC₀ = C* − C₀. For each moving triangle with area ratio S = A(t)/A(0), the liquid-volume coordinate normal to the surface is

$$
q=S\left(n+\tfrac12(\kappa_1+\kappa_2)n^2+\tfrac13\kappa_1\kappa_2 n^3\right).
$$

In this coordinate we solve $\partial_t c=\partial_q[D(\partial_n q)^2\partial_q c]$ with an implicit conservative finite-volume method. The area history accounts for tangential stretching and normal compression of the liquid. The tracer moves with the surface tangential velocity throughout its thin layer. The model neglects molecular diffusion along the surface and the variation of tangential velocity through that layer. The diffusivity is $2.0\times10^{-9}$ m²/s, giving a diffusion length of 0.45–0.63 µm over the reporting interval. The calculation limits each column by the distance to the wall and the local curvature. It checks the concentration at its outer boundary and compares the oxygen entering the gas-side face with the rising liquid inventory. [Surface stretching in gas absorption, Beek and Kramers](https://doi.org/10.1016/0009-2509(62)87023-7)

Let $M_1$ and $M_2$ be the total dissolved amounts above the initial condition, each divided by ΔC₀. They have units of m³. The unprescribed calculation supplies $M_1$ up to 0.10 ms. Between 0.10 and 0.20 ms, $M_2-M_1$ sums the computed regional influxes with the imposed nose contribution. For the total-volume convention,

$$
(k_La)_V=\frac{\epsilon_L}{t_2-t_1}
\ln\!\left(\frac{1-M_1/V_L}{1-M_2/V_L}\right),
\qquad V_L=\epsilon_L V,\qquad V=4H^3.
$$

The liquid-only coefficient equals $(k_La)_V/\epsilon_L$. Multiplying a regional conductance in m³/s by the actual initial deficit gives its mean oxygen mass rate. Whole-bubble kLa uses the changing mean liquid concentration as its driving force. [Original unit-cell volume convention](../REPORT.md#oxygen-uptake-in-the-3d-unit-cell)

## Reproduction

The same OpenLB 1.9 toolchain builds the full-volume observer. It changes output only. Bulk native fields go under `results/` and build products under `.local/`. From the repository root, these commands regenerate the moving fields and both oxygen balances. Each native run prints its output directory. [Environment setup](../../../../docs/guides/setup.md)

```sh
source scripts/env.sh
oxygen_module=examples.mass_transfer.taylor_oxygen.whole_bubble
oxygen_out=results/mass_transfer/taylor_oxygen/whole_bubble
uv run python -m "$oxygen_module.carrier" build
uv run python -m "$oxygen_module.carrier" run --n 40 --threads 8
uv run python -m "$oxygen_module.carrier" run --n 64 --threads 8
uv run python -m "$oxygen_module.study" case --n 40 --output "$oxygen_out/moving40.json"
uv run python -m "$oxygen_module.study" case --n 64 --sensitivities --figure "$oxygen_out/uptake.png" --output "$oxygen_out/moving64.json"
```

The frozen controls use the earlier terminal OpenLB fields at 64 and 88 cells. If the earlier bulk files are available at their recorded paths, run the commands below. To reproduce a frozen control from a new full-volume replay, run `uv run python -m "$oxygen_module.carrier" run --n 88 --threads 8` or its 64-cell counterpart, then pass `--series path/to/printed/directory` to `case --frozen`. The same `--series` flag selects an explicit moving replay when several exist.

```sh
uv run python -m "$oxygen_module.study" case --n 64 --frozen --output "$oxygen_out/frozen64.json"
uv run python -m "$oxygen_module.study" case --n 88 --frozen --output "$oxygen_out/frozen88.json"
uv run python -m "$oxygen_module.study" summary "$oxygen_out" --output "$oxygen_out/summary.json"
uv run pytest -q tests/mass_transfer/test_whole_bubble.py
```

The tests exercise the diffusion solver against analytical reference cases, the material surface curvature, liquid-only tangential velocity and the retained square-channel budgets. The compact record retains full-field hashes, regional rates, geometric comparisons and numerical controls. [Numerical record](reference/summary.json)
