# Gas conservation and oxygen uptake in an evolving square-channel bubble

## Ninety-six passages with an evolving bubble and flow

**Oxygen uptake was still slowing after 96 passages.** The same initially oxygen-free liquid circulated throughout. OpenLB evolved the bubble and the liquid velocity while oxygen entered across the saturated gas surface. The total-volume $k_La$ averaged **1.480 ± 0.012 s⁻¹** over the full exposure and **1.202 ± 0.022 s⁻¹** over the final 24 passages. The earlier **6.03 s⁻¹** estimate was for the 0.10–0.20 ms startup window. The long calculation used molecular diffusivity and the full 3D liquid flow to determine the oxygen flux everywhere, including at the nose. [Measured passage history](reference/summary.json) · [Original short exposure](../whole_bubble/README.md)

| Passages | $k_La$ per total channel volume (s⁻¹) | Same flow with coarser oxygen discretization (s⁻¹) |
|---|---:|---:|
| 25–48 | 1.509 ± 0.023 | 1.541 ± 0.024 |
| 49–72 | 1.346 ± 0.024 | 1.330 ± 0.033 |
| 73–96 | 1.202 ± 0.022 | 1.168 ± 0.033 |

The final block was **20.3% below** passages 25–48 and **10.7% below** passages 49–72. The simultaneous 95% intervals for the two declines were **18.1–22.6%** and **7.9–13.5%**. The first comparison establishes a decline beyond the 10% settling threshold. The coarser oxygen discretization reached the same conclusion. The ± values are 95% sampling intervals. Changing the native flow grid from 24 to 32 cells across was checked for six consecutive passages at equal physical interface thickness. The late values refer to the 24-cell flow and the fully wetted square-channel scenario. [Settling criterion and grid settings](protocol.toml) · [Six-passage flow-grid comparison](reference/interface_checks.json)

The bubble travelled 153.6 mm through the periodic square channel in 571.58 ms. The native gas inventory stayed within $2.84\times10^{-8}$% of its initial exposure value. The volume inside the measured half-phase surface increased by 0.73%. Keeping the oxygen mesh at its initial gas volume required a radial adjustment of at most 0.2452%. All 800 native flow snapshots, including those bracketing the exposure, had one connected exterior gas surface and no folds on the oxygen mesh. The native phase field contained up to eight isolated liquid cells inside the bubble. [Native gas inventory and exterior-surface measurements](reference/summary.json)

Counting oxygen entering through the bubble gave **65.82 ± 0.29%** saturation for the liquid at passage 96. An independent count in the final 3D field gave **65.76 ± 0.32%**. The gas-free slug averaged **59.90 ± 0.42%**. Its central 200 µm × 200 µm part reached **56.22 ± 0.97%** and the surrounding liquid reached **61.12 ± 0.48%**. Their difference was **4.90 ± 1.12 percentage points**. The slug held 69.37% of the dissolved oxygen. When molecular diffusion was set to zero, none of the 194,400 advected paths crossed the bubble surface. [Final 3D liquid oxygen field for ParaView](reference/oxygen_after_96_passages.vti) · [Independent inventory and advection check](reference/summary.json)

![Gas volume, interfacial areas, oxygen uptake through 96 passages and a liquid-volume-weighted section through the final oxygen field](reference/evolving_passages.png)

## Why the original bubble gained gas

The original 32-cell run gained 11.2635% gas volume in ten passages. The error came from the four flat walls. In this grid each wall lies exactly halfway between the last fluid node and the adjacent solid node. The numerical surface search returned a slightly different location on 80,384 of the 81,408 wall links. The phase boundary then returned a slightly different amount of liquid on each reflection. These errors accumulated as an apparent increase in gas volume. [Archived ten-passage measurement](../repeated_passages/reference/summary.json) · [Native wall controls](reference/wall_controls.json)

Oxygen is a passive dissolved tracer with a saturated gas reservoir. The carrier model therefore conserves its gas inventory as oxygen enters the liquid. The gas inventory is the sum of $1-\phi$ over all native fluid cells, including any detached gas. We counted it before and after collision, after streaming and wall reflection, and again after phase–momentum coupling. We also recorded every outgoing phase population. At an interior or periodic link we compared it with the receiving population at its neighbour. At a flat wall we compared it with the population returned to the same fluid node in the opposite direction. [Population diagnostics](phase_budget.h)

The generic cuboid intersection in OpenLB 1.9r0 uses a numerical ray search. Most wall fractions were $q=0.5001220703125$. In the stock Bouzidi boundary rule that value mixes in $1/4097$ of a neighbouring population. The exact half-link reflects the outgoing population with unit weight. The case now passes the analytical ray intersection with the four duct planes to the stock phase wetting and momentum boundary setters. This changes the wall location supplied to OpenLB. The solver accumulates the gas inventory directly from the evolving populations. The half-link distance follows from this mesh and these flat walls. [Case build](native.py) · [Bouzidi, Firdaouss and Lallemand (2001)](https://doi.org/10.1063/1.1399290) · [Mass conservation at phase-field walls, Lu, Yang and Xiao (2019)](https://www.global-sci.com/cicp/article/view/6749)

| Boundary distances changed | Gas-volume change over 320 native steps, 32 cells across |
|---|---:|
| Original numerical search | +0.008105% |
| Momentum only | +0.008105% |
| Phase only | +0.0000000000024% |
| Both | +0.0000000000041% |

Replaying all ten passages reproduced all 157 archived fields sampled at the same steps, byte for byte. The gas gain was 3,199.10 lattice-cell volumes. Integrating the sampled wall leakage accounted for 99.987% of the measured increase. Repeating that integration with alternate samples gave 99.994%. On the same 32-cell grid and time step, the corrected run changed by $-1.38\times10^{-9}$% over ten passages. [Full ten-passage gas budget](reference/leak_replay.json)

With the original geometry all population discrepancies occurred on wall links. With the analytical phase boundary every audited outgoing population matched its receiver, including at corners and where a wall crosses the periodic seam. [16-cell and 32-cell controls](reference/wall_controls.json)

## Conditions and rate calculation

The periodic unit cell is 1.60 mm long and 400 µm wide. The computational case retains $Re=8$, $Ca=0.08$, a gas-to-liquid density ratio of 0.2 and the fully liquid wall value that actually generated the original bubble. OpenLB advances the three-dimensional TRT momentum and conservative Allen–Cahn phase lattices at every native step. The molecular oxygen diffusivity is $2.0\times10^{-9}$ m²/s. Oxygen starts at zero once, when the flow reaches $tU_0/H=1.875$. Molecular diffusion and the evolving liquid velocity determine oxygen uptake from a saturated, connected gas surface. The same liquid circulates across the axial periodic boundary. [Scenario and plateau criterion](protocol.toml)

For each complete 1.60 mm advance of the gas centroid, the total-volume coefficient is

$$
 (k_La)_j=\frac{V_L/V_{\rm cell}}{t_j-t_{j-1}}
 \log\!\left(\frac{1-\bar C_{L,j-1}/C^*}{1-\bar C_{L,j}/C^*}\right).
$$

The independent backward calculation samples the oxygen already present in the liquid. It gives the slug-centre concentration and the concentration in the surrounding part of the slug. A separate zero-diffusivity run checks for transfer caused by numerical advection across the main bubble. [3D oxygen solver](oxygen.py) · [Transport verification](../repeated_passages/README.md)

The native gas inventory and the volume enclosed by the connected half-phase contour are separate measurements. We measure the connected volume, area, wall clearance and detached area on the original three-dimensional fields. For the oxygen calculation, the conservative liquid grid follows the measured shape and keeps the connected bubble at its initial sharp volume. We record this radial correction independently of native gas conservation. Face velocities use native cells with $\phi>0.5$. When an interpolation stencil contains no liquid, its four closest actual liquid nodes provide an inverse-distance-squared average. Each frame records how often that extension was necessary and the distance to the nearest and fourth donors. [Native geometry measurements](diagnostics.py) · [Oxygen grid](fitted.py)

## First 24 passages with the corrected bubble

After 142.9 ms, the same liquid reached **28.74 ± 0.19% of oxygen saturation**. On the 24-cell flow grid, the total-volume $k_La$ was **1.819 ± 0.027**, **1.724 ± 0.030** and **1.667 ± 0.035 s⁻¹** over passages 7–12, 13–18 and 19–24. The intervals describe sampling uncertainty. The decline between the first and last of these blocks was 8.36%, with a simultaneous 95% interval from 5.75% to 10.98%. This interval crosses the 10% settling threshold. [Calculation and criterion](protocol.toml)

The maximum change in native gas inventory through passage 24 was $7.08\times10^{-9}$%. The volume enclosed by the measured half-phase surface increased by 0.73%. Following the bubble on the oxygen grid required a radial adjustment of at most 0.245%. All 265 native fields used for this exposure, including the fields bracketing its endpoints, had a single exterior gas region. [Flow and interface measurements](diagnostics.py) · [Liquid velocity and surface reconstruction](fitted.py)

## Time-step comparison

At 24 cells across the channel, a threefold increase in the native flow time step changed the uptake in passages 10–12 from $1.79 \pm 0.05$ to $2.26 \pm 0.06$ s⁻¹ using the original liquid indicator. On the 32-cell grid the longer step gave $2.24 \pm 0.06$, $2.18 \pm 0.07$ and $2.22 \pm 0.06$ s⁻¹ over passages 5–8, 9–12 and 13–16. At this time step those three blocks met the ±10% settling criterion. At 32 cells the time-step change altered the six-passage mean bubble speed by 0.08% and the mean native liquid axial speed by 3.3%. Agreement of mean speeds alone was insufficient to establish convergence of the mass-transfer result. [Comparison protocol](protocol.toml)

The change in time step also affected long exposures. With the original liquid indicator at 24 cells, the three late 24-passage averages were 1.76, 1.77 and 1.83 s⁻¹ at the original step, and 2.24, 2.24 and 2.27 s⁻¹ at three times that step. Both series met the 10% settling criterion, although their final rates differed by 24%. Both developed small detached gas pockets. These values count transfer at the connected bubble. [Matched late uptake windows and native geometry](reference/summary.json)

## Gas pockets and oxygen uptake

With the original liquid phase indicator, small disconnected gas pockets appeared in the liquid. On the 24-cell grid, counting those pockets as oxygen sources added $2.53 \pm 0.07$ s⁻¹ over the first three passages. Moving the same interfaces past liquid with oxygen diffusivity set to zero gave an apparent $2.51 \pm 0.08$ s⁻¹. At 32 cells, the corresponding six-passage values were $1.54 \pm 0.07$ and $1.49 \pm 0.05$ s⁻¹. This advection test shows that the motion of those contours creates spurious oxygen uptake. [Paired oxygen and zero-diffusivity controls](reference/interface_checks.json)

We repeated the calculation with OpenLB transporting the gas fraction. The two formulations have the same initial density, velocity, surface force and fully liquid wall value. In an incompressible liquid, the conservative equations for a fraction and its complement are equivalent. In a discrete velocity field, they differ by the local velocity divergence. We therefore checked both the gas in the slug and the liquid inside the main bubble. [Phase implementation](wetting.py) · [Measured topology and initial fields](reference/interface_checks.json)

At the original time step, all 97 sampled exposure frames in the three-passage check had one connected exterior gas region. At most eight native liquid cells were isolated inside the bubble. The connected sharp gas volume varied from 0.8481 to 0.8544 $H^3$. Including every exterior gas contour gave $2.6082 \pm 0.0801$ s⁻¹, compared with $2.6087 \pm 0.0800$ s⁻¹ at the main bubble. The zero-diffusivity control produced zero hits in 288,000 liquid quadrature trajectories. These sampling intervals are 95% intervals over independent replicas. At three times the flow time step, the same gas indicator developed up to 472 isolated liquid cells over the first passage and exceeded the native speed limit during the second. [Three-passage comparison and failed larger-step control](reference/interface_checks.json)

## Oxygen on the finer flow grid

The oxygen mesh follows the surface touching the connected liquid slug. An isolated liquid pocket inside the bubble can create extra crossings on a line drawn from the bubble centre. We identify such pockets by native cell connectivity. Before tracing the exterior, we verify that each enclosed liquid node lies outside every interpolation cell containing exterior liquid. This preserves the measured exterior phase values and gradients. Velocity interpolation uses the connected native liquid donors. Rebuilding the 24-cell case this way reproduced the bubble geometry and every one of the 264 liquid flow intervals through passage 24 byte for byte. [Exterior reconstruction](fitted.py) · [Field comparison](mesh_check.py)

With four native cells across the diffuse interface, the 32-cell case also developed folds in the **outer** nose. Six of the 130 sampled fields had multiple exterior intersections along some of the oxygen mesh lines. At the most folded snapshot, 2.68% of the exterior surface area faced back towards the bubble centre. The six-passage sequence requires a mesh that can follow several crossings on one line. [Surface check and conditions](protocol.toml)

The entire second passage lay between folds. In a separate comparison, both grids started that passage with oxygen-free liquid and used the same oxygen discretization. Over 5.95 and 5.93 ms the 24- and 32-cell flow grids gave **3.070 ± 0.075** and **3.030 ± 0.062 s⁻¹**, respectively. The paired difference was **−0.040 ± 0.071 s⁻¹**. With molecular diffusion set to zero, all 194,400 trajectories on each grid stayed on the liquid side. This fresh-exposure comparison checks early uptake across grids. The main 96-passage calculation starts oxygen exposure only once. [Measured folds, flow-field comparisons and paired uptake](reference/interface_checks.json) · [Paired passage calculation](mesh_check.py)

Four flow cells correspond to a numerical interface thickness of 66.7 µm on the 24-cell grid and 50.0 µm on the 32-cell grid. We repeated the finer simulation at the same 66.7 µm thickness as the coarse one, with the same dimensional phase mobility and driving. All 130 sampled exterior surfaces could then be followed through six consecutive passages. There was no detached gas during exposure, with at most 12 isolated liquid cells inside the bubble. The six-passage averages were **2.266 ± 0.025 s⁻¹** on the 24-cell grid and **2.289 ± 0.039 s⁻¹** on the 32-cell grid. The finer-minus-coarser difference was **0.023 ± 0.047 s⁻¹**. The 24-cell value uses the first six passages of the continuous 24-passage oxygen calculation. On the finer grid, cumulative uptake and an independent liquid inventory gave 9.80% and 9.87% saturation. With zero diffusivity, there were zero gas hits in 194,400 trajectories. [Interface-width and resolution protocol](protocol.toml) · [Six-passage checks](reference/interface_checks.json)

## Wall wetting and the range of the oxygen model

The original case stored a nominal 60° angle on each wall cell, as in the OpenLB two-dimensional bubble example. The installed three-dimensional processor reads a lattice parameter instead. At initialization all 3,136 tested wall sites in the diffuse interface had a liquid fraction of exactly one. The oxygen estimates for the original bubble therefore describe this fully wetted wall scenario. [Measured wall condition](reference/wetting.json)

Assigning 60° to the stock parameter exposed a second issue. The three-dimensional processor normalizes a zero rotation axis at startup. All 3,136 tested sites then produced nonfinite wall values. For a plane, the normal displacement used by this processor simplifies to the length of the discrete wall normal times the cosine of the angle. Evaluating the same hyperbolic tangent profile directly gives finite wall values and agrees with an independent evaluation to double precision. We keep the stock wall reflection for the populations. [Planar evaluation](phase_marker.h) · [Startup controls](reference/wetting.json)

With a liquid-side angle of 60°, both adjacent phase samples indicated gas on 4.4% of the wall area on the 24-cell grid and 6.3% on the 32-cell grid by the start of oxygen exposure. Contact is a result of these diffuse-interface simulations. The scalar grid used for the original bubble requires liquid between the bubble and all four walls. An uptake calculation for the 60° case would need to include the evolving contact lines and distinguish gas–solid area from gas–liquid area. [Native wall-contact measurements](reference/wetting.json)

## Reproduction

From the repository root, activate the project environment and build the isolated native executable.

```sh
source scripts/env.sh
source .venv/bin/activate
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native build
python -m examples.mass_transfer.taylor_oxygen.passage.run build
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native audit --n 32 --steps 320 --every 8 --mode exact
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native build --match-force --phase-setup wet-gas
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native flow --n 24 --scale 1 --match-force --phase-setup wet-gas --passages 96 --threads 4
```

Each native run prints its results directory. Set `FLOW_DIR` to that directory. The study driver uses the measured bubble crossings to select each exposure. The 24-passage calculation follows oxygen entering the liquid. The 96-passage calculation also measures oxygen already in the liquid and repeats the advection with oxygen diffusivity set to zero. Each exposure starts from the same oxygen-free condition and retains the oxygen throughout its passages.

```sh
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.study "$FLOW_DIR" wetgas 3 12
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.study "$FLOW_DIR" wetgas 24 --modes forward
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.study "$FLOW_DIR" wetgas 96
```

For the original four-cell diffuse interface, repeat the gas-indicator flow with `--n 32 --passages 6` and set `FINE_FLOW` to that native output directory. The commands below check its outer surface and solve the matched second passage on both grids.

```sh
PASSAGE_RESULTS=results/mass_transfer/taylor_oxygen/conserved_passages
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.series catalogue \
    "$FINE_FLOW" "$PASSAGE_RESULTS/series-wetgasfine6" --passages 6
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.mesh_check audit \
    "$PASSAGE_RESULTS/series-wetgasfine6" "$PASSAGE_RESULTS/wetgasfine6-exterior.json" --m 28
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.mesh_check passage \
    "$PASSAGE_RESULTS/series-wetgas24" "$PASSAGE_RESULTS/series-wetgasfine6" \
    "$PASSAGE_RESULTS/wetgas-paired-passage2.json" --index 1
```

For the comparison at the same physical diffuse thickness, use `--interface-width-cells 5.333333333333333` in both `native build` and the 32-cell `native flow`, alongside `--match-force --phase-setup wet-gas`. The finer case then has the same $W/H=1/6$ as the 24-cell primary. Catalogue the flow as `series-wetgaswidth6` and check its surface with `mesh_check audit`. The study label for six connected-exterior passages on this grid is `wetgaswidth`.

For the original liquid-indicator comparison, use the inherited phase setup. Use `--n 24 --scale 1` and study label `originalstep` for the original time step. At three times the flow step, first run `native build --match-force`, then pass `--n 24 --scale 3 --match-force` and use study label `long`. Each 96-passage forward solution starts from one oxygen-free liquid and keeps the trajectory history throughout the exposure.

The 96-passage checks use the same measured native series. The first command counts gas pockets in the slug and liquid pockets inside the bubble. The second checks the exterior surface throughout the exposure. The third repeats the complete oxygen calculation with a coarser oxygen grid, a larger oxygen time step and every second flow snapshot.

```sh
PASSAGE_RESULTS=results/mass_transfer/taylor_oxygen/conserved_passages
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.diagnostics topology \
    "$PASSAGE_RESULTS/series-wetgas96" "$PASSAGE_RESULTS/wetgas96-topology.json"
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.mesh_check audit \
    "$PASSAGE_RESULTS/series-wetgas96" "$PASSAGE_RESULTS/wetgas96-exterior.json" --m 22
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.scalar_check \
    "$PASSAGE_RESULTS/series-wetgas96" --count 96
```

At the original time step, use 24 cells across for the 12-passage check and 32 cells for the 24-passage check. Pass the flow directory to the study driver with `coarse 3 12` or `base 6 24`, respectively. For the equal-step cross-grid check, use `--n 32 --scale 3 --match-force --passages 16` and study label `matched`. These matched runs keep the stock TRT/Liang uniform-liquid acceleration response at its original value. [Uniform-acceleration derivation and control](../moving_film/nose_refinement/README.md)

Build `native build --match-force --phase-setup probe` to check wall wetting. Run `native audit --n 24 --steps 160 --every 4 --match-force --snapshots 0 4 16 40 80 160 --phase-setup probe` and repeat with `stock-angle`, `liquid` and `gas`. The explicit stock-angle control reports a nonfinite native field. Each run writes its measured wall values to `wetting.csv`. The contact check reads the native 3D fields at the start of oxygen exposure. The two phase encodings initialize the same public liquid fraction and velocity to within double precision. [Run identifiers and conditions](protocol.toml)

With the measured studies and controls in place, these commands regenerate the compact records, the three-dimensional oxygen field and the figure. The tests reintegrate the field and check the rates against the passage history.

```sh
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.report --interfaces
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.report
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.figure
python -m pytest -q tests/mass_transfer/test_conserved_passages.py
```
