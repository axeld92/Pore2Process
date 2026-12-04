# Gas conservation and oxygen uptake in an evolving square-channel bubble

The original 32-cell run gained 11.2635% gas volume in ten passages. The error came from the four flat walls. In this grid each wall lies exactly halfway between the last fluid node and the adjacent solid node. The numerical surface search returned a slightly different location on 80,384 of the 81,408 wall links. The phase boundary then returned a slightly different amount of liquid on each reflection. These errors accumulated as an apparent increase in gas volume. [Archived ten-passage measurement](../repeated_passages/reference/summary.json) · [Native wall controls](reference/wall_controls.json)

## Identifying the source

The gas inventory is the sum of $1-\phi$ over all native fluid cells, including any detached gas. We counted it before and after collision, after streaming and wall reflection, and again after phase–momentum coupling. We also recorded every outgoing phase population. At an interior or periodic link we compared it with the receiving population at its neighbour. At a flat wall we compared it with the population returned to the same fluid node in the opposite direction. [Population diagnostics](phase_budget.h)

The generic cuboid intersection in OpenLB 1.9r0 uses a numerical ray search. Most wall fractions were $q=0.5001220703125$. In the stock Bouzidi boundary rule that value mixes in $1/4097$ of a neighbouring population. The exact half-link reflects the outgoing population with unit weight. The case now passes the analytical ray intersection with the four duct planes to the stock phase wetting and momentum boundary setters. This changes the wall location supplied to OpenLB. The solver accumulates the gas inventory directly from the evolving populations. The half-link distance follows from this mesh and these flat walls. [Case build](native.py) · [Bouzidi, Firdaouss and Lallemand (2001)](https://doi.org/10.1063/1.1399290) · [Mass conservation at phase-field walls, Lu, Yang and Xiao (2019)](https://www.global-sci.com/cicp/article/view/6749)

| Boundary distances changed | Gas-volume change over 320 native steps, 32 cells across |
|---|---:|
| Original numerical search | +0.008105% |
| Momentum only | +0.008105% |
| Phase only | +0.0000000000024% |
| Both | +0.0000000000041% |

With the original geometry all population discrepancies occurred on wall links. With the analytical phase boundary every audited outgoing population matched its receiver, including at corners and where a wall crosses the periodic seam. [16-cell and 32-cell controls](reference/wall_controls.json)

## Conditions and rate calculation

The periodic unit cell is 1.60 mm long and 400 µm wide. The computational case retains $Re=8$, $Ca=0.08$, a gas-to-liquid density ratio of 0.2 and a 60° contact angle. OpenLB advances the three-dimensional TRT momentum and conservative Allen–Cahn phase lattices at every native step. Oxygen starts at zero once, when the flow reaches $tU_0/H=1.875$. Molecular diffusion and the evolving liquid velocity determine oxygen uptake from a saturated, connected gas surface. The same liquid circulates across the axial periodic boundary. [Scenario and plateau criterion](protocol.toml)

For each complete 1.60 mm advance of the gas centroid, the total-volume coefficient is

$$
 (k_La)_j=\frac{V_L/V_{\rm cell}}{t_j-t_{j-1}}
 \log\!\left(\frac{1-\bar C_{L,j-1}/C^*}{1-\bar C_{L,j}/C^*}\right).
$$

The independent backward calculation samples the oxygen already present in the liquid. It gives the slug-centre concentration and the concentration in the surrounding part of the slug. A separate zero-diffusivity run checks for transfer caused by numerical advection across the main bubble. [3D oxygen solver](oxygen.py) · [Transport verification](../repeated_passages/README.md)

The native gas inventory and the volume enclosed by the connected half-phase contour are separate measurements. We measure the connected volume, area, wall clearance and detached area on the original three-dimensional fields. For the oxygen calculation, the conservative liquid grid follows the measured shape and keeps the connected bubble at its initial sharp volume. We record this radial correction independently of native gas conservation. Face velocities use native cells with $\phi>0.5$. When an interpolation stencil contains no liquid, its four closest actual liquid nodes provide an inverse-distance-squared average. Each frame records how often that extension was necessary and the distance to the nearest and fourth donors. [Native geometry measurements](diagnostics.py) · [Oxygen grid](fitted.py)

## Reproduction

From the repository root, activate the project environment and build the isolated native executable.

```sh
source scripts/env.sh
source .venv/bin/activate
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native build
python -m examples.mass_transfer.taylor_oxygen.passage.run build
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native audit --n 32 --steps 320 --every 8 --mode exact
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.native flow --n 24 --passages 96 --threads 3
```

Each native run prints its results directory. Pass that directory to the study driver. The numbers select complete passage counts from the same continuous flow.

```sh
python -m examples.mass_transfer.taylor_oxygen.conserved_passages.study "$FLOW_DIR" coarse 3 12 96
```

For the original time-step comparison, use `--n 32 --passages 24` and `study "$FLOW_DIR" base 6 24`. For the longer 32-cell calculation, build with `native build --match-force`, start with `native flow --match-force --n 32 --scale 3 --passages 96`, then run `study "$FLOW_DIR" matched 6 24 96`. The matched run keeps the stock TRT/Liang uniform-liquid acceleration response at its original value when the lattice time step changes. The unadjusted trial produced a substantially higher physical speed. [Uniform-acceleration derivation and native control](../moving_film/nose_refinement/README.md)
