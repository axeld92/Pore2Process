# Oxygen uptake through one bubble-and-slug passage

The connected square-channel bubble gives **$k_La=2.97\pm0.05$ s⁻¹ per total channel volume** over its first 1.60 mm passage. The bubble takes **5.73 ms** to travel that distance. Over the original 0.10–0.20 ms interval, the full three-dimensional oxygen equation gives **$6.04\pm0.06$ s⁻¹** on the same 64-cell native flow used for the earlier 6.03 s⁻¹ estimate. Oxygen uptake emerges from transport over the entire saturated bubble surface, including the nose. [Earlier calculation and nose condition](../whole_bubble/README.md)

| Exposure and calculation | $k_La$ per channel volume (s⁻¹) |
| --- | ---: |
| 0.10–0.20 ms, previous oxygen-layer estimate, 64 flow cells across | 6.034 |
| 0.10–0.20 ms, full 3D transport, same 64-cell flow | 6.042 ± 0.059 |
| 0.10–0.20 ms, first part of the 48-cell passage run | 6.072 ± 0.085 |
| 0–5.728 ms, 48-cell moving bubble, integrated uptake | 2.972 ± 0.054 |
| 0–5.728 ms, independent final 3D oxygen inventory | 2.953 ± 0.083 |
| 0–5.728 ms, same 48-cell flow, coarser transport grid and doubled oxygen time step | 3.031 ± 0.096 |
| 0–5.736 ms, 40-cell moving bubble, refined oxygen calculation | 3.022 ± 0.087 |
| 0–5.546 ms, steadily translating 64-cell snapshot | 3.055 ± 0.094 |

The passage average is **51% below** the earlier short-window value. The absorption rate changes quickly after the initially oxygen-free liquid meets the gas. The estimated coefficient is 5.56 s⁻¹ in the first 0.716 ms and ranges from 2.43 to 2.79 s⁻¹ in the seven subsequent intervals. The gas surface remains at the same oxygen concentration throughout. The cell-wide liquid concentration reaches 2.13% of saturation. The sharp liquid holdup is 0.791, giving **3.76 ± 0.07 s⁻¹ per liquid volume** for the full passage. [Machine-readable estimates, time history and grid checks](reference/summary.json)

![Oxygen uptake by time interval and axial liquid oxygen concentration after one passage](reference/passage.png)

## Where the oxygen goes

At passage end, **53.8 ± 1.1% of the absorbed oxygen** is in the gas-free liquid slug, defined by the two axial tips of the bubble. The slug occupies 61.2% of the unit-cell volume and averages **1.47 ± 0.07% of saturation**. Its central 200 µm × 200 µm square averages **0.81 ± 0.08%**. The surrounding liquid in the same slug averages **1.70 ± 0.09%**. The circulation carries oxygen into the slug and leaves a measurable concentration difference across it. The backward paths trace about 31% of the oxygen in the slug to a wall-facing film, 25% to a corner-facing surface, 19% to the front cap and 24% to the rear cap. [Volume-averaged 3D oxygen field for ParaView](reference/oxygen_field.vti)

The Cartesian export contains 32 × 10 × 10 reporting cells with coordinates in µm relative to the final gas centroid. Each cell contains its liquid-average $C/C^*$, sampled liquid volume, oxygen inventory, trajectory counts and sampling standard error. Cells with no sampled liquid have undefined concentration. A zero hit count can also reflect limited local sampling. The oxygen paths themselves move continuously in three dimensions at the finer time and length scales of the transport solver.

## Checks and limits

The oxygen solver reproduced diffusion into a finite reflecting film and a translating three-dimensional Fourier concentration mode. For a saturated sphere in an obliquely rotating liquid, the analytical cumulative coefficient is 2.535 s⁻¹. Independent forward and backward calculations give 2.560 ± 0.031 and 2.524 ± 0.022 s⁻¹. In the 40-cell passage, doubling the usual time between flow observations from 0.10 to 0.20 ms gives 2.92 ± 0.09 s⁻¹. The 48-cell reconstruction agrees with the area of the native connected contour to within 0.45% throughout. Its maximum radial volume correction is 0.22% and its largest relative correction to the side fluxes is 2.1%. [Verification records](reference/summary.json)

Detached gas pockets develop in the native phase field later in the passage. Their peak fraction of the measured gas area falls from 2.49% on the 40-cell flow grid to 1.50% at 48 cells. The primary result represents one connected Taylor bubble. Treating the detached half-phase contours as additional saturated gas gives **3.16 ± 0.12 s⁻¹** at 48 cells. With identical sampling, adding them increases the estimate by **0.131 ± 0.038 s⁻¹**. They still produce **0.120 ± 0.036 s⁻¹** of apparent uptake at zero diffusivity, when the reconstructed contours move across fluid trajectories. The connected bubble alone has zero hits in the corresponding advection control. This limits the physical interpretation of the added uptake and of any small dispersed bubbles in this flow. [Contour treatment](pockets.py) · [Paired and zero-diffusivity checks](reference/summary.json)

These results apply to first exposure in the specified laminar, reduced-property flow at fixed gas saturation. The difference between the two time windows is measurable within the same numerical case. A channel operating over many passages, a different liquid residence time, or different gas and liquid properties would require its own comparison. [Channel experiment and limits on matching operating conditions](../REPORT.md#experimental-reference)

## Transport calculation

One 400 µm square channel contains a Taylor bubble and a liquid slug in a 1.60 mm periodic cell. The liquid starts oxygen-free when the OpenLB flow reaches age $tU_0/H=1.875$. The gas surface stays at equilibrium throughout the run. A passage ends when the unwrapped gas centroid has travelled 1.60 mm past a fixed station. The same liquid and its accumulated oxygen circulate across the periodic boundary. The reference flow has $U_0=0.5$ m/s, $Re=8$, $Ca=0.08$ and gas-to-liquid density ratio 0.2. These are conditions of the computational example. [Channel and physical-property sources](../REPORT.md#experimental-reference)

With $c=C/C^*$, the oxygen equation throughout the liquid is

$$
\partial_t c+\mathbf u\cdot\nabla c=D\nabla^2c,\qquad D=2.0\times10^{-9}\ \mathrm{m^2/s}.
$$

The initial condition is $c=0$. On the entire gas surface $c=1$, including the nose. The four solid walls have zero normal oxygen flux. The channel ends are periodic. The calculation takes the bubble geometry and three velocity components from the time-dependent OpenLB two-phase flow. Passive oxygen has one-way coupling to that flow. Molecular diffusion and advection determine uptake, with no prescribed nose flux, transfer correlation, liquid reaction or imposed mixing time. [Oxygen diffusivity used by Weiner et al.](https://doi.org/10.1016/j.cesx.2019.100007)

The project registers a particle dynamics with OpenLB's native three-dimensional particle system. Stochastic characteristics advance with the liquid velocity and independent molecular displacements of variance $2D\Delta t$ in each Cartesian direction. They reflect at the duct walls. A Brownian-bridge crossing calculation resolves contact with the gas between sample times. This uses a local tangent plane for the substep. Forward trajectories start throughout the liquid and measure absorbed oxygen deficit. An independent backward calculation starts throughout the final liquid and estimates local concentration as the probability of reaching the gas since exposure began. Both solve the same liquid transport equation. Stratified volume sampling places more trajectories near the interface, while retaining volume weights and sampling to the walls and the centre of the slug. [Stochastic representation of advected scalar transport, Drivas and Eyink](https://doi.org/10.1017/jfm.2017.571) · [Diffusion and boundary crossing, Gobet](https://numdam.org/item/PS_2001__5__261_0/)

Liquid-only velocity donors supply the fluxes on a grid fitted to the principal bubble. A conservative projection enforces no normal penetration relative to that moving surface, impermeable duct walls, axial periodicity and volume conservation in each moving cell. Radially rescaling the measured surface to its initial sharp gas volume removes the small drift of the half-phase contour. Native flow observations over most of the passage are 0.10 ms apart. Geometry varies linearly between observations. The liquid face flux is reconstructed separately for each interval. [Flow reconstruction](grid.py) · [OpenLB oxygen dynamics](oxygen.cpp)

For mean liquid saturation $\bar c_L(t)$ and liquid holdup $\epsilon_L=V_L/V_{\rm cell}$, the reported coefficient per total channel volume is

$$
(k_La)_{\rm cell}=\frac{\epsilon_L}{t_2-t_1}
\ln\!\left(\frac{1-\bar c_L(t_1)}{1-\bar c_L(t_2)}\right).
$$

Dividing by $\epsilon_L$ gives the coefficient per liquid volume. This inventory balance uses the instantaneous volume-mean liquid concentration as the driving-force reference, even when local concentrations vary across the slug. The reported whole-passage value is an average over first exposure. Each “±” in the numerical results denotes a 95% Monte Carlo sampling interval. Flow discretization and choices about the gas surface are checked separately.

## Reproduction

From the repository root, load the project's OpenLB environment. The flow observer reuses the original Taylor-bubble simulation and writes the three velocity components and the phase field. The native oxygen build uses the same OpenLB installation. Each run prints its output directory.

```sh
source scripts/env.sh
source .venv/bin/activate
python -m examples.mass_transfer.taylor_oxygen.passage.carrier --n 48 --threads 6
python -m examples.mass_transfer.taylor_oxygen.passage.run build
python -m examples.mass_transfer.taylor_oxygen.passage.run controls
```

Set `FLOW_DIR` to the printed carrier directory. Set `GRID_DIR` to a new project results directory for the reconstructed field. The following settings reproduce the primary passage sample. The forward calculation returns the time history. The backward calculation returns the concentration field and the liquid-slug inventory.

```sh
python -m examples.mass_transfer.taylor_oxygen.passage.grid "$FLOW_DIR" "$GRID_DIR" --m 30 --radial 40
python -m examples.mass_transfer.taylor_oxygen.passage.run forward "$GRID_DIR" --tile 32 --replicas 20 --dt-us 2.5 --seed 614391
python -m examples.mass_transfer.taylor_oxygen.passage.run backward "$GRID_DIR" --tile 34 --replicas 20 --dt-us 2.5 --seed 882317
python -m examples.mass_transfer.taylor_oxygen.passage.run backward-pockets "$GRID_DIR" --tile 26 --replicas 16 --dt-us 4 --seed 367418
python -m examples.mass_transfer.taylor_oxygen.passage.run pocket-advection "$GRID_DIR" --tile 26 --replicas 16 --dt-us 4 --seed 367418
```

The short-window calculation takes the full 64-cell flow observations produced by the earlier study. Pass its output directory to `passage.grid` with `--m 28 --radial 36`. The manufactured sphere is available through `python -m examples.mass_transfer.taylor_oxygen.passage.benchmark NEW_GRID_DIR`. The run records list trajectory counts, random seeds and time steps. To collect fresh runs, set their printed directory names in a copy of the protocol, then call `python -m examples.mass_transfer.taylor_oxygen.passage.publish --protocol PATH --output OUTPUT_DIR`. The repository tests verify the compact records and reintegrate the exported field. [64-cell flow reproduction](../whole_bubble/README.md) · [Protocol and run directory names](protocol.toml) · [Verification tests](../../../../tests/mass_transfer/test_passage.py)
