# Oxygen uptake over consecutive Taylor-bubble passages

## With the bubble and flow evolving

The 32-cell OpenLB flow followed the same liquid through ten bubble passages in **57.84 ms**. The 40-cell flow covered six passages in **34.60 ms**. The liquid started oxygen-free once, and every part of the connected bubble surface stayed at oxygen saturation. The oxygen equation determined the uptake at the nose, films, corners and rear cap. Rates use total channel volume, and “±” gives a 95% interval for trajectory sampling.

On the 32-cell flow grid, $k_La$ per total channel volume fell from **2.95 ± 0.07 s⁻¹ on passage 1** to **1.78 ± 0.06 s⁻¹ over passages 9–10**. The last pair of passages averaged 9.3% below passages 5–6. The simultaneous 95% interval spans a 4.4–14.1% decline, so these ten passages do not establish a plateau to within 10%. Halving the frequency of flow snapshots and using a coarser oxygen grid through six passages gave 2.304 s⁻¹ from first exposure, compared with 2.287 s⁻¹ using all observations.

| Passages | 32 flow cells across, $k_La$ (s⁻¹) | 40 flow cells across, $k_La$ (s⁻¹) |
| ---: | ---: | ---: |
| 1–2 | 2.78 ± 0.05 | 2.77 ± 0.08 |
| 3–4 | 2.12 ± 0.06 | 2.18 ± 0.06 |
| 5–6 | 1.96 ± 0.06 | 2.00 ± 0.05 |
| 7–8 | 1.83 ± 0.06 | — |
| 9–10 | 1.78 ± 0.06 | — |

Over the six passages common to both runs, the overall coefficient changed by **1.2%** on flow-grid refinement, from 2.287 ± 0.032 to 2.315 ± 0.033 s⁻¹. The gas-free slug's mean concentration was also close at passage 6, **7.73%** on the 32-cell flow and **7.67%** on the 40-cell flow. The division within the slug was more sensitive. The outer liquid was ahead of the centre by 0.26 ± 0.49 percentage points on the 32-cell flow and by 2.14 ± 0.44 points on the 40-cell flow.

By passage 10 the whole liquid was **14.17 ± 0.14% saturated** by integrated uptake and **14.06 ± 0.16%** by independent samples of the concentration field. The gas-free slug averaged **11.72 ± 0.20%**. Its centre had reached **12.63 ± 0.52%**, compared with **11.43 ± 0.26%** in the surrounding liquid. The corresponding centre and outer values in the fixed-flow extension were 8.88% and 12.78% at passage 10. The whole-liquid oxygen content is similar in the two runs, while the distribution across the slug depends on the flow history. [3D oxygen field after ten moving-bubble passages, with sampling errors](reference/oxygen_after_ten_passages.vti)

![Passage-by-passage uptake rates for evolving and extended flows, and oxygen in the centre and outer part of the liquid slug](reference/passages.png)

## The 96-passage extension

With the final 48-cell bubble shape and liquid velocity held fixed in the translating frame after 6.0 ms, the effective coefficient continued to decline slowly. Its average over passages 73–96 was **1.399 ± 0.034 s⁻¹** per total channel volume, at a total exposure of **0.552 s**. The average since first exposure was 1.589 ± 0.013 s⁻¹.

| Consecutive passages | 25–48 | 49–72 | 73–96 |
| --- | ---: | ---: | ---: |
| Finer oxygen grid, 3.5 µs steps (s⁻¹) | 1.566 ± 0.024 | 1.483 ± 0.029 | 1.399 ± 0.034 |
| Coarser oxygen grid, 7 µs steps (s⁻¹) | 1.541 ± 0.023 | 1.455 ± 0.035 | 1.423 ± 0.044 |

On the finer grid, the last block was **10.7% lower** than passages 25–48. Its simultaneous 95% interval gives a decline between **7.9% and 13.5%**. Relative to passages 49–72, the decline was **5.7%** with an interval of **2.2–9.2%**. The coarser calculation used 24 angular divisions per channel width and 36 radial layers, compared with 30 and 40 on the finer grid. Its first-to-last block decline was **7.7%** with an interval of **4.0–11.3%**. Both discretizations leave a steady rate to within 10% across all three blocks unconfirmed.

| Passage | Oxygen in slug centre (% saturated) | Oxygen in surrounding slug (% saturated) |
| ---: | ---: | ---: |
| 1, moving 48-cell flow | 0.81 ± 0.08 | 1.70 ± 0.09 |
| 10, extended 48-cell flow | 8.88 ± 0.39 | 12.78 ± 0.38 |
| 32, extended 48-cell flow | 27.71 ± 0.73 | 31.75 ± 0.46 |
| 96, extended 48-cell flow | 62.27 ± 1.29 | 63.79 ± 0.51 |

By passage 96 the mean difference between the surrounding slug and its centre had narrowed to **1.52 ± 1.68 percentage points**. The paired interval includes zero. The whole liquid was still taking up oxygen at about two-thirds of saturation. Direct integrated uptake gave a mean saturation of 66.98 ± 0.30%, and independent concentration samples gave 66.60 ± 0.25%. The two regional means measure mixing in the slug. The oxygen gradient next to the bubble, which sets the transfer rate, can still change. [Passage histories and independent oxygen inventories](reference/summary.json)

## How the liquid carries its oxygen forward

One passage is the time it takes the bubble centroid to travel 1.60 mm in the 400 µm square periodic channel. The same liquid slug circulates through every passage. It begins oxygen-free once. The dissolved oxygen concentration at the surface of the connected bubble stays at saturation, including at the nose. Oxygen in the liquid follows the full three-dimensional advection–diffusion equation at $D=2.0\times10^{-9}$ m²/s. The four solid walls are impermeable. The velocity field and the bubble are those of the laminar, reduced-property OpenLB example. [Original equation, flow properties and one-passage checks](../passage/README.md#transport-calculation)

The native OpenLB particle solver advances each initial oxygen-deficit trajectory until it first reaches the gas or the full run ends. Crossing a passage boundary leaves its position, state and random stream intact. The cumulative weight that has hit the interface measures the total oxygen absorbed. Independent backward trajectories sample the concentration at selected passages and trace all the way to the original oxygen-free condition. Each replica's sampled volume is normalized to the sharp liquid holdup. [Native OpenLB solver](../passage/oxygen.cpp) · [Passage and mixing analysis](transport.py)

Write $S_j=1-\bar C_{L,j}/C^*$ for the liquid's remaining oxygen deficit at crossing $j$, and $\epsilon_L=V_L/V_{\rm cell}$. The coefficient per total cell volume for that individual passage is

$$
(k_La)_j=\frac{\epsilon_L}{t_j-t_{j-1}}\ln\!\left(\frac{S_{j-1}}{S_j}\right).
$$

This distinguishes two measurable changes. Oxygen uptake per second can fall as the liquid approaches saturation. A fall in $(k_La)_j$ means the uptake is also falling relative to the remaining driving force. The slug centre is the central 200 µm × 200 µm square in the gas-free part of the channel. The surrounding slug liquid occupies the rest of those same cross-sections. Comparing their concentrations measures mixing independently of the overall uptake.

## Flow histories and the test for a plateau

The 32- and 40-cell simulations evolve the OpenLB momentum and phase lattices continuously from rest. Each crossing time comes from the unwrapped gas centroid. The longer 48-cell calculation uses the verified moving field through 6.0 ms, just after passage one. It then holds the last measured geometry and velocity fixed in the translating frame. The surface coordinates at the join are identical, and the new steady velocity satisfies impermeability at that surface. Oxygen continues to circulate and diffuse throughout this extension. The fixed-flow extension allows a longer observation of the concentration field. Butler and colleagues also advanced transient absorption on converged Taylor-bubble flow in a periodic cell. Their axisymmetric, lower-Schmidt-number calculations addressed different physical conditions. [Butler et al. (2021)](https://doi.org/10.1016/j.ijheatmasstransfer.2021.121670)

We set a practical tolerance of **10%** before evaluating the passage history. For a run of $N\ge6$ passages we use three consecutive late blocks, each $\max(2,\lfloor N/4\rfloor)$ passages long. Each block coefficient uses its actual elapsed time and starting and ending deficits. The last block is compared with each earlier block using the same trajectory replicas. Both simultaneous 95% sampling intervals for the relative change must fit inside ±10% to report a plateau over that horizon. The intervals quantify sampling error. Flow and scalar discretization are checked with separate runs. [Protocol](protocol.toml)

## Transport checks

A grid with 28 angular divisions per channel width provided native liquid velocity donors through all ten passages of the 32-cell flow. The 22- and 24-division alternatives each encountered an unsupported sampling point late in the run, at 48.4 and 56.8 ms respectively. On the 40-cell flow, 32 angular divisions provided liquid donors through the final observation. Refining the fitted grids retained the full native histories. All 69 native 40-cell fields from the earlier one-passage study matched on rerun. The connected bubble's independently reconstructed travel agreed with one channel period to within 0.17% on every passage on both grids.

Over six passages the native phase-field estimate of total gas volume grew by 6.6% on the 32-cell grid and 5.9% on the 40-cell grid. By ten passages the increase on the 32-cell grid was **11.3%**. Keeping the connected bubble's volume fixed required radial corrections up to **3.0%**. Its fitted area differed from the native contour area by up to **5.9%**. This limits how precisely the evolving-flow rate represents the physical bubble.

A rotating spherical interface has a known three-dimensional diffusion solution because the imposed liquid velocity is tangent to its concentration surfaces. With oxygen carried continuously through eight successive 0.20 ms intervals, the analytical coefficient fell from 2.535 to 0.473 s⁻¹. Every measured interval lay within 0.64 sampling standard errors of its analytical value. A separate test applied the passage calculation to the exact concentration history of a finite film with an impermeable outer wall. It recovered the film’s known late exponential decay rate and identified the plateau. [Numerical sphere control](control.py) · [Analytical and inventory tests](../../../../tests/mass_transfer/test_repeated_passages.py)

Setting molecular diffusivity to zero produced zero gas hits in the evolving 32- and 40-cell cases, and **zero gas hits in 194,400 trajectories** in the 96-passage extension. At passage 96, an initially uniform liquid tracer still occupied the expected fraction of the gas-free slug to within 0.26 ± 0.52 percentage points. Across 24 axial bins its distribution differed from the geometrical liquid volumes by 0.69% in total variation. These checks test whether numerical advection alone carries oxygen across the surface or accumulates liquid in the slug. [Control results](reference/summary.json)

## Reproduction

Use the project's existing OpenLB toolchain. The flow observer and oxygen dynamics are shared with the one-passage example. Each fresh flow or oxygen run prints its output directory. From the repository root, run

```sh
source scripts/env.sh
source .venv/bin/activate
python -m examples.mass_transfer.taylor_oxygen.passage.run build
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.carrier --n 40 --passages 6 --threads 7
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.carrier --n 32 --passages 10 --threads 5
```

Set `FLOW_DIR` to the printed 40-cell flow directory and `GRID_DIR` to a new project results directory. The forward run returns a coefficient and oxygen inventory for every passage. The backward run gives the spatial oxygen distribution after six passages.

```sh
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.prepare moving "$FLOW_DIR" "$GRID_DIR" --m 32 --radial 36
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.transport "$GRID_DIR" forward --passages 6 --tile 32 --replicas 20 --dt-us 3.5 --seed 614307
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.transport "$GRID_DIR" backward --passages 6 --tile 31 --replicas 16 --dt-us 4 --seed 740219
```

For the 32-cell history use `--m 28 --radial 32`. Its ten-passage forward run uses `--passages 10 --tile 28 --replicas 20 --dt-us 4.5 --seed 312805`. Its backward run uses `--passages 10 --tile 28 --replicas 16 --dt-us 4.5 --seed 905699`.

The 48-cell extension takes the 48-cell flow and fitted grid from the preceding study. Set `FLOW48` and `GRID48` to those directories, and set `EXTENDED` and `LONG` to two new results directories.

```sh
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.prepare hold "$FLOW48" "$EXTENDED" --original-grid "$GRID48" --passages 32
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.transport "$EXTENDED" forward --tile 31 --replicas 20 --dt-us 4 --seed 830771
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.prepare hold "$FLOW48" "$LONG" --original-grid "$GRID48" --passages 96
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.transport "$LONG" forward --tile 28 --replicas 20 --dt-us 3.5 --seed 295031
python -m examples.mass_transfer.taylor_oxygen.repeated_passages.transport "$LONG" backward --tile 23 --replicas 16 --dt-us 5 --seed 821337
```

The rotating-sphere control uses `repeated_passages.control NEW_GRID_DIR` followed by the forward transport command. Numerical settings, seeds and run names appear in the compact records. To publish a fresh run set, replace the directory names in a copy of the protocol and run `python -m examples.mass_transfer.taylor_oxygen.repeated_passages.publish --protocol PATH --output OUT_DIR`. [One-passage setup and 48-cell grid reproduction](../passage/README.md#reproduction)

To verify the archived passage rates, oxygen balance, analytical controls and 3D field, run `python -m pytest -q tests/mass_transfer/test_repeated_passages.py` from the repository root.
