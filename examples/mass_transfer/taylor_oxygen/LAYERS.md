# Oxygen uptake in a flowing film and around a Taylor bubble

OpenLB recovered the analytical flux in a flowing film to **0.17%**. On the frozen bubble, the locally refined oxygen calculation remained bounded and conserved oxygen across the fine and coarse liquid grids. On the finest flow grid, the wall-film flux exceeded the nose flux by **22% or 4%**, depending on how the normal liquid velocity was reconstructed. This sensitivity limits the quantitative comparison between regions.

The model maintains the gas surface at saturation and begins with stripped liquid. Dissolved oxygen has molecular diffusivity $D=2.0\times10^{-9}$ m²/s. We report interfacial flux divided by the initial concentration difference, $J/(C^*-C_0)$, in mm/s. This quantity can be compared directly between calculations without choosing a solubility, dissolved-oxygen mass fraction or empirical transfer coefficient. [Original unit-cell study](REPORT.md)

## The flowing-film reference

A uniform liquid velocity of 0.5 m/s carries oxygen along a 125 µm saturated surface. The opposite wall of the 8 µm film is impermeable. The inlet supplies oxygen-free liquid and the outlet passes dissolved oxygen with the outgoing flow. The surface segment from 50 to 100 µm corresponds to a contact time of 0.10 to 0.20 ms. Over this interval, the diffusion length $\sqrt{Dt}$ grows from 0.45 to 0.63 µm.

For a plug velocity $U$ and negligible axial diffusion, the liquid at $x$ has been exposed for $t=x/U$. Short-time diffusion then gives $J/(C^*-C_0)=\sqrt{DU/(\pi x)}$. The mean over the observed segment is **2.090231 mm/s**. We also solved the steady equation $U c_x=D(c_{xx}+c_{yy})$ in the finite film, with a specified total inlet flux and zero diffusive outlet flux. Its mean is **2.090261 mm/s**. Axial diffusion and the end conditions change the reference by **0.0014%** here. [Finite-domain solution](film_reference.py)

| OpenLB oxygen spacing | Time step | Mean normalized flux | Error against the full solution |
| ---: | ---: | ---: | ---: |
| 0.2 µm | 2.5 µs | 2.10458 mm/s | +0.685% |
| 0.1 µm | 0.625 µs | 2.09376 mm/s | +0.168% |

The computations included axial advection and diffusion, gas supply, inlet and outlet transport, and oxygen stored at reflecting walls. The concentration stayed between zero and saturation to roundoff. Reducing the 0.1 µm-grid time step to 0.50 µs gave a smaller mean flux error but produced persistent negative concentrations, with a minimum of −0.014. The 0.625 µs setting met both tests. [Flowing-film methods and controls](flowing_film/README.md)

## Transfer on the frozen bubble

The OpenLB phase field supplies the interface shape, and its moving-frame liquid velocity supplies the transport field. Distances use a 400 µm channel width and velocities use a 0.5 m/s reference speed. The two-phase calculation uses reference $Re=8$, $Ca=0.08$ and reduced density contrast. These choices isolate the oxygen calculation at $Pe=100{,}000$. A physical prediction for Yue et al.’s air–water experiment also requires hydrodynamics appropriate to that experiment and oxygen uptake along the full channel. [Original protocol](protocol.toml) · [Yue et al. (2009)](https://doi.org/10.1016/j.ces.2009.05.026)

Locally refining a species field while retaining a coarser momentum field follows a published approach to the high-Schmidt-number problem. Here the bubble is frozen during oxygen uptake, so scalar-grid convergence and sensitivity to the independently computed carrier grid can be tested separately. [Panda et al. (2020)](https://doi.org/10.1016/j.ces.2020.115900)

For the bubble, a conservative finite-volume oxygen solver follows a strip along the central symmetry plane from the forward tip to mid-body. Its separate analytical checks at 0.1 µm gave a **+0.39%** flux error for the flowing film and **−0.063%** for transient diffusion from a fixed sphere. The inner 1.6 µm shares one face flux with a coarser liquid grid extending to 12 µm. Both liquid inventories are advanced in time. Fresh liquid entering the strip is oxygen-free. On the 40-cell flow grid, **3.25%** of the cumulative interfacial supply had crossed the fine-to-coarse join by 0.20 ms. This exchange is local to the modeled strip. [Patch equations, controls and boundary conditions](bubble_patches/README.md)

The following fluxes are averages from 0.10 to 0.20 ms after the initially stripped bubble-side liquid was exposed to gas. The nose region spans the first 80 µm of arclength from the stagnation point. The wall-film region spans axial positions 40–120 µm forward of the gas centroid.

| Cells across the channel | Normal liquid velocity | Nose flux (mm/s) | Wall-film flux (mm/s) |
| ---: | --- | ---: | ---: |
| 32 | Reconstructed from continuity | 1.910 | 2.246 |
| 32 | From the carrier velocity increment | 2.071 | 2.104 |
| 40 | Reconstructed from continuity | 1.909 | 2.338 |
| 40 | From the carrier velocity increment | 2.084 | 2.170 |

Both reconstructions enforce zero penetration at the gas surface. The first uses the simulated tangential velocity and spanwise expansion to recover normal motion. The second retains the carrier's change in normal velocity with distance from the surface and adjusts the spanwise expansion to close the same volume balance. Each preserved concentration bounds. Refinement from 0.2 to 0.1 µm changed the regional mean fluxes on the four baseline carriers by at most **1.98%**. The N32 check at 0.05 µm changed the 0.1 µm nose and wall-film values by another **0.72% and 0.33%**, respectively. Individual peaks between the two reporting regions depend on the reconstructed flow. [Saved controls](bubble_patches/reference/controls.json) · [Fluxes and oxygen balances](bubble_patches/reference/patches.json)

![Bubble sampling regions, flowing-film flux error, carrier-grid film thickness and two reconstructions of local oxygen uptake](reference/resolved_layers.png)

## What the flow-grid check established

The central liquid gap was 27.24, 23.30, 21.45 and 20.21 µm with 16, 24, 32 and 40 flow cells across the channel. Refining from 32 to 40 changed the gap by **5.8%** and the interfacial tangential speed at mid-body by **6.6%**. Both grids still had only two liquid centres across the central film. At a fixed 24-cell resolution, narrowing the diffuse phase interface from four to three cells reduced the gap by **9.1%** and increased the regional wall-film oxygen flux by **3.2%**. [Carrier geometry and velocity audit](carrier_audit/README.md)

The two regional fluxes support a laminar local proof of concept. Quantifying the wall film's contribution to a channel-scale $k_La$ requires velocities that resolve the liquid film and distinguish fluid motion from local interface motion, plus oxygen uptake over the full gas surface and the channel's bulk concentration history. The experimental comparison would use the paper's inlet/outlet definition. [Experimental evidence and measurement conditions](../../../literature/sources/yue2009/evidence.toml)

The next calculation tests the wall-film velocity on finer grids and directly tracks the moving interface over the oxygen exposure. [Moving-interface study](moving_film/README.md)
