# Can OpenLB predict oxygen uptake around a Taylor bubble?

With gas conserved and the flow evolving, the total-volume $k_La$ fell from **1.509 ± 0.023 s⁻¹** over passages 25–48 to **1.346 ± 0.024** over passages 49–72 and **1.202 ± 0.022 s⁻¹** over passages 73–96. It declined by 20.3% between the first and last of those blocks, with a simultaneous 95% interval of 18.1–22.6%. That decline exceeds the 10% settling threshold. After 0.572 s, the liquid was 65.8% saturated and the slug centre was 4.9 percentage points below the surrounding slug liquid. The 96-passage result is for a fully wetted, 24-cell-wide reduced-property flow. The finer flow grid was checked through six passages. [Wall correction, oxygen histories and final 3D field](conserved_passages/README.md)

The full liquid-volume oxygen calculation gives **2.97 ± 0.05 s⁻¹** per total channel volume through a 5.73 ms passage and **6.04 ± 0.06 s⁻¹** over the original 0.10–0.20 ms exposure. The model uses a saturated bubble surface and computes oxygen transfer into the films and the recirculating liquid slug. These values describe the reduced-property flow in this computational case. [Whole-passage calculation, verification and limitations](passage/README.md)

In the earlier evolving calculation, keeping oxygen in the same liquid gave **1.78 ± 0.06 s⁻¹ over passages 9–10**, while the native gas volume grew by 11.26%. In the extended 48-cell calculation, the bubble shape and liquid velocity were held fixed in the moving frame after 6.0 ms. The last three 24-passage averages were **1.57, 1.48 and 1.40 s⁻¹**. At passage 96 the slug centre and surrounding liquid had similar mean oxygen concentrations. [Earlier passages and independent liquid inventories](repeated_passages/README.md)

The phase-wall population budget traced the earlier gas gain to the numerical wall intersection. Supplying the exact distance to each of the four flat walls kept the native gas inventory within $2.84\times10^{-8}$% of the initial exposure value over 96 passages. The volume enclosed by the half-phase surface increased by 0.73% over that time. [Wall-population replay and matched ten-passage control](conserved_passages/reference/leak_replay.json) · [96-passage records](conserved_passages/reference/summary.json)

The original uniform-grid OpenLB study reproduced the analytical oxygen flux through a liquid film and gave mesh-consistent, dimensionless transfer rates around one laminar bubble at reduced Péclet number. At a Péclet number representative of oxygen in water, that uniform-grid scalar calculation produced negative liquid concentrations. The passage study uses OpenLB particle transport to resolve oxygen absorption at physical diffusivity throughout the liquid.

The follow-on study tests interfacial resolution at physical oxygen diffusivity in a flowing film and on the nose and wall-film side of the frozen bubble. [Resolved-layer calculations](LAYERS.md)

## Experimental reference

Yue et al. measured oxygen absorption from air into nitrogen-stripped water in a 400 µm square PMMA channel at 24–26 °C. Reading the horizontal positions of the markers in Fig. 12 gives a measured range of approximately **3.1–7.8 s⁻¹**. The figure does not identify the flow condition of each observation. Figure 6 identifies one film image at superficial gas and liquid velocities of 0.65 and 0.36 m/s, respectively. Assigning a transfer measurement to that image would require information the paper does not supply. The reported 10.8% describes the scatter of the authors’ fitted correlation. [Yue et al. (2009)](https://doi.org/10.1016/j.ces.2009.05.026) · [Original Fig. 12](https://ars.els-cdn.com/content/image/1-s2.0-S0009250909003388-gr12.jpg) · [Extraction and units](../../../literature/sources/yue2009/evidence.toml)

## Verification against diffusion through a film

The liquid begins oxygen-free. Its gas-facing surface is held at saturation and its opposite wall is impermeable. We use $D=2.0\times10^{-9}$ m²/s, a published numerical property for dissolved oxygen. The 8 µm thickness follows the ratio adopted by Yue et al. and carries no independent measurement in this channel. An assumed 0.4 mm contact length and bubble speeds of 1 and 0.5 m/s give exposure times of 0.40 and 0.80 ms. [Yue et al., section 3.1](https://doi.org/10.1016/j.ces.2009.05.026) · [Weiner et al. (2019)](https://doi.org/10.1016/j.cesx.2019.100007)

For film thickness $\delta$, the analytical mean saturation fraction is $1-\sum_{m=0}^\infty 2\exp(-\lambda_m^2Dt/\delta^2)/\lambda_m^2$, with $\lambda_m=(m+1/2)\pi$. The change in this mean times $\delta/\Delta t$ gives the interval flux per initial concentration difference. Independently counting the oxygen crossing the OpenLB boundary yields **1.045191 mm/s**, against **1.045116 mm/s** analytically on the finest mesh.

| Cells across 8 µm | 16 | 32 | 64 | 128 |
| --- | ---: | ---: | ---: | ---: |
| Relative flux error | 0.471% | 0.115% | 0.0287% | 0.00718% |

The 4 and 12 µm thickness checks at 64 cells gave flux errors of 0.0072% and 0.065% against their respective analytical solutions. The film verifies the local flux calculation. A reactor-scale volumetric rate also depends on interfacial area and the transport of oxygen from the film into the liquid slug.

## Oxygen uptake in the 3D unit cell

A rounded gas slug of initial length $1.8H$ and radius $0.42H$ moves in a periodic square duct of width $H$ and length $4H$. OpenLB advances TRT momentum and a conservative Allen–Cahn phase field. The scenarios use reference $Re=8$, $Ca=0.08$, a gas-to-liquid density ratio of 0.2, equal kinematic viscosities and a fully liquid phase value at the walls. The original case stored a nominal 60° on the wall cells. A later audit found that the 3D wall routine read its default parameter there. [Measured wall condition](conserved_passages/reference/wetting.json) A constant axial acceleration drives the flow. The bubble speed $U_b$ comes from its centroid history. Its speed changed by less than 1% between the last two sampling windows, and its integrated gas volume drifted by at most 0.29%.

Oxygen evolves on the final bubble shape with the liquid velocity expressed in the bubble’s frame. The gas is an undepleted reservoir with fixed interfacial saturation. The liquid obeys the passive advection–diffusion equation, so the computed concentration gradient determines the flux without prescribing $k_La$. Projected liquid face velocities conserve volume and axial throughput. Limited face advection carries the oxygen, while stock OpenLB D3Q7 TRT diffusion and an interpolated concentration boundary supply the molecular flux. The alternative cell-centred velocity coupling gave a spurious 7.2% overshoot in a saturated 24-cell control. The projected fields preserved saturation within $8\times10^{-14}$. The gas flux, liquid inventory and oxygen packets awaiting reflection at solid walls balanced within $5\times10^{-15}$ of liquid capacity.

Let $a$ be the area of the phase-field mid-surface per total cell volume, $\epsilon_L$ the liquid volume fraction, $\bar c$ the mean liquid saturation fraction and $t^*=tU_0/H$. We report the apparent uptake coefficient over $t^*=0.125$ to $0.25$,

$$
K=\frac{(k_La)H}{U_0}=\frac{\epsilon_L}{t_2^*-t_1^*}\ln\!\left(\frac{1-\bar c_1}{1-\bar c_2}\right),
\qquad Sh_H=\frac{K\,Pe}{aH}.
$$

| Axial acceleration | $K$, 16 cells | $K$, 24 cells | $K$, 32 cells | $U_b/U_0$, 32 cells | $aH$, 32 cells | $Sh_H$, 32 cells |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Baseline | 0.23154 | 0.21055 | 0.20989 | 0.575 | 1.134 | 11.85 |
| 1.5 × baseline | 0.23077 | 0.22632 | 0.22226 | 0.878 | 1.152 | 12.35 |

At $Pe=64$, refining from 24 to 32 cells changed $K$ by 0.31% and 1.82% at the two accelerations. The baseline concentration stayed within the physical interval on all three meshes. At 24 cells and baseline drive, narrowing the phase-field interface from four to three cells changed $K$ by 3.68%. Halving the scalar time step changed $K$ by 2.62% and produced a small local undershoot ($c_{\min}=-0.00114$). These sensitivities limit what the 5.9% difference between drives can establish about a flow-rate dependence.

![Bubble-frame oxygen field, film flux convergence, and unit-cell transfer under grid refinement](reference/verification.png)

## What limits a physical prediction

For $H=400$ µm and $U_0=0.5$ m/s, the oxygen diffusivity gives $Pe=100{,}000$. Using that Péclet number on the same reduced-property carrier gave normalized concentrations as low as **−0.287** on the finest grid. At $t^*=0.25$, the diffusion length $\sqrt{Dt}$ is about 0.63 µm, compared with 12.5 µm between grid points. The negative concentrations invalidate the physical-scale transfer estimate.

The follow-on locally refined calculations recover the flowing-film flux at physical diffusivity and maintain bounded concentrations at the bubble nose and wall film. A quantitative comparison with Yue et al.’s inlet/outlet measurement still requires suitable air–water hydrodynamics and channel-scale uptake. [Resolved-layer results](LAYERS.md) · [Original numerical record](reference/summary.json)

A subsequent calculation follows the physical-diffusivity oxygen layers on the full moving three-dimensional gas surface, including the corners and the rear cap. With the prescribed nose flux of 1.9 mm/s, the apparent $k_La$ is about 6 s⁻¹ per total channel volume over 0.10–0.20 ms. [Whole-bubble calculation and verification](whole_bubble/README.md)
