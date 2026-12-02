# Examples and scientific reports

Each `REPORT.md` explains the question or purpose, model assumptions, theory
and equations, recorded results, discussion and conclusions. The reports use
retained evidence; preparing them does not rerun the studies. A software or
numerical pass is distinguished from a successful literature prediction.

Use each `README.md` for setup and launch/check commands, from the project root.
The reports can be read individually; links explain how later examples use
specific earlier measurements or assumptions.

| Area | Scientific report | Purpose / finding | Run guide |
| --- | --- | --- | --- |
| Hydraulics | [Capillary network](hydraulics/capillary_network/REPORT.md) | Julia flow reference and Darcy upscaling | [Commands](hydraulics/capillary_network/README.md) |
| Hydraulics | [3D capillary](hydraulics/capillary_benchmark/REPORT.md) | Native measured-permeability verification; current TRT evidence | [Commands](hydraulics/capillary_benchmark/README.md) |
| Hydraulics | [Darcy and pump](hydraulics/darcy_pump/REPORT.md) | Pore-derived properties drive actual DWSIM work | [Commands](hydraulics/darcy_pump/README.md) |
| Hydraulics | [Tool checks](hydraulics/tool_checks/REPORT.md) | Independent native channel and pump compatibility | [Commands](hydraulics/tool_checks/README.md) |
| Hydraulics | [Salt dispersion in glass beads](hydraulics/berkowitz_homogeneous/REPORT.md) | Independent outlet-spreading predictions for two bead sizes at 0.3 mL/min | [Commands](hydraulics/berkowitz_homogeneous/README.md) |
| Hydraulics | [Salt sinking in a horizontal bed](hydraulics/berkowitz_buoyancy/REPORT.md) | Salt height and outlet width with and without density-driven flow through the same 4 mm beads | [Commands](hydraulics/berkowitz_buoyancy/README.md) |
| Filtration | [Layers in series](filtration/layered_support/REPORT.md) | Support benefit and fixed-layer dominance | [Commands](filtration/layered_support/README.md) |
| Filtration | [Literature calibration](filtration/calibration/REPORT.md) | Failed support closure; bounded matched-layer reference | [Commands](filtration/calibration/README.md) |
| Filtration | [Fixed-opening support](filtration/graded_support/REPORT.md) | Controlled interior geometry and common scale translation | [Commands](filtration/graded_support/README.md) |
| Filtration | [Once-through circuit](filtration/once_through/REPORT.md) | Recovery, feed duty and prescribed channel loss | [Commands](filtration/once_through/README.md) |
| Filtration | [Crossflow recycle](filtration/crossflow_recycle/REPORT.md) | Separate circulation energy and actual recycle balances | [Commands](filtration/crossflow_recycle/README.md) |
| Filtration | [Literature capacity](filtration/literature_benchmark/REPORT.md) | Critical-flux policies and unresolved source-flow basis | [Commands](filtration/literature_benchmark/README.md) |
| Filtration | [Explicit low-Re star](filtration/star_channel/REPORT.md) | Distributed hydraulics and illustrative COD balance | [Commands](filtration/star_channel/README.md) |
| Filtration | [Final operating map](filtration/operating_map/REPORT.md) | Higher-Re verification and conditional process selections | [Commands](filtration/operating_map/README.md) |
| Adsorption | [Synthetic bed](adsorption/REPORT.md) | Connected uptake/hydraulics/pump scenario | [Commands](adsorption/README.md) |
| Adsorption | [Date-stone LDF](adsorption/alhamed/REPORT.md) | Failed calibration and withheld-size column prediction | [Commands](adsorption/alhamed/README.md) |
| Adsorption | [Film and particle](adsorption/film_particle/REPORT.md) | Withheld batch loading passes; column transfer fails | [Commands](adsorption/film_particle/README.md) |
| Adsorption | [Column contact](adsorption/column_contact/REPORT.md) | Common mixing and inventory audit; column comparison fails | [Commands](adsorption/column_contact/README.md) |
| Adsorption | [Native packed-bed tracer](adsorption/packed_bed_tracer/REPORT.md) | One pore-informed contact coefficient predicts a longer segment while preserving flow and liquid inventory; bounded synthetic regime | [Commands](adsorption/packed_bed_tracer/README.md) |
| Adsorption | [Column transport and pump duties](adsorption/column_transport/REPORT.md) | Passing outlet controls; failed application preservation blocks adsorption; independent fixed-flow hydraulic process branch | [Commands](adsorption/column_transport/README.md) |
| Adsorption | [Engineering transport accuracy](adsorption/transport_accuracy/REPORT.md) | Uniform drift passes the new engineering screen; fronts and a periodic porous profile reveal larger transport errors | [Commands](adsorption/transport_accuracy/README.md) |
| Adsorption | [Transport resolution and root cause](adsorption/transport_root_cause/REPORT.md) | Simple controls converge; matched N96 reduces the largest bed error but still fails; checked stock wall alternative rejected | [Commands](adsorption/transport_root_cause/README.md) |
| Adsorption | [Bulk stretching and one curved wall](adsorption/transport_verification/REPORT.md) | Independent references show late wall-free stretching error and separate distortion of uniform tracer during circular-wall rotation | [Commands](adsorption/transport_verification/README.md) |
| Adsorption | [Stationary curved wall](adsorption/stationary_curved_wall/REPORT.md) | Zero wall velocity reduces uniform drift by 86%; independent radial comparison still rejects the varying tracer | [Commands](adsorption/stationary_curved_wall/README.md) |
| Adsorption | [Path-specific wall uptake](adsorption/wall_uptake/REPORT.md) | Perfect-sink film estimates from saved TRT flow, with failed two-period transfer and unfitted Figure 7 checks | [Commands](adsorption/wall_uptake/README.md) |
| Adsorption | [Wall exposure among survivors](adsorption/survivor_exposure/REPORT.md) | Frozen uptake model passes the two-cell holdout; both experimental breakthrough comparisons still fail | [Commands](adsorption/survivor_exposure/README.md) |
| Adsorption | [Fast-path bypass across eight cells](adsorption/repeated_geometry/REPORT.md) | Frozen tracer model passes; within-class reset slightly increases predicted wall-free passage at fixed exchange | [Commands](adsorption/repeated_geometry/README.md) |
| Adsorption | [Ordered and disordered packing](adsorption/disordered_packing/REPORT.md) | Stock TRT comparison at fixed carbon and Péclet numbers; disorder reduces fast bypass in the tested packing | [Commands](adsorption/disordered_packing/README.md) |
| Adsorption | [N96 disordered packing](adsorption/disordered_refinement/REPORT.md) | The direction of the geometry effect holds and the 2-point disordered grid screen remains unmet | [Commands](adsorption/disordered_refinement/README.md) |
| Adsorption | [N128 disordered packing](adsorption/disordered_n128/REPORT.md) | Both time-step checks pass. The 2-point grid screen still fails across the matched comparisons | [Commands](adsorption/disordered_n128/README.md) |
| Adsorption | [N160 disordered packing](adsorption/disordered_n160/REPORT.md) | Both particle-matched cases meet the 2-point grid limit against N128 at both time steps | [Commands](adsorption/disordered_n160/README.md) |
| Adsorption | [Two-section disordered exchange](adsorption/disordered_exchange/REPORT.md) | Frozen Julia wall predictions pass in three of four cases and inert variance exceeds its limit | [Commands](adsorption/disordered_exchange/README.md) |
| Adsorption | [Section-specific disordered exchange](adsorption/disordered_section_exchange/REPORT.md) | Independent probes of the saved N160 flow bring the 0.80 mm case within the variance limit. The 0.45 mm case still exceeds it around sections 4–5 | [Commands](adsorption/disordered_section_exchange/README.md) |
| Adsorption | [Within-path travel-time memory](adsorption/disordered_travel_memory/REPORT.md) | Both sizes pass the 10% variance limit at every held-out section for both tracer time steps | [Commands](adsorption/disordered_travel_memory/README.md) |
| Adsorption | [Memory model coupled to the phenol column](adsorption/disordered_memory_column/REPORT.md) | Conservative, fixed-carbon predictions for both sizes fail the unfitted Figure 7 comparison | [Commands](adsorption/disordered_memory_column/README.md) |
| Adsorption | [Mixing between repeats](adsorption/disordered_repeat_join/REPORT.md) | Path preservation improves the 0.45 mm early crossing and delays both midpoints by less than one minute | [Commands](adsorption/disordered_repeat_join/README.md) |
| Adsorption | [Figure 7 retained-phenol balance](adsorption/figure7_retention/REPORT.md) | Frozen predictions retain 226–266 mg more than the observed windows, with most of the excess accruing after the experimental midpoints | [Commands](adsorption/figure7_retention/README.md) |
| Adsorption | [Isolated versus slowly accessible carbon](adsorption/carbon_access/REPORT.md) | Some fixed-mass scenarios match the midpoints, and all miss the retained-mass comparison | [Commands](adsorption/carbon_access/README.md) |
| Adsorption | [Carbon access across bed heights and flow rates](adsorption/carbon_access_transfer/REPORT.md) | Two frozen scenarios transfer midpoint trends across six conditions. Early leakage and retained mass remain outside qualification | [Commands](adsorption/carbon_access_transfer/README.md) |
| Adsorption | [Early wall contact and film transfer](adsorption/disordered_early_bypass/REPORT.md) | Both wall-contact holdouts pass. The best possible allocation of the existing film conductance exceeds 5% escape at 62.5 mL/min | [Commands](adsorption/disordered_early_bypass/README.md) |
| Adsorption | [Film conductance from the saved TRT flow](adsorption/disordered_film_conductance/REPORT.md) | The high-flow result meets the conductance threshold when transferred by carbon area and misses it when transferred by liquid volume | [Commands](adsorption/disordered_film_conductance/README.md) |
| Adsorption | [Clean-wall transfer at 42.7% void fraction](adsorption/porosity_matched_film/REPORT.md) | Both scale-ups put high-flow clean-bed escape below 5% on both checked grids. Film conductance exceeds its grid-change limit | [Commands](adsorption/porosity_matched_film/README.md) |
| Adsorption | [25 cm reruns with porosity-matched film](adsorption/porosity_matched_column/REPORT.md) | Less initial leakage at both flows. The high-flow 5% crossing and retained mass still miss the published comparison across the N45–N60 range | [Commands](adsorption/porosity_matched_column/README.md) |
| Adsorption | [Phenol breakthrough hypotheses](adsorption/breakthrough_hypotheses/REPORT.md) | Fixed-carbon tests of radial flow, carbon loading histories, and batch-qualified equilibrium and kinetics | [Commands](adsorption/breakthrough_hypotheses/README.md) |
| Adsorption | [Figure 7 particle-size transfer](adsorption/figure7_equilibrium/REPORT.md) | Four frozen equilibrium cases miss first breakthrough. Clean-film limits and a fixed-mass pumping comparison quantify the remaining gap | [Commands](adsorption/figure7_equilibrium/README.md) |
| Biocatalysis | [Pentyl propanoate](biocatalysis/pentyl_propanoate/REPORT.md) | Batch-derived rates overpredict held-out conversion. The synthetic OpenLB TRT water bed underpredicts tracer spreading | [Commands](biocatalysis/pentyl_propanoate/README.md) |
| Biocatalysis | [Pentyl propanoate rate transfer](biocatalysis/pentyl_propanoate_transfer/REPORT.md) | Measured mixing has a small effect, an inferred exposure convention closely reproduces the published curves, and direct batch transfer remains high | [Commands](biocatalysis/pentyl_propanoate_transfer/README.md) |
| Biocatalysis | [Pentyl propanoate liquid and bead transport](biocatalysis/pentyl_propanoate_transport/REPORT.md) | Small concentration-readout shifts and a residual conversion gap with bead transport anchored to published estimates | [Commands](biocatalysis/pentyl_propanoate_transport/README.md) |
| Biocatalysis | [Pentyl propanoate film and water activity](biocatalysis/pentyl_propanoate_film_water/REPORT.md) | A small packed-bed film penalty and a substantial water-activity response in independent batch data | [Commands](biocatalysis/pentyl_propanoate_film_water/README.md) |
| Biocatalysis | [Pentyl propanoate matched-conversion water activity](biocatalysis/pentyl_propanoate_water_balance/REPORT.md) | Equal bulk activity at matched inventories, limited headspace water, and a conditional estimate of water buildup around a bead | [Commands](biocatalysis/pentyl_propanoate_water_balance/README.md) |
| Biocatalysis | [Pentyl propanoate catalyst conditioning](biocatalysis/pentyl_propanoate_conditioning/REPORT.md) | Independently sourced wetting, water storage and reuse; startup memory and fixed-mass rate sensitivities against all 20 held-out runs | [Commands](biocatalysis/pentyl_propanoate_conditioning/README.md) |
| Biocatalysis | [Pentyl propanoate catalyst-mass scaling](biocatalysis/pentyl_propanoate_loading/REPORT.md) | Whole-loading batch holdouts and unqualified high-solids extrapolations at the fixed 6 g reactor inventory | [Commands](biocatalysis/pentyl_propanoate_loading/README.md) |
| Biocatalysis | [Independent high-loading evidence](biocatalysis/pentyl_propanoate_loading_evidence/REPORT.md) | Additional equimolar pentyl series to 80.53 g/L; other esters support diminishing returns but common loading laws fail pentyl and reactor transfer | [Commands](biocatalysis/pentyl_propanoate_loading_evidence/README.md) |
| Biocatalysis | [Composition and catalyst activity](biocatalysis/pentyl_propanoate_composition/REPORT.md) | Complete 16-assay batch matrix; composition, acid damage, alcohol protection and residual activity tests fail predictive transfer to the fixed bed | [Commands](biocatalysis/pentyl_propanoate_composition/README.md) |
| Biocatalysis | [Equimolar packed-bed holdout](biocatalysis/pentyl_propanoate_equimolar/REPORT.md) | All 40 reactor observations compared at fixed mass; a published deactivation-sign ambiguity and distinct moderate-temperature overprediction and hot-batch transfer failures | [Commands](biocatalysis/pentyl_propanoate_equimolar/README.md) |
| Biocatalysis | [Spatial catalyst exposure over time](biocatalysis/pentyl_propanoate_history/REPORT.md) | 560 converged histories of the fixed 6 g bed, local reaction-zone migration and instability for hot acid-rich cases; protected alcohol-rich rates remain too high | [Commands](biocatalysis/pentyl_propanoate_history/README.md) |
| Biocatalysis | [Strniša microreactor tracer benchmark](biocatalysis/strnisa_tracer/REPORT.md) | Stock TRT and conservative Julia pass the short numerical screens and long mass recovery. Measured-blank subtraction reveals substantial missing dispersion; the frozen A delay models fail C. Reaction remains on hold | [Commands](biocatalysis/strnisa_tracer/README.md) |
| Biocatalysis | [Panjan measurement-loop audit](biocatalysis/panjan_tracer_audit/REPORT.md) | Likely repeated blank/R1 traces, a distinct R2 pulse with inconsistent mean versus liquid inventory, failed frozen-A reduced transfer and detector decay/calibration limits | [Commands](biocatalysis/panjan_tracer_audit/README.md) |
| Biocatalysis | [Bajić plumbing audit](biocatalysis/bajic_plumbing_audit/REPORT.md) | Reported tube diameter and nominal channel volumes; independent finite-tube dispersion calculation rejects ordinary line-length changes as a joint explanation of mean and tail | [Commands](biocatalysis/bajic_plumbing_audit/README.md) |
| Mass transfer | [Oxygen transfer around a Taylor bubble](mass_transfer/taylor_oxygen/LAYERS.md) | Verified flowing-film flux at physical diffusivity and conservative local oxygen uptake at the bubble nose and wall film on four OpenLB flow grids | [Commands](mass_transfer/taylor_oxygen/README.md) |

Filtration hydraulics is closed for now. Phenol adsorption is paused pending a
published dataset with enough detail to check breakthrough independently.
Earlier BGK numbers and later TRT results retain separate identities.
The reports give their own experimental and operating-range limits.

Shared numerical models remain in `julia/`; shared Python runtime and interface
code remains in `src/pore2process_demo/`. Existing run folders, literature
extractions and tool installations retain their locations. See the
[layout guide](../docs/architecture/project_layout.md) and
[ordered native/process reproduction](../docs/guides/reproduction.md).

## Metadata and future examples

Every listed case has `example.toml` with its actual entry points, prerequisites,
protocol/reference files and separate validation status. Use the
[contribution guide](../docs/guides/adding_examples.md) and
[template](../templates/example/README.md) for new cases. Shared documentation is
indexed in [docs/](../docs/README.md). `scripts/check_repository.py` validates the
catalogue without executing the listed simulations.
