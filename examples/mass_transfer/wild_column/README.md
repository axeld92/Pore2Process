# Oxygen transfer in the 60 mL column of Wild et al.

OpenLB predicted **0.049 and 0.062 s⁻¹** for air in deionized water at superficial gas velocities of 0.19 and 0.59 cm/s. Wild, Mast and Takors measured **0.043 and 0.101 s⁻¹**. The first estimate falls inside the published low-rate error bar. The model misses much of the increase with aeration. Using the high-rate size distribution raises the second prediction to **0.071 s⁻¹** when the measured mean diameter and holdup set the area.

[Results and assumptions](REPORT.md) · [Figure readings](../../../literature/sources/wild2023/evidence.toml) · [Model inputs](protocol.toml) · [Machine-readable results](reference/summary.json) · [Wild et al.](https://doi.org/10.1002/cite.202200165)

![Measured and predicted oxygen transfer at two aeration rates](reference/comparison.png)

The dark low-rate error bar is the bar printed in Fig. 8. Its statistical definition is unspecified. No separate high-rate water error bar is discernible. Green bars show 95% sampling intervals of the OpenLB calculation only. The orange point keeps the same measured area as the green high-rate point.

## Reproduction

From the project root with its standard OpenLB and Julia tools installed, run

```sh
source scripts/env.sh
.venv/bin/python -m examples.mass_transfer.wild_column.run
.venv/bin/python -m examples.mass_transfer.wild_column.check results/mass_transfer/wild_column/summary.json
.venv/bin/python -m examples.mass_transfer.wild_column.plot --summary results/mass_transfer/wild_column/summary.json
```

The runner verifies the stock OpenLB 1.9r0 archive, builds an external application, computes the liquid velocity and transports oxygen. The results directory holds velocity fields, trajectory counts for each independent sample and the combined comparison. The `--stage build`, `--stage fields` and `--stage native` options run those stages separately. The Julia solver uses only its standard libraries. A source-only checkout can check the archived numerical results with `.venv/bin/python -m examples.mass_transfer.wild_column.check`.

The measured figure coordinates and the histogram bar heights are included. To re-read the optional high-aeration histogram from the [open-access PDF](https://d-nb.info/127739668X/34), run `python -m examples.mass_transfer.wild_column.extract_histogram path/to/paper.pdf` in a Python environment with Pillow and pypdf. The simulation needs neither package nor the PDF.

The [freely rising bubble study](free_rise/REPORT.md) tests the high-aeration case with deforming bubbles and interacting wakes. It includes an independent balance of oxygen entering the liquid.

The [feed-driven circulation study](circulation/REPORT.md) holds out the high-rate gas holdup. Starting from gas-free water, the primary column simulation predicts 1.66% at 0.59 cm/s, compared with 2.69% in Wild’s Fig. 7.
