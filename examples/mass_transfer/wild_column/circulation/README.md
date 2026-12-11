# Feed-driven circulation in Wild’s 60 mL water column

Starting from water at rest, the 3D OpenLB column retained **1.66% gas** at the reported air feed of **0.59 cm/s**. [Wild et al., Fig. 7](https://d-nb.info/127739668X/34) gives **2.69%**. The water circulated upward through the interior and downward near the wall. The simulated bubbles spent 0.243 s in the water. At the same feed, the observed holdup implies 0.397 s.

[Physical interpretation and checks](REPORT.md) · [Model assumptions](protocol.toml) · [Run list](suite.toml) · [Numerical results](reference/summary.json) · [Archived time series](reference/records.json.gz)

![Gas inventory from startup, radial circulation and sensitivity to bubble drag](reference/column.png)

The case predicts the resident gas inventory by counting each bubble from entry to exit. The primary drag comes from a [separate simulation of an isolated bubble](../free_rise/REPORT.md). Literature drag laws and additional wake mixing are independent sensitivities. No measured holdup or oxygen result enters the calculation.

## Reproduce the hydraulic checks

From the project root, the source-only check needs Python and NumPy.

```sh
source scripts/env.sh
PY=.venv/bin/python
MOD=examples.mass_transfer.wild_column.circulation
$PY -m $MOD.check
$PY -m pytest -q tests/mass_transfer/test_wild_circulation.py
```

To solve the flow again, use the project's pinned OpenLB 1.9r0 build and the local compiler named in [config.mk](openlb/config.mk).

```sh
$PY -m $MOD.study --suite main --workers 3
```

The main suite includes the liquid-grid study, independent releases, hydraulic controls, the long wake-mixing check and both extreme literature drag laws. For all additional runs, including native MRT, the size distribution and the runs stopped by numerical instability, use `--suite full`. Bubble-class diagnostics, sampled radial profiles, trajectories from the one-bubble control and solver logs stay in the ignored results directory. The regenerated archive is written to `results/mass_transfer/wild_column/circulation/verified`. The source tree and original OpenLB distribution are left intact.

A single case and its two independent control builds can also be launched separately.

```sh
$PY -m $MOD.run --build primary_long_n18
$PY -m $MOD.mrt
$PY -m $MOD.run primary_mrt_n18
$PY -m $MOD.sato
$PY -m $MOD.run primary_sato_extended_n18
```

## Read the archive

Each entry in the [compressed JSON](reference/records.json.gz) is a named native run. Its `identity` contains the full input, seed, particle-size weights and binary/source hashes. The `history` arrays share a time axis in seconds. Gas volumes are in m³. `inventory_time_m3s` integrates the resident gas volume over time. `exited_age_m3s` adds up each vented bubble’s volume times its lifetime, and `active_age_m3s` does the same for bubbles still present. Their sum equals the integrated inventory, including during startup.

The radial and height data in `rz_profile` give the bin centre as height divided by water depth and radius divided by column radius, followed by mean vertical speed (signed, m/s), mean outward radial speed (signed, m/s), and local gas fraction. They are azimuthal and time averages. The [circulation map](reference/circulation.png) plots these values directly. The [summary](reference/summary.json) identifies averaging windows, stability flags, incomplete runs, published comparisons and build provenance.
