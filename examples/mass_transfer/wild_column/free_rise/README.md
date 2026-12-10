# Freely rising air bubbles in the Wild water column

This follow-up asks how bubble motion and wakes affect oxygen uptake at the higher of the two [Wild column conditions](../README.md). It uses the reported bubble size and gas holdup. Relative speed, shape and oxygen flux evolve from the governing equations. The calculation follows three possible arrangements of a pair of bubbles in a periodic liquid volume for 52 ms.

[Results and limitations](REPORT.md) · [Physical assumptions](protocol.toml) · [Recompute the checks](check.py) · [Machine-readable comparison](reference/summary.json) · [Duineveld single-bubble evidence](../../../../literature/sources/duineveld1995/evidence.toml)

The external OpenLB free-surface pilot failed its still-water check. The flow results use Basilisk instead. The oxygen calculation uses native OpenLB particle storage and dynamics with a case-specific Brownian transport operator. Neither the flow nor oxygen calculation reads Wild’s measured oxygen transfer coefficient.

## Reproduction

The repository's OpenLB toolchain and a C99 compiler are required. The flow runner fetches the pinned Basilisk archive unless it is already cached under `.local/wild_column/free_rise`. The original OpenLB installation remains unchanged. On the reference macOS machine the OpenMP compiler is Homebrew GCC 15. Run these commands from the repository root.

```sh
source scripts/env.sh
PY=.venv/bin/python
MOD=examples.mass_transfer.wild_column.free_rise
$PY -m $MOD.native --build flow still buoy physical soft still_fine buoy_fine
$PY -m $MOD.native --build oxygen
$PY -m $MOD.run --build axi_small_{9,10,11} axi_room_{9,10,11} axi_wild_{9,10,11} --workers 2
$PY -m $MOD.run v_{side,inline,stagger}_{5,6} v_{dense,dilute,mixed}_6 v_rest_5 --threads 3
$PY -m $MOD.sized
$PY -m $MOD.run v_{side,inline,stagger}_n80 --threads 4
$PY -m $MOD.study main v_{side,inline,stagger}_{6,n80}
$PY -m $MOD.study sensitivity v_{side,stagger}_{6,n80}
$PY -m $MOD.study precision v_{side,stagger,inline}_n80
$PY -m $MOD.study short v_{side,inline,stagger}_5 v_{dense,dilute}_6
$PY -m $MOD.study controls control_static_matched control_translation_matched control_rotation_matched
$PY -m $MOD.mixed
$PY -m $MOD.widths v_{side,stagger}_6
$PY -m $MOD.charts v_{side,inline,stagger}_6
$PY -m $MOD.oxygen v_{side,inline,stagger}_6 --set budget
$PY -m $MOD.results
$PY -m $MOD.check results/mass_transfer/wild_column/free_rise/verified
$PY -m $MOD.plot results/mass_transfer/wild_column/free_rise/verified
```

Both oxygen estimates can also be checked from a source-only checkout with `.venv/bin/python -m examples.mass_transfer.wild_column.free_rise.check`. The compressed [particle counts](reference/counts.json.gz) contain each independent sample, launch settings, gas hits and area-weighted flux totals. Large velocity fields are regenerated locally.
