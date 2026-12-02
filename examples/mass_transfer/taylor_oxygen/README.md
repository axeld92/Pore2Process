# Oxygen transfer around a Taylor bubble

This standalone example runs two calculations. A liquid film with a known analytical solution tests the oxygen flux. A three-dimensional bubble in a periodic square channel tests how momentum, interfacial geometry and dissolved-oxygen transport determine a unit-cell transfer coefficient. The scientific report includes the failed oxygen-scale Péclet-number test. [Results and assumptions](REPORT.md)

## Reproduce the calculations

Run these commands from the repository root on the supported Apple Silicon toolchain. The external builder uses Homebrew GCC 15, tinyxml2, zlib and the pinned OpenLB 1.9r0 distribution. The face projection uses Julia standard libraries. It picks the executable in `.local/julia_runtime.json` when available and otherwise looks for `julia` on PATH. The repository setup guide covers the Julia and native tool installations. [Environment guide](../../../docs/guides/setup.md) · [Native tool setup](../../hydraulics/tool_checks/README.md)

```sh
source scripts/env.sh
uv sync --locked
uv run python -m examples.mass_transfer.taylor_oxygen.run build
uv run python -m examples.mass_transfer.taylor_oxygen.run all
```

The run prints its unique directory under `results/mass_transfer/taylor_oxygen/runs/`. Set `run_dir` to that path to audit the complete run and regenerate its figure.

```sh
uv run python -m examples.mass_transfer.taylor_oxygen.check "$run_dir/summary.json"
uv run python -m examples.mass_transfer.taylor_oxygen.plot "$run_dir" "$run_dir/verification.png"
```

Use `run film` for the planar calculation alone or `run bubble` for the 3D matrix. A normal `run all` evolves each carrier from rest. Build products go under `.local/taylor_oxygen/projected/build/`. The external builder checks the installed vendor sources against the pinned archive before and after compilation.

## Inspect the published run

The tracked summary can be checked without a native build, Julia or solver execution.

```sh
uv run python -m examples.mass_transfer.taylor_oxygen.check
```

The checker verifies the complete run matrix, hashes, analytical flux convergence, uniform saturation, conservation, bubble-speed stationarity, baseline concentration bounds and rate sensitivity. It also reports bounds for the half-time-step and high-Péclet controls. A successful audit of the retained run reports `false` for both controls, with their observed minima and maxima. [Protocol](protocol.toml) · [Retained summary](reference/summary.json) · [Figure](reference/verification.png)

| Run output | Contents |
| --- | --- |
| `film_*/oxygen.csv` | Liquid inventory, interfacial oxygen supply and concentration bounds at both contact times |
| `bubble_*/hydro.csv`, `hydro.bin` | Carrier history and terminal field with liquid fraction and three velocity components, ordered by axial coordinate, then the two transverse coordinates |
| `bubble_*/projection.log`, `balanced.f64` | Projection residuals and shared-face flows in the bubble frame |
| `bubble_*/*/oxygen.csv`, `section.bin` | Liquid inventory, wall packets, measured gas supply and bounds, plus the final midplane field with gas cells masked |
| `summary.json` | Source and binary hashes, run IDs, numerical settings, analytical checks and transfer coefficients |

The published oxygen calculations used carrier fields from run `20261202T133209Z-3d5cfe04`. Their raw field and history hashes are recorded for each case in run `20261202T134926Z-5f190bcd`. To rerun the scalar solves against saved carrier files, pass the original full carrier directory to `run all --carrier-run`.
