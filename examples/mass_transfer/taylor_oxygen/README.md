# Oxygen transfer around a Taylor bubble

In 96 passages with the bubble and flow evolving, **$k_La$ was still falling**. It averaged **1.51, 1.35 and 1.20 s⁻¹** per total channel volume over passages 25–48, 49–72 and 73–96. The initially oxygen-free liquid reached 65.8% saturation. Correcting the distance to the square walls held the native gas-volume change below $2.84\times10^{-8}$% over all 96 passages. The model computed the flux everywhere on the bubble from three-dimensional advection and diffusion. [Gas-volume correction, uptake history and final 3D oxygen field](conserved_passages/README.md)

Solving three-dimensional oxygen transport through one complete bubble-and-slug passage gives **2.97 s⁻¹ per total channel volume** over 5.73 ms. The same method gives **6.04 s⁻¹** in the original 0.10–0.20 ms window. The nose flux emerges from the solution, and 54% of the absorbed oxygen reaches the liquid slug by passage end. [Whole-passage results, mixing profile and downloadable 3D field](passage/README.md)

In the earlier consecutive-passage study, the same liquid kept its oxygen. With the bubble and flow evolving, the coefficient fell to **1.78 ± 0.06 s⁻¹ over passages 9–10**, while the native gas volume grew by 11.26%. In a separate 96-passage extension with a steadily translating flow, the rate reached **1.40 ± 0.03 s⁻¹** over the final 24 passages. The slug centre and surrounding liquid then reached 62% and 64% saturation. [Earlier passage rates, mixing and flow assumptions](repeated_passages/README.md)

This standalone example starts with a liquid film with a known analytical solution and a three-dimensional bubble in a periodic square channel. A follow-on study resolves the oxygen layer at physical diffusivity in a flowing film and along the nose and wall-film side of the frozen bubble. [Original unit-cell results](REPORT.md) · [Resolved-layer results and figure](LAYERS.md)

The moving-interface study follows the bubble through a 0.20 ms absorption interval. It compares the original flow grid with two finer grids and measures liquid velocity relative to the moving gas surface. [Moving-interface results and reproduction](moving_film/README.md)

Integrating over both caps, the four wall films and the four corner-facing surfaces gives a short-exposure $k_La$ of about 6 s⁻¹ per total channel volume. The calculation uses 1.9 mm/s for the nose and computes the flux elsewhere from the three-dimensional OpenLB flow and liquid oxygen layers. [Whole-bubble uptake, regional shares and volume conventions](whole_bubble/README.md)

## Reproduce the flowing film and local bubble transfer

Use the native toolchain described below for the new OpenLB film. The local bubble transport runs directly from compact, tracked OpenLB velocity and geometry profiles. From the repository root, run

```sh
source scripts/env.sh
uv run python -m examples.mass_transfer.taylor_oxygen.flowing_film.run build
uv run python -m examples.mass_transfer.taylor_oxygen.flowing_film.run run
uv run python -m examples.mass_transfer.taylor_oxygen.carrier_audit.check
uv run python -m examples.mass_transfer.taylor_oxygen.bubble_patches.study controls
uv run python -m examples.mass_transfer.taylor_oxygen.bubble_patches.study bubble
```

Each calculation prints its new output directory. The two commands below check tracked results by default. Pass the fresh film `summary.json` to the first command, or pass `--controls` and `--patches` with the fresh summary paths to the second.

```sh
uv run python -m examples.mass_transfer.taylor_oxygen.flowing_film.check
uv run python -m examples.mass_transfer.taylor_oxygen.bubble_patches.check
```

The detailed run guides cover the native film, regenerating the frozen carriers and their meridional profiles, and testing local oxygen transfer. The figure can be regenerated with `python -m examples.mass_transfer.taylor_oxygen.plot_layers output.png`. [Flowing film](flowing_film/README.md) · [Carrier refinement](carrier_audit/README.md) · [Bubble oxygen](bubble_patches/README.md)

## Reproduce the original film and unit cell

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
