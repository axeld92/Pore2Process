# Native moving-carrier observations

The recorded bubble is driven from rest in the same square, periodic duct as the frozen calculation. The hydrodynamic source retains the 1.9r0 OpenLB TRT momentum, conservative phase field, coupling parameters, forcing and wall conditions. The build creates an external copy of the hash-checked [carrier](../../openlb/carrier.h) with three observation hooks. The hooks register times, include them in the native history and write central slices after the original collision, streaming and phase–momentum coupling. The native core and case use GCC OpenMP on the CPU SISD platform.

## Reproduction

The retained build compared 2,070 original OpenLB files with the pinned distribution. In a 48-step trial at 64 cells across the channel, one, four and eight threads took 24.9, 8.2 and 5.7 seconds, respectively, including initialization and disk output. The three trials produced identical slice and history hashes. The four raw lab-frame planes at dimensionless time two matched the earlier 40-cell carrier byte for byte in every phase fraction and velocity component. [Build record](reference/build.json) · [Parallel benchmark](reference/openmp_benchmark.json) · [Frozen comparison](reference/series_n40.json)

Each trajectory produced eleven native observations. The last column compares the gas-centroid speeds fitted over dimensionless intervals 1.75–1.95 and 1.95–2.15. Runtimes include native initialization and output on a machine shared by the cases.

| Cells across duct | Threads | Final step | Elapsed (min) | Max. gas-volume drift | Late $U_b/U_0$ | Speed change |
|---:|---:|---:|---:|---:|---:|---:|
| [40](reference/series_n40.json) | 5 | 9,583 | 4.7 | 0.1791% | 0.57297 | −0.58% |
| [64](reference/series_n64.json) | 8 | 24,533 | 36.7 | 0.0750% | 0.57785 | −0.78% |
| [88](reference/series_n88.json) | 8 | 46,383 | 116.8 | 0.0279% | 0.58193 | −0.83% |

Run from the repository root on the supported Apple Silicon toolchain. To check the compact record, run `uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.native.check_series`. Each native execution below starts a fresh trajectory and prints its independent run directory.

```sh
source scripts/env.sh
uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.carrier build
uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.carrier run --n 40 --threads 5
uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.carrier run --n 64 --threads 8
uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.carrier run --n 88 --threads 8
uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.native.check_series "$run_dir"
```

Use `--output` on a native run to select a fresh directory. The build checks the original OpenLB distribution against the pinned archive before and after compilation. Only the project-local build and ignored run directories receive native outputs. The N40 continuity audit verifies the original four symmetry planes against their [retained checksum](reference/frozen_slice_n40.json). When the full frozen field is available, the audit also computes pointwise and RMS differences. An independently regenerated N40 frozen carrier can be supplied through `--frozen-path`.

For the separate terminal phase-width control, build the [original Taylor-bubble executable](../../README.md) and run `uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.native.width_control`. It runs from rest on the 40-cell grid with a diffuse-interface width of 2.5 cells to match the 25 µm nominal width of the baseline 64-cell grid. Its output includes the terminal 3D field, a six-centre mid-body wall profile and wall-region shear. Passing a previously completed control directory to `--raw-directory` repeats the measurements without a new carrier run.

## File contract

The dimensionless carrier times range from 1.84375 to 2.15625 in increments of 0.03125, rounded to native lattice steps. With the scenario width of 400 µm and reference speed of 0.5 m/s, the central eight intervals span 0.20 ms. The first and last frames bracket that period. `command.json` stores the requested steps and scale. `series.json` records every actual time, centroid, frame checksum, native version fingerprint and elapsed wall time.

Each `slice_<step>.bin` is a C-ordered little-endian float64 array of shape `(4N,N,4,4)`. The first index is axial, and the second runs along a transverse channel diameter. Original longitudinal lattice index $i$ denotes $x/H=i/N$. Transverse index $j$ denotes $y/H=(j+0.5)/N-0.5$. The four z planes have $z/H=(-1.5,-0.5,0.5,1.5)/N$. The last index is liquid fraction followed by the three absolute velocity components in lattice units. The reference lattice speed equals $0.36/N$. The Fourier-based gas centre in `hydro.csv` is periodic and expressed in axial lattice nodes. Subtract the unwrapped instantaneous centre and its differentiated speed to form bubble-frame coordinates and velocities. The time series contains the raw quantities needed to evaluate that transformation.

## Spanwise motion at the meridian

The two inner planes measure the spanwise velocity at the geometric centre by averaging their signed laboratory velocities. Their phase difference gives the centred spanwise derivative of the liquid fraction. The outer pair provides an independent fourth-order derivative. At the lower front meridian, let $b=\partial_z\phi/|\nabla_{xy}\phi|$. The spanwise component of the three-dimensional unit normal is $n_z=b/\sqrt{1+b^2}$. The omitted normal-velocity contribution is $u_z n_z$. In an oxygen equation written using the in-plane normal coordinate, the corresponding advection term is $b u_z$. The ratio of true to projected surface area is $\sqrt{1+b^2}$ locally. These quantities are evaluated at the same 257 arclength fractions as the oxygen calculation. The reference contour uses $\phi=0.5$. Velocity samples use native liquid donors and the stationary wall, matching the local oxygen calculation. The regional time averages clip to both exact exposure endpoints.

Run `uv run python -m examples.mass_transfer.taylor_oxygen.moving_film.native.reflection "$run_dir" --summary "$run_dir/reflection.json" --stations "$run_dir/reflection.npz"` to reconstruct the regional statistics and signed liquid-side profiles from 0 to 12 µm. The regional records also give the positions of the largest reflection differences anywhere on the native central planes. [N40 reflection](reference/reflection_n40.json) · [N64 reflection](reference/reflection_n64.json) · [N88 reflection](reference/reflection_n88.json)

The largest N64 and N88 phase reflection differences occur behind the gas centroid at $x/H=-1.63$ and $-1.88$, respectively. In the N88 lower nose, the maximum tilt during exposure is 0.00503° and the maximum spanwise contribution to normal advection over the 12 µm ribbon is $2.34 × 10^{-9}$ m/s. The corresponding lower wall-film values are 0.00170° and $1.60 × 10^{-10}$ m/s. The 40- and 64-cell values are smaller in both regions.

The matched-width control places the N40 gas inventory at an initial fraction of 0.212230, close to the N64 baseline value of 0.212228. At the same N40 spacing, reducing the diffuse width from 40 to 25 µm changes the midpoint gap from 20.205 to 19.496 µm. At flow age two, the mean quadratic wall shear over $x/H=0.1$–$0.3$ changes from 3369 to 3811 s⁻¹. Holding the nominal width at 25 µm while refining from 40 to 64 cells changes the central gap from 19.496 to 19.015 µm, and the same regional shear from 3811 to 4063 s⁻¹. The control retains the six lower-wall native values and both shear stencils. [Matched-width record](reference/width_n40_w2p5.json)
