# Running the stationary bubble on DTU

**Use 16 MPI ranks on one DTU node for the next longer bubble test.** On 14 December 2026 the 5 ms simulation took 4 min 36 s on DTU with MPI and about 10 min 27 s on the Mac with four OpenMP threads. The choice of computer made no meaningful difference to the artificial liquid motion. The bubble still failed the [test for decay to rest](REFINEMENT.md).

The [longer run](RELAXATION_50MS.md) reproduced every shared sample through step 1,440 and stopped at step 2,304 when the minimum density became negative.

## What we timed

Each run started from the same gravity-free sphere as `press_n48_w6_dt4` in the [refinement study](REFINEMENT.md). The periodic cube had 144³ cells, 48 cells per nominal diameter and a six-cell transition between air and water. OpenLB 1.9r0 advanced two D3Q19 lattices, with interface TRT for momentum and the well-balanced Cahn–Hilliard model for the phase field. The initial gas volume matched the sphere and the pressure included the capillary jump. The [case description](README.md#physical-and-numerical-inputs) gives the source of the 1.67 mm diameter and the assumed 37 °C properties.

| Machine and parallel mode | Workers | 144 steps, about 0.5 ms | 1,441 steps, about 5 ms | Full process for 1,441 steps |
| --- | ---: | ---: | ---: | ---: |
| Mac M3 Max, OpenMP | 4 | — | 628.25 s | 636.90 s |
| Mac M3 Max, OpenMP repeat | 4 | — | 625.66 s | 633.93 s |
| DTU, OpenMP | 4 | 117.91 s | — | — |
| DTU, OpenMP | 8 | 80.43 s | — | — |
| DTU, OpenMP | 16 | 62.98 s | 615.23 s | 630.46 s |
| DTU, MPI | 16 | 28.42 s | 276.43 s | 278.96 s |

The two step columns use OpenLB’s elapsed timer after initialization, including diagnostic reductions. The last column includes process startup, initialization and shutdown. Queue time and compilation are separate. The DTU jobs took 83 s for OpenMP and 82 s for MPI to prepare and build. The MPI job took 6 min 33 s including both simulation lengths and the build.

The Mac has 14 CPU cores and 36 GiB of memory. We used four threads to match the existing local case. DTU allocated 16 slots on one node per job. The nodes each had two 16-core Xeon Gold 6226R processors. Both platforms used GCC 15.2.0, `-O3 -march=native`, CPU_SISD and double precision. DTU used Open MPI 5.0.8. MPI ran 2.26–2.27 times as fast as the two Mac runs and 2.23 times as fast as DTU OpenMP for 1,441 steps. These ratios apply to this grid, diagnostic frequency and worker allocation. Each DTU configuration was timed once.

## Did parallel execution change the answer?

The Mac reproduced all 11 columns retained in the earlier refinement record at all 122 times. Across the full DTU and Mac runs, integrated gas volume agreed to the printed precision at every sample. The largest differences from the first Mac run were about 1 × 10⁻¹⁴ m/s in peak liquid speed, 1 × 10⁻¹¹ kg/m³ in minimum density and 3.4 × 10⁻¹¹ Pa in peak chemical potential. The last quantity starts close to zero. The regression test uses an absolute tolerance of 10⁻¹⁰ Pa for it.

The peak speed in water (φ > 0.99) was **1.55, 1.76, 1.69, 1.49 and 1.54 mm/s** in successive millisecond windows. Each window contains 24 samples taken every 12 steps. The final partial interval ends at step 1,441 and contributes to the overall comparisons. Gas volume varied by at most 0.268% from its initial value. The minimum density reached 1.1321 kg/m³ against an air input of 1.138 kg/m³. The last mean in the 912 central cells was 1.1404 kg/m³.

We also compared the three velocity components and φ at step 36 (about 0.125 ms). OpenLB’s `SuperVTMwriter3D` wrote only owned cells after the timer stopped. We read the Float32 VTI files at their physical origins and spacings and checked that each of the 2,985,984 cells appeared exactly once. Of the 203,352 cells on either side of internal MPI partition faces, 12,000 lay in the diffuse interface (0.01 < φ < 0.99). The outer periodic faces were excluded from this subset.

| Comparison with DTU at 16 ranks | Largest absolute φ difference | Largest velocity vector difference | Largest at internal faces |
| --- | ---: | ---: | ---: |
| DTU at 1 rank | 0 | 2.91 × 10⁻¹¹ m/s | 7.28 × 10⁻¹² m/s |
| Mac at 4 threads | 0 | 2.91 × 10⁻¹¹ m/s | 3.64 × 10⁻¹² m/s |

The velocity comparison uses the Euclidean norm of the vector difference. This early field check tests communication across partitions. The 5 ms evidence consists of sampled diagnostics. The next physical question is whether the [curved interface relaxes over a longer time](FLAT_INTERFACE.md#next-test). Drag, gas holdup and oxygen transfer remain unverified.

## Reproduction

Place the [pinned OpenLB release](https://zenodo.org/records/17899765/files/olb-1.9r0.tgz?download=1) beside the `dtu/` and `openlb/` directories in a fresh case folder at DTU. The [batch script](dtu/benchmark.lsf) checks the archive SHA-256 and uses stock OpenLB build targets on the allocated node. It writes the executable, build log, timings and case outputs under `runs/<job ID>/`. The [compiler configuration](dtu/config.mk) belongs to the case. Each job extracts a private build copy.

Submit from the case folder using [DTU’s LSF batch system](https://www.hpc.dtu.dk/?page_id=1416). The commands below request the same CPU model for all three jobs. The first runs the [OpenMP](https://www.hpc.dtu.dk/?page_id=1401) scaling series, the second runs the [MPI](https://www.hpc.dtu.dk/?page_id=1428) timings and the third compares one and 16 MPI ranks with field output.

```sh
resources='select[model==XeonGold6226R] span[hosts=1] rusage[mem=1GB]'
bsub -J olb-rest48 -R "$resources" < dtu/benchmark.lsf
bsub -J olb-rest48-mpi -R "$resources" < dtu/benchmark.lsf
bsub -J olb-check48-mpi -W 00:15 -R "$resources" < dtu/benchmark.lsf
```

On the Mac use the [external OpenMP build](REFINEMENT.md#reproduce-the-test) and run from a new output directory with the executable path in `app`.

```sh
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE "$app" \
  --RESOLUTION 48 --LATTICE_RELAXATION_TIME 0.506 \
  --RELAXATION_TIME_PF 0.59 --LATTICE_STAT_ITER_T 12 \
  --INTERFACE_WIDTH 6 --MAX_PHYS_T 0.005 \
  --MATCH_INITIAL_VOLUME 1 --INITIALIZE_CAPILLARY_PRESSURE 1
```

For the field check set `--MAX_PHYS_T 0.000125` and add `--VTK_ENABLED 1`. Use the final `phaseFieldBubble3d_iT0000036*.vti` files in `tmp/vtkData/data/`. The field option defaults to off.

The [run record](reference/dtu_benchmark.json) includes version hashes, timing definitions and field comparisons. The [compressed CSV](reference/dtu_benchmark.csv.gz) holds all diagnostic samples. Run `python -m pytest -q tests/mass_transfer/test_dtu_benchmark.py` from the repository root to check the archived results.

The timing runs used the application at `a3ab44e`. The field runs used the same equations with optional final VTK output. The first Mac timing wrapper failed to read memory statistics after OpenLB finished, so we repeated the entire run. A first attempt to select MPI via a shell variable started an OpenMP build and was stopped before simulation. The measured MPI job selected MPI explicitly in its submitted script. The current launcher selects the mode by LSF job name, as tested in the field job.
