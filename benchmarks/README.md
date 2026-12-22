# Benchmarks

Reproducible micro- and macro-benchmarks for `pykmclib`, plus bit-for-bit
trajectory and MSD equivalence checks against the pristine upstream mirror
(`pykmclib._core`).

Run from the repository root:

```bash
uv run python benchmarks/bench_kmc.py
```

## Measured results (Apple Silicon, Python 3.12, `v0.1.0`)

| Benchmark | Pre-optimization | `v0.1.0` | Speedup | Notes |
| :--- | ---: | ---: | ---: | :--- |
| Langmuir 20×20 bare loop (200,000 steps) | 0.846 s (236.5 ksteps/s) | **0.694 s** (288.4 ksteps/s) | **1.22×** | C++ `runSteps` chunked stepping; bit-identical to `_core` |
| Langmuir + `TimeAveragedComposition` (200,000 steps) | 1.578 s (126.8 ksteps/s) | **1.147 s** (174.4 ksteps/s) | **1.38×** | `_StdVector` fast path + cached `_cpp_config` + list accumulation |
| 1D diffusion + `OnTheFlyMSD` (200,000 steps) | 0.691 s (289.4 ksteps/s) | **0.510 s** (392.1 ksteps/s) | **1.35×** | C++ `runStepsWithMSD` fused stepping; bit-identical MSD & `stdDev` |
| `config.types()` on 40×40 (2,000 calls) | 0.241 s (120.5 µs/call) | **0.023 s** (11.4 µs/call) | **10.5×** | C++ `siteTypes()` single-pass flat list |
| `config.type_indices()` on 40×40 (2,000 calls) | 0.241 s (vs `types()`) | **0.010 s** (5.0 µs/call) | **24.1×** | Contiguous `int32` NumPy array from C++ `siteTypeIndices()` |
| Uncached Python rate callback 40×40 (20,000 steps) | 0.565 s (35.4 ksteps/s) | **0.483 s** (41.4 ksteps/s) | **1.17×** | Zero-boxing `(N, 3)` `float64` `ndarray` via `std::memcpy` |
| Large 30³ (27,000 sites) lattice + backend setup | 0.111 s (110.7 ms) | **0.042 s** (41.7 ms) | **2.65×** | C++ NumPy `Configuration` constructor + zero-`deepcopy` `_StdVector` |

## MPI Scaling Benchmarks (`v0.2.0`, 1 vs 2 vs 4 cores)

Run from the repository root (requires `mpi4py` and `mpirun`/`mpiexec`):

```bash
uv run --no-sync python benchmarks/bench_mpi.py --repeats 3
```

Measured on Apple M2 (4 Performance + 4 Efficiency cores, macOS arm64, Python
3.12, Open MPI 5.0.11 + `mpi4py` 4.1.2, default `KMC_MPI_BACKEND=bridge`):

| Workload | 1 core (serial) | 2 cores (speedup) | 4 cores (speedup) | Consistency |
| :--- | ---: | ---: | ---: | :--- |
| Single-traj 3D 2+3-body cluster rate (`10×10×10`, `cutoff=2.2`, 40 steps) | 0.986 s | 0.522 s (**1.89×**, 94%) | 0.454 s (**2.17×**, 54%) | bit-for-bit identical |
| Single-traj 2D 2+3-body cluster rate (`20×20`, `cutoff=3.5`, 80 steps) | 0.834 s | 0.459 s (**1.81×**, 91%) | 0.364 s (**2.29×**, 57%) | bit-for-bit identical |
| Single-traj fixed-rate Langmuir (`20×20`, 20,000 steps) | 0.070 s | 0.116 s (**0.61×**, 30%) | 0.231 s (**0.30×**, 8%) | bit-for-bit identical |
| Multi-replica 2D Ising sweep (8 replicas × 12,000 steps, `PYKMCLIB_MPI=0`) | 2.132 s | 1.085 s (**1.97×**, 98%) | 0.665 s (**3.21×**, 80%) | bit-for-bit identical |

Notes:

- Every single-trajectory and multi-replica run is verified to produce the exact
  same simulation clock and final lattice SHA-256 digest across 1, 2, and 4
  cores.
- Apple M2 has 4 Performance cores and 4 Efficiency cores shared with the host
  OS; running 4 CPU-bound ranks puts at least one rank onto an Efficiency core,
  so per-step `MPI_Allreduce` barriers wait for the slowest rank. Dedicated
  homogeneous Linux HPC nodes achieve higher 4-core parallel efficiency.
