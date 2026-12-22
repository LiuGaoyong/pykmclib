# Benchmarks

Reproducible micro- and macro-benchmarks for `pykmclib`, plus bit-for-bit
trajectory and MSD equivalence checks against the pristine upstream mirror
(`pykmclib._core`).

Run from the repository root:

```bash
uv run python benchmarks/bench_kmc.py
```

## Measured results (Apple Silicon, Python 3.12)

| Benchmark | Pre-optimization | Current (`main`) | Speedup | Notes |
| :--- | ---: | ---: | ---: | :--- |
| Langmuir 20×20 bare loop (200,000 steps) | 0.846 s (236.5 ksteps/s) | **0.677 s** (295.5 ksteps/s) | **1.25×** | C++ `runSteps` chunked stepping; bit-identical to `_core` |
| Langmuir + `TimeAveragedComposition` (200,000 steps) | 1.578 s (126.8 ksteps/s) | **0.677 s** (295.6 ksteps/s) | **2.33×** | C++ `runStepsFused` with $O(n_{\text{types}})$ process-delta tracking (zero overhead vs bare loop) |
| 1D diffusion + `OnTheFlyMSD` (200,000 steps) | 0.691 s (289.4 ksteps/s) | **0.475 s** (420.7 ksteps/s) | **1.45×** | C++ `runStepsWithMSD` fused stepping; bit-identical MSD & `stdDev` |
| `config.types()` on 40×40 (2,000 calls) | 0.241 s (120.5 µs/call) | **0.017 s** (8.5 µs/call) | **14.2×** | C++ `siteTypes()` single-pass flat list |
| `config.type_indices()` on 40×40 (2,000 calls) | 0.241 s (vs `types()`) | **0.007 s** (3.4 µs/call) | **34.4×** | Contiguous `int32` NumPy array from C++ `siteTypeIndices()` |
| Uncached Python rate callback 40×40 (20,000 steps) | 0.565 s (35.4 ksteps/s) | **0.374 s** (53.4 ksteps/s) | **1.51×** | `PyObject_VectorcallMethod`, interned species strings, direct `rate()` dispatch, `std::memcpy` coords |
| Large 30³ (27,000 sites) lattice + backend setup | 0.111 s (110.7 ms) | **0.048 s** (47.5 ms) | **2.31×** | C++ NumPy `Configuration` constructor + zero-`deepcopy` `_StdVector` |

## MPI Scaling Benchmarks (1 vs 2 vs 4 cores)

Run from the repository root (requires `mpi4py` and `mpirun`/`mpiexec`):

```bash
uv run --no-sync python benchmarks/bench_mpi.py --repeats 3
```

Measured on Apple M2 (4 Performance + 4 Efficiency cores, macOS arm64, Python
3.12, Open MPI 5.0.11 + `mpi4py` 4.1.2, default `KMC_MPI_BACKEND=bridge` with
cached bound collective methods and positional zero-kwargs dispatch):

| Workload | 1 core (serial) | 2 cores (speedup) | 4 cores (speedup) | Consistency |
| :--- | ---: | ---: | ---: | :--- |
| Single-traj 3D 2+3-body cluster rate (`10×10×10`, `cutoff=2.2`, 40 steps) | 0.965 s | 0.543 s (**1.78×**, 89%) | 0.328 s (**2.94×**, 74%) | bit-for-bit identical |
| Single-traj 2D 2+3-body cluster rate (`20×20`, `cutoff=3.5`, 80 steps) | 0.891 s | 0.437 s (**2.04×**, 102%) | 0.246 s (**3.63×**, 91%) | bit-for-bit identical |
| Single-traj fixed-rate Langmuir (`20×20`, 20,000 steps) | 0.067 s | 0.097 s (**0.69×**, 34%) | 0.112 s (**0.59×**, 15%) | bit-for-bit identical |
| Multi-replica 2D Ising sweep (8 replicas × 12,000 steps, `PYKMCLIB_MPI=0`) | 1.578 s | 0.794 s (**1.99×**, 99%) | 0.456 s (**3.46×**, 87%) | bit-for-bit identical |

Notes:

- Every single-trajectory and multi-replica run is verified to produce the exact
  same simulation clock and final lattice SHA-256 digest across 1, 2, and 4
  cores.
- Apple M2 has 4 Performance cores and 4 Efficiency cores shared with the host
  OS; running 4 CPU-bound ranks puts at least one rank onto an Efficiency core,
  so per-step `MPI_Allreduce` barriers wait for the slowest rank. Dedicated
  homogeneous Linux HPC nodes achieve higher 4-core parallel efficiency.
