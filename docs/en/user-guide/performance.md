# Performance & Benchmarks

`pykmclib` keeps the upstream C++ core (`third_party/KMCLib/`) strictly frozen while eliminating Python↔C++ boundary bottlenecks in `cxx/bindings/` and the Python subclass layers. All fast paths are verified to produce **bit-for-bit identical** trajectories, clocks, and MSD histograms relative to `pykmclib._core`.

## Measured Benchmark Suite

Reproduce all numbers locally from the repository root:

```bash
uv run python benchmarks/bench_kmc.py
```

Measured on Apple Silicon (macOS arm64, Python 3.12):

| Benchmark | Pre-optimization | `v0.1.0` | Speedup | Optimization Mechanism |
| :--- | ---: | ---: | ---: | :--- |
| Langmuir 20×20 bare loop (200k steps) | 0.846 s (236.5 ksteps/s) | **0.694 s** (288.4 ksteps/s) | **1.22×** | C++ `runSteps()` chunked stepping (reaches raw C++ floor) |
| Langmuir + `TimeAveragedComposition` (200k steps) | 1.578 s (126.8 ksteps/s) | **1.147 s** (174.4 ksteps/s) | **1.38×** | `_StdVector` fast path + cached `_cpp_config` + list accumulation |
| 1D diffusion + `OnTheFlyMSD` (200k steps) | 0.691 s (289.4 ksteps/s) | **0.510 s** (392.1 ksteps/s) | **1.35×** | C++ `runStepsWithMSD()` fused loop |
| `config.types()` on 40×40 (2,000 calls) | 0.241 s (120.5 µs/call) | **0.023 s** (11.4 µs/call) | **10.5×** | C++ `siteTypes()` single-pass flat list |
| `config.type_indices()` on 40×40 (2,000 calls) | 0.241 s (vs old `types()`) | **0.010 s** (5.0 µs/call) | **24.1×** | C++ `siteTypeIndices()` contiguous `int32` NumPy array |
| Uncached Python rate callback 40×40 (20k steps) | 0.565 s (35.4 ksteps/s) | **0.483 s** (41.4 ksteps/s) | **1.17×** | Zero-boxing `(N, 3)` `float64` `ndarray` via `std::memcpy` |
| Large $30^3$ (27,000 sites) setup | 0.111 s (110.7 ms) | **0.042 s** (41.7 ms) | **2.65×** | C++ NumPy `Configuration` constructor + zero-`deepcopy` `_StdVector` |

## Multi-Core MPI Scaling (`v0.2.0`)

Reproduce the 1-core vs 2-core vs 4-core scaling comparison locally (requires `mpi4py` and `mpirun`/`mpiexec`):

```bash
uv run python benchmarks/bench_mpi.py --repeats 3
```

Measured on Apple M2 (4 Performance + 4 Efficiency cores, macOS arm64, Python 3.12, Open MPI 5.0.11 + `mpi4py` 4.1.2, default `KMC_MPI_BACKEND=bridge`):

| Workload | 1 core (serial) | 2 cores (speedup) | 4 cores (speedup) | Consistency |
| :--- | ---: | ---: | ---: | :--- |
| Single-traj 3D 2+3-body cluster rate (`10×10×10`, `cutoff=2.2`, 40 steps) | 0.986 s | 0.522 s (**1.89×**, 94%) | 0.454 s (**2.17×**, 54%) | bit-for-bit identical |
| Single-traj 2D 2+3-body cluster rate (`20×20`, `cutoff=3.5`, 80 steps) | 0.834 s | 0.459 s (**1.81×**, 91%) | 0.364 s (**2.29×**, 57%) | bit-for-bit identical |
| Single-traj fixed-rate Langmuir (`20×20`, 20,000 steps) | 0.070 s | 0.116 s (**0.61×**, 30%) | 0.231 s (**0.30×**, 8%) | bit-for-bit identical |
| Multi-replica 2D Ising sweep (8 replicas × 12,000 steps, `PYKMCLIB_MPI=0`) | 2.132 s | 1.085 s (**1.97×**, 98%) | 0.665 s (**3.21×**, 80%) | bit-for-bit identical |

See the [MPI Parallelism Guide](mpi.md) for usage patterns, hardware notes, and activation controls.

## Practical Performance Tips

1. **Choose `dump_interval` and breaker `interval()` thoughtfully**
   `KMCLatticeModel.run()` steps in C++ chunks up to the next dump, Python analysis callback, or breaker check (capped at 10,000 steps per chunk so `Ctrl+C` stays responsive). Setting `dump_interval=steps` during equilibration lets the entire run execute inside C++.
2. **Enable `cacheRates() -> True` on custom Python rate calculators**
   Whenever local rates depend only on the local neighbourhood, caching avoids repeated Python callbacks and matches C++ speed after a short warm-up.
3. **Prefer `config.type_indices()` over `config.types()` in analysis plugins**
   Returning a contiguous `int32` array from C++ avoids allocating Python strings for every site and enables fast NumPy reductions (24× faster than legacy `types()`).
4. **Separate equilibration from measurement**
   Run equilibration with `analysis=None` so `runSteps()` runs at full C++ speed, then attach `TimeAveragedComposition` or `EventCounter` for the production window.
5. **Do not run multiple `KMCLatticeModel` instances concurrently in Python threads**
   Upstream KMCLib's C++ random number generator (`third_party/KMCLib/c++/src/random.cpp`) uses process-global static RNG state. For parallel parameter sweeps, use separate processes (e.g. `pykmclib -m ...` or `multiprocessing`).
