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
