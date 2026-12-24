# Changelog

All notable releases of `pykmclib` are linked to their corresponding
[PyPI release history](https://pypi.org/project/pykmclib/#history).

## [Unreleased]

### Performance & Parallel Efficiency

- **C++-fused `TimeAveragedComposition` and `EventCounter` stepping
  (`cxx/bindings/latticemodel.cpp`, `src/pykmclib/core/model.py`)**:
  - Added `LatticeModel.runStepsFused()` with precomputed $O(n_{\text{types}})$
    per-process particle-count deltas, running `TimeAveragedComposition`,
    `EventCounter`, and `OnTheFlyMSD` (alone or combined) inside C++ with zero
    per-step Python crossings and bit-for-bit identical results. Speeds up
    `Langmuir + TimeAveragedComposition` from `1.15 s` (`1.58 s`
    pre-optimization) to `0.68 s` (**2.33×** speedup, virtually zero overhead
    vs the bare C++ loop).
- **Faster Python custom rate callbacks (`cxx/bindings/ratecalculator.cpp`)**:
  - Added `PyObject_VectorcallMethod` dispatch, per-instance interned species
    string caching, and direct `rate()` invocation for subclasses that inherit
    the default `KMCRateCalculatorPlugin.backendRateCallback`, accelerating
    uncached Python callbacks to **1.51×** vs pre-optimization (`0.374 s` vs
    `0.565 s`) and multi-replica Ising sweeps by **1.35×**.
- **Lower-latency MPI bridge (`cxx/compat/mpi_bridge/mpi_bridge.cpp`)**:
  - Cached bound `comm.Barrier` / `comm.Bcast` / `comm.Allreduce` methods on
    bridge activation and switched collective calls to positional arguments
    (eliminating per-step kwargs `dict` allocations), halving 4-core bridge
    overhead (`0.231 s -> 0.112 s` on 20,000 fixed-rate steps) and lifting
    4-core single-trajectory cluster-rate speedups to **2.94×–3.63×**
    (74%–91% efficiency on Apple M2).

### Fixes & Scientific Improvements

- **Core engine & plugin correctness**:
  - Guarded against zero/non-finite total transition rates in C++
    (`runSteps`, `runStepsWithMSD`, `runStepsFused`) and Python
    (`KMCLatticeModel._run_fast`, `step`), raising a clear `Error` instead of
    hanging forever inside upstream `SimulationTimer::propagateTime(0.0)`.
  - Built an isolated C++ `Interactions` backend per `KMCLatticeModel` (and on
    `RedistributingLatticeModel` upgrades) in
    `pykmclib.core.{interactions,model}`, fixing heap corruption in
    `Process::removeSite` (Linux `SIGABRT`, exit code 134) and stale rate
    calculator binding when reusing a single `KMCInteractions` instance across
    multiple models.
  - Validated finite non-negative return values from Python custom rate
    calculators in C++ (`cxx/bindings/ratecalculator.cpp`), raising
    `ValueError` on negative, `NaN`, or `inf` rates.
  - Wired `KMCBreakerPlugin.setup(0, t0, configuration)` before every KMC loop,
    reset `TimeLimitBreaker` state on reuse, and rejected `NaN`/`inf` limits.
  - Fixed `dump_time_interval` timestamps on continued runs (`t0 > 0`) to
    advance from `t0 + time_step * dump_time`, and rejected `NaN`/`inf` inputs
    for `KMCUnitCell`, `KMCProcess.rate_constant`,
    `KMCControlParameters.dump_time_interval`, `OnTheFlyMSD.t_max`,
    `Composition.time_interval`, `ProcessStatistics.time_interval`, and
    `TimeStepDistribution.binsize`.
  - Fixed `TimeAveragedComposition.mean_counts()` to include the trailing
    partial block, upgraded `std_errors()` to the exact duration-weighted
    ratio-estimator delta-method formula, rejected `NaN`/`inf` intervals and
    boolean `skip_blocks`, and emitted the partial block in `printResults()`
    on runs shorter than one `time_interval`.
  - Hardened `EventCounter` to require `setup()` before `registerStep()`,
    reject `analysis_interval > 1` (preventing silent undercounting), validate
    `processes` and `n_sites`, and added optional `block_steps` +
    ratio-estimator `tof_error()`.
  - Hardened `KMCLattice.global_index()` with integer/bounds validation,
    extended `KMCConfiguration` to accept string `dtype=object` NumPy arrays
    and `(i, j, k[, b])` coordinate tuples in `from_uniform()` (rejecting
    `float`/`bool` keys), and updated `KMCProcess` to coerce list/NumPy
    `move_vectors` from YAML/TOML/JSON configs.
  - Hardened C++ bindings to guard instance-level `backendRateCallback` /
    `registerStep` monkey-patches, duplicate `processNumber()` deltas,
    negative `start_step` in `runStepsFused`, and malformed negative site
    buckets in `siteTypeIndices()`.
  - Fixed YAML 1.2 Core Schema integer parsing in `pykmclib.cli` so strings
    like `10:20` are not parsed as sexagesimal integers and `010` parses as
    decimal `10` (with `0o10` for octal); automatically cleared the inherited
    default `control.dump_interval` when TOML/YAML/JSON configs or CLI
    overrides select `control.dump_time_interval`; validated `analysis`,
    `breakers`, and `model` config sections; added `-V`/`--version`;
    synchronized default CLI output timestamps across MPI ranks via
    `_bcast_int()`; gated `--print-config` output to master rank; and
    re-registered `_cleanup_mpi` on lazy `enable_mpi()` so bridge references
    always release before `mpi4py`'s `MPI_Finalize()`.
- **Scientific example accuracy & robustness (`examples/`)**:
  - `zgb`: switched `zgb.py` and `conf/model/zgb.yaml` from step-averaged
    `Composition` to C++-fused residence-time-weighted `TimeAveragedComposition`
    and `EventCounter`, removing a ~75% over-estimate of $\theta_{\text{CO}}$
    near $y_1$ (`0.0005 -> 0.0003` at $y = 0.39$) and restoring exact
    steady-state flux balance ($\text{TOF} = y\theta_E$).
  - `ruo2_co_oxidation`: upgraded `TurnoverFrequency.tof_error()` from
    unweighted per-block rate variance to the exact delta-method
    ratio-estimator standard error across unequal-duration blocks
    (`±8.3×10² -> ±2.5×10²` at $p(\text{CO}) = 4\text{ atm}$, where block
    durations vary by >20×), added `setup()` resets, `analysis_interval=1`
    checks, and fast `type_indices()` / `_ExtConfiguration` access.
  - `diffusion_3d`: replaced the underestimated hardcoded `0.858` constant with
    `sc_correlation_factor(c)` implementing the exact Nakazato–Kitahara (1980)
    / Tahir-Kheli–Elliott (1983) formula ($f_{\text{SC}}(0.4) = 0.883$, matching
    Kehr, Kutner & Binder 1981 and bulk 3D MC) and used the exact realized
    vacancy concentration.
  - `langmuir`: adopted C++-fused `pykmclib.TimeAveragedComposition` directly
    in `langmuir.py` (~1.7× faster) and synced refreshed figures/tables.
  - `co_induced_clustering`: fixed small-lattice (`size < 3`) validation,
    snapshot threshold ordering (`Snapshots` before `ReservoirEmpty` + `while`
    drain) and `--relaxation 0` handling, upgraded `label_clusters()` to
    $O(N_{\text{occ}})$ periodic BFS, enabled `analysis_interval=interval`,
    and auto-scaled plot units (`µs`/`ms`).
  - `ising` & `diffusion_1d`: added minimum periodic lattice-size guards
    (`>= 3`), `SpinOrder` reuse reset and `analysis_interval=1` residence-time
    guard, `type_indices()` fast path, and parameterized `fit_line()`.
- **Upstream functional test CI determinism (`scripts/run_upstream_tests.py`)**:
  - Pinned wall-clock RNG seeding (`time_seed=True`) to a deterministic default
    seed (`--functest-seed 2014`, opt-out via `--random-seed`) during
    `--functests` runs to eliminate ~1% 3-sigma Monte Carlo tail flakes in
    upstream `Diffusion1DTest` and `TimeStepDistributionTest` without modifying
    `third_party/KMCLib/` or production behavior, with a regression test in
    `tests/test_scripts.py`.

### Documentation

- Documented the matching **PyPI** (`cp310–cp314`) and **conda-forge**
  (`py311–py315`: `linux-64`, `linux-aarch64`, `osx-64`, `osx-arm64`, `win-64`)
  prebuilt binary matrices in `README.md` and bilingual installation guides.
- Reorganized GitHub Actions workflows (`.github/workflows/{ci,wheels,docs}.yml`):
  - Scoped `wheels.yml` (`Wheels & Release`) to `v*` tag pushes, C++/build PRs,
    and `workflow_dispatch` (eliminating redundant `cibuildwheel` runs on
    routine `main` pushes).
  - Promoted `docs.yml` (`Docs`) to a standalone workflow triggered by `main`
    docs/API changes, `v*` tag pushes, manual GitHub Releases, and
    `workflow_dispatch` (plus build-only PR validation).
  - Added docs-only `paths-ignore` to `ci.yml` and streamlined its non-Linux
    x86_64 test matrix to CPython 3.10, 3.12, and 3.14 (keeping full 3.10–3.14
    on `ubuntu-latest` and in `cibuildwheel`).

## [0.2.0] - 2026-12-22

### Breaking changes

- **Replaced `hydra-core` CLI backend with a lightweight multi-format config
  engine (YAML, TOML, JSON)**:
  - Removed `hydra-core`, `omegaconf`, and `antlr4-python3-runtime` from
    runtime dependencies (eliminating the Python 3.14 `hydra-core>=1.4.0rc3`
    pre-release constraint and unblocking Python 3.14/3.15 on conda-forge).
    Runtime dependencies are now `numpy>=1.21`, `pyyaml>=6.0`, and
    `tomli>=2.0; python_version < '3.11'` (using stdlib `tomllib` on
    Python >= 3.11 and stdlib `json`).
  - Run metadata snapshots moved from `.hydra/` to `.pykmclib/config.yaml`,
    and `--cfg job` is replaced by `--print-config`. Hydra third-party plugins
    (`hydra-submitit-launcher`, `hydra-optuna-sweeper`, `range(...)` sweepers)
    are no longer built in; all documented `pykmclib` CLI workflows
    (`model=<name>`, `--config-dir`, `-m`/`--multirun`, `key.subkey=value`,
    `${var}` interpolation, `_target_`/`_class_`, and `hydra.run.dir` /
    `hydra.sweep.dir` aliases) remain supported.

### Added

- **Cross-platform optional MPI support (`pykmclib[mpi]`, MPI 3.0–5.0)**:
  - Added a private zero-`libmpi` C++ MPI shim and runtime `mpi4py` bridge
    (`cxx/compat/mpi_bridge/{mpi.h,mpi_bridge.h,mpi_bridge.cpp}`, default
    `KMC_MPI_BACKEND=bridge`) so portable PyPI wheels across **Linux, macOS,
    and Windows** work with `mpi4py>=3.0` and any MPI 3.0 / 3.1 / 4.0 / 4.1 /
    5.0 runtime (Open MPI, MPICH, Intel MPI, Cray MPICH, MVAPICH, and Windows
    MS-MPI) without dynamic-linker symbol collisions or `libmpi` ABI lock-in.
  - Added `pykmclib.core.mpi` (re-exported at top level): `MPIInfo`,
    `enable_mpi(comm=None)`, `disable_mpi()`, `use_mpi(comm=None)`, and
    `mpi_info()`, supporting custom `comm.Split(...)` sub-communicators for
    hybrid replica × intra-trajectory parallelism.
  - Implemented launcher auto-activation with serial-by-default zero-overhead
    semantics: stays serial when no multi-rank launcher is present,
    auto-activates under `mpiexec` / `mpirun` / `srun` (Open MPI, MPICH/Hydra,
    Intel MPI, Windows MS-MPI, PMIx, MVAPICH2, and Slurm `srun` while avoiding
    single-task `sbatch` false positives), and honors `PYKMCLIB_MPI=0|1|auto`
    plus CLI `mpi=auto|true|false`.
  - Added `[project.optional-dependencies].mpi = ["mpi4py>=3.0"]`, refreshed
    `uv.lock`, and added 3-OS (`linux-bridge-mpich`, `linux-native-openmpi`,
    `macos-bridge-mpich`, `windows-bridge-impi`) multi-process MPI CI jobs in
    `.github/workflows/ci.yml`.
  - Added `benchmarks/bench_mpi.py` (1-core vs 2-core vs 4-core MPI scaling and
    bit-for-bit consistency verification), `tests/test_mpi.py`, and bilingual
    MPI documentation (`docs/{en,zh}/user-guide/mpi.md`).
- **Multi-format CLI configuration support (YAML, TOML, JSON)**:
  - Added `pykmclib.cli.config` (and public `pykmclib.cli.load_config`) with
    YAML 1.2 Core Schema scalar loading (preventing chemical species like `NO`
    from becoming booleans and scientific notation like `1e5`/`1e-5` from
    staying strings), TOML/JSON parsing, deep merging, `${key}`/`${a.b}`
    interpolation, `???` required-field checks, `_target_`/`_class_`
    instantiation, and `-m`/`--multirun` Cartesian sweeps.
  - Added direct config file invocation (`pykmclib -c sim.{yaml,toml,json}` or
    positional `pykmclib sim.toml`), `-o`/`--output-dir` (with `output_dir=...`
    and backward-compatible `hydra.run.dir` / `hydra.sweep.dir` aliases), and
    `--print-config`.

### Fixes

- **Upstream MPI build-tree fixes (`cxx/CMakeLists.txt`, zero edits to
  `third_party/KMCLib/`)**:
  - Guarded empty vectors in `sumOverProcesses(std::vector<int/double>&)`
    (`mpiroutines.cpp`) against `&send[0]` / `&data[0]` UB when all custom
    rates hit cache, and short-circuited `size <= 1` before temporary buffer
    allocation so serial performance has zero regression.
  - Switched native `-DKMC_ENABLE_MPI=ON` builds from `MPI::MPI_CXX` to
    `MPI::MPI_C` (fixing Windows MS-MPI and modern Open MPI builds) and patched
    `mpicommons.cpp` in the build tree to initialize `argv = nullptr` and check
    `MPI_Initialized` / `MPI_Finalized` for safe coexistence with `mpi4py`.
- **MPI runtime & CLI safety**:
  - Rejected `rng_type="DEVICE"` when running across multiple MPI ranks
    (`size > 1`) because hardware RNG streams cannot be synchronized across
    ranks.
  - Restricted CLI `analysis_*.txt` writes, `.pykmclib/config.yaml` snapshots,
    and trajectory directory creation to `MPICommons.isMaster()` with barrier
    synchronization to prevent multi-rank file corruption.
  - Hardened multi-process MPI CI runs (`tests/test_mpi.py` and
    `.github/workflows/ci.yml`) by creating shared temporary directories only on
    rank 0, invoking `.venv/bin/mpiexec` directly, and running unbuffered
    `pytest -p no:cacheprovider` to eliminate `.pytest_cache` / `tmp_path`
    races across ranks.
- **Core, analysis & C++ binding validation fixes**:
  - Decoded NumPy byte-string arrays (`dtype="S*"`, e.g. from HDF5/`.npz`) via
    UTF-8 in `KMCConfiguration.__init__` instead of producing `"b'...'"`.
  - Raised `ValueError` in `TimeAveragedComposition.mean_counts(skip_blocks=...)`
    when `skip_blocks >= n_blocks` instead of silently falling back to the last
    instantaneous step snapshot.
  - Validated `breaker.interval() >= 1` before entering the KMC loop in
    `KMCLatticeModel._run_fast()` to avoid `ZeroDivisionError`.
  - Added explicit C++ pybind11 boundary validation in `Configuration` (3D
    coordinate lengths, non-negative type indices, and species presence in
    `possible_types`), `LatticeMap` (`n_basis > 0`, 3-element positive
    `repetitions`, 3-element `periodic`), `TypeBucket(size >= 0)`, and
    `setRngType(rng_type)` to prevent segfaults/OOM on malformed direct backend
    calls.

## [0.1.0] - 2026-12-21

### Breaking changes

- **Functional package reorganization (`core/backend/`, `_core/`, `analysis/`,
  `plugins/`, `io/`, `cli/`)**:
  - Moved `src/pykmclib/Backend/` into `src/pykmclib/core/backend/` and removed
    the legacy `pykmclib.Backend` top-level package; callers that imported the
    internal bridge should use `pykmclib.core.backend` (or top-level
    `from pykmclib import MPICommons`).
  - Moved the five upstream-derived Python subpackages (`Analysis`,
    `CoreComponents`, `Exceptions`, `PluginInterfaces`, `Utilities`) into
    `src/pykmclib/_core/`, kept mechanically synchronized with
    `third_party/KMCLib/python/src/KMCLib/` by `scripts/gen_python_layer.py`.
  - Split custom layers into orthogonal functional subpackages
    (`pykmclib.core`, `pykmclib.analysis`, `pykmclib.plugins`, `pykmclib.io`,
    and `pykmclib.cli` absorbing `cli.py` + `conf/`), with PEP 562 lazy
    exports in `pykmclib.core.__init__` to eliminate circular imports.
  - The documented top-level public API (`from pykmclib import ...`), the
    `pykmclib` CLI entry point, `python -m pykmclib.cli`, and YAML
    `pykmclib.cli.site_types` remain 100% compatible.
- **License SPDX alignment (`GPL-3.0-only`)**: corrected the package license
  declaration from `GPL-3.0-or-later` to `GPL-3.0-only` across
  `pyproject.toml`, `src/pykmclib/__init__.py`, `cxx/bindings/module.cpp`,
  `README.md`, and `docs/` to match upstream `leetmaa/KMCLib` strictly (every
  upstream source file specifies GNU General Public License version 3 without
  an "or any later version" clause).

### Added

- **Typed subclass layers (`core/`, `analysis/`, `plugins/`, `io/`)**: every
  simulation, analysis, and plugin class subclasses its corresponding
  `pykmclib._core` class, adding:
  - `KMCLatticeModel.simulation_time`, `.steps_executed`, `.available_sites`,
    `.total_rate` (safe `0.0` on jammed lattices), `.configuration`,
    `.interactions`, interactive `.step(n)`, shorthand
    `run(steps=..., seed=..., dump_interval=..., analysis_interval=...)`,
    `quiet=True`, `pathlib.Path` trajectory support, and empty-list tolerance
    for `analysis` / `breakers`;
  - `KMCConfiguration.from_uniform(...)`, NumPy string `ndarray` input support,
    `.type_counts()`, `.coverages()`, `.type_names()`, `.species_index()`,
    `.type_indices(reshape=False)`, `.types_grid()`, `.n_sites`, `.species`,
    and `len(configuration)`;
  - `KMCProcess.hop(...)`, `KMCProcess.site_reaction(...)`, and
    `KMCProcess.pair_reaction(...)` factory classmethods;
  - `KMCUnitCell` / `KMCLattice` properties (`cell_vectors`, `basis_points`,
    `n_basis`, `volume`, `n_sites`, `shape`, `global_index`, `len(lattice)`);
  - `KMCInteractions(..., rate_calculator=...)`, parameterized
    `setRateCalculator(cls, **params)`, `KMCRateCalculatorPlugin.configured(...)`,
    and `configure_rate_calculator(...)`;
  - safe integer-to-float coercion for coordinates, rate constants, and time
    intervals while preserving `Error` validation on invalid inputs;
  - built-in plugins and helpers: `TimeAveragedComposition` (exact
    residence-time-weighted block averages and standard errors), `EventCounter`
    (process counts and turnover frequency), `TimeLimitBreaker`,
    `suppress_output()`, `simulation_time()`, and top-level `Error` export.
- **Zero-upstream-edit C++ & Python performance optimizations** (all verified
  bit-for-bit identical against `pykmclib._core` in `benchmarks/bench_kmc.py`):
  - C++ chunked stepping `LatticeModel.runSteps` and fused
    `LatticeModel.runStepsWithMSD` in `cxx/bindings/latticemodel.cpp` (**1.22×**
    faster bare loop, **1.35×** faster `OnTheFlyMSD` loop; GIL kept held for
    upstream global RNG and Python callback safety);
  - C++ single-pass `Configuration.siteTypes()` and contiguous `int32`
    `Configuration.siteTypeIndices()` in `cxx/bindings/configuration.cpp`
    (**10.5×** faster `config.types()`, **24.1×** faster `config.type_indices()`);
  - C++ NumPy `Configuration` constructor overload (**2.65×** faster 27k-site
    lattice + backend setup);
  - zero-boxing `(N, 3)` `float64` NumPy array transfer via `std::memcpy` in
    `cxx/bindings/ratecalculator.cpp` (**1.17×** faster uncached Python rate
    callbacks);
  - `_StdVector` fast paths avoiding `numbers.Integral` ABC checks and
    immutable scalar `deepcopy`, plus zero-allocation list accumulation in
    `TimeAveragedComposition` (**1.38×** faster total runtime).
- **Bilingual MkDocs Material documentation & GitHub Pages CI**:
  - Full English (`/`) and Simplified Chinese (`/zh/`) user guide, scientific
    example walkthroughs, auto-generated `mkdocstrings` API reference, and
    developer/release notes in `docs/` + `mkdocs.yml`.
  - Added `.github/workflows/docs.yml` (triggered on GitHub Releases,
    `workflow_call` from `wheels.yml`, and `workflow_dispatch`) to publish
    bilingual docs automatically to `https://liugaoyong.github.io/pykmclib/`,
    plus a `docs` strict build check in `.github/workflows/ci.yml`.
- **Benchmarks**: added `benchmarks/bench_kmc.py` and `benchmarks/README.md`.
- **Hydra CLI usability**:
  - `model.rate_calculator` accepts parameterized mappings via `_class_` +
    parameter keys (or `_target_` factories) in addition to dotted class paths
    and built-in C++ calculator names;
  - the `pykmclib` console script adds the working directory (`""`) to
    `sys.path` automatically and supports `python -m pykmclib.cli`;
  - new `quiet: false` top-level Hydra config key and safe handling of
    `analysis: null` / `breakers: null`.
- **Examples**: added `examples/co_induced_clustering/` (CO-induced Cu
  clustering on Cu(111), reduced from Xu et al., *Science* 380, 70 (2023)) and
  updated all seven examples and their READMEs.
- **Bindings & containers**: `Coordinate.__len__` (returning 3), Python
  negative indexing for `Coordinate` and `TypeBucket`, empty-site validation on
  `Configuration` construction (preventing an upstream C++ segfault on empty
  bucket entries), and pointer-safe `MPI_COMM_WORLD` binding in
  `cxx/bindings/mpicommons.cpp` when `-DKMC_ENABLE_MPI=ON`.
- **Repository governance**: added `AGENTS.md` and `CHANGELOG.md`.

### Fixes

- **`diffusion1d` packaged config and README Quick Start**: fixed
  `OnTheFlyMSD` `t_max` from `2500.0` (which left 98 of 100 bins empty) to
  `50.0` with explicit `analysis_interval: 1`; refined weighted least-squares
  weights in `examples/diffusion_1d/diffusion_1d.py` to include the exact
  `+a^2` Palm-distribution intercept.
- **`examples/diffusion_3d`**: eliminated a severe non-periodic boundary
  vacancy trap at `x = 0` by padding `x = 0` with an inert reflecting wall
  layer `"W"` and enforcing even `size >= 2`. Measured diffusion along `y` now
  matches simple-cubic correlated tracer theory (`2 k a^2 (1 - c) f_SC(0.4)`)
  and drift along `z` matches exact ASEP drift `(k_down - k_up) a (1 - c)`.
- **`examples/ising`**: fixed `SpinOrder` to compute unbiased
  residence-time-weighted equilibrium averages (`analysis_interval=1`) instead
  of step-averaged samples, and enabled CLI temperature sweeps via
  `model.rate_calculator.kbt_over_j`.
- **`examples/co_induced_clustering`**: corrected the reduced cluster expansion
  to the exact four-term reduction of Xu et al. (2023) Table S2 Figures 5, 6,
  19, and 21 (`CO_ON_ADATOM = -0.91 eV`, effective pair energies `-0.22`,
  `-0.17`, `-0.04 eV`), removing the zero-clamping detailed-balance violation
  so 100% of hop transitions satisfy exact detailed balance to machine
  precision while reproducing bare-core, CO-decorated clusters.
- **`examples/zgb` and `examples/ruo2_co_oxidation`**: replaced hardcoded type
  column indices with `configuration.type_names()` and validated `0 < y < 1` in
  `zgb.py`; replaced independent-events Poisson errors in `ruo2_co_oxidation.py`
  with block-averaged TOF standard error estimation.
- **Upstream out-of-bounds read fix (build-tree patch in `cxx/CMakeLists.txt`)**:
  fixed a latent heap buffer over-read / `SIGSEGV` in upstream KMCLib's
  `hashCustomRateInput` (`hash.cpp`) and `Matcher::updateSingleRate`
  (`matcher.cpp`) where `(*it1).distance <= cutoff && it1 != end()`
  dereferenced `end()` whenever all sites in `config_match_list` lay within
  `cutoff` (triggered on macOS arm64 / Python 3.14 by `cutoff=1.5` on 2D
  lattices where `range=1` has max distance `sqrt(2) < 1.5`). Applied in the
  CMake build tree so `third_party/KMCLib/` stays completely untouched.
- **Backend containers, runtime guards & CLI/scripts**: `_StdVector` rejects
  `bool` and negative sizes; replaced production `assert` statements with
  explicit `Error` / `TypeError` checks; `cli` writes analysis tables in UTF-8
  and validates non-negative `site_types` counts; `scripts/run_upstream_tests.py`
  cleans up temporary working directories via `TemporaryDirectory`.

### Packaging and tooling

- Added `pyright` to the `dev` dependency group and `.github/workflows/ci.yml`
  (covering `src`, `scripts`, and `tests`, excluding `src/pykmclib/_core/` and
  `third_party/`), expanded Ruff lint rules (`E`, `F`, `W`, `I`, `UP`, `B`,
  `BLE`, `SIM`, `RUF`), and enabled pytest coverage reporting on Linux/3.12.
- Updated `[project.optional-dependencies].docs` to the MkDocs Material +
  `mkdocs-static-i18n` + `mkdocstrings[python]` stack (pinning `mkdocs<2.0`).
- Updated GitHub Actions to `actions/checkout@v7`, `astral-sh/setup-uv@v7`,
  `actions/upload-artifact@v7`, `actions/download-artifact@v8`, minimal
  `permissions: contents: read`, real `git log --first-parent --no-merges`
  freeze enforcement on `third_party/KMCLib`, scoped `wheels.yml` push
  triggers, and `workflow_call` gating of `publish` / `github_release` /
  `deploy_docs`.

## [0.0.1] - 2026-11-17

Initial alpha release of `pykmclib` on PyPI and conda-forge:

- Vendored upstream `leetmaa/KMCLib` C++ core (`747ff80`) as a frozen git
  subtree under `third_party/KMCLib/`.
- Replaced SWIG bindings with pybind11 + scikit-build-core + CMake (C++17),
  supporting prebuilt wheels for CPython 3.10–3.14 on Linux (`manylinux2014`
  and `manylinux_2_28`, x86_64/aarch64), macOS (x86_64/arm64), and Windows
  (x86_64), plus self-contained sdists.
- Added the `pykmclib` Hydra command line interface (`pykmclib.cli`),
  `py.typed`, generated `_backend.pyi` type stubs, and initial runnable
  examples.

[Unreleased]: https://github.com/LiuGaoyong/pykmclib/compare/v0.2.0...HEAD
[0.2.0]: https://pypi.org/project/pykmclib/0.2.0/
[0.1.0]: https://pypi.org/project/pykmclib/0.1.0/
[0.0.1]: https://pypi.org/project/pykmclib/0.0.1/
