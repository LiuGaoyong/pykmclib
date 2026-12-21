# Changelog

All notable releases of `pykmclib` are linked to their corresponding
[PyPI release history](https://pypi.org/project/pykmclib/#history).

## [0.1.0] - Unreleased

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

[0.1.0]: https://github.com/LiuGaoyong/pykmclib/compare/v0.0.1...HEAD
[0.0.1]: https://pypi.org/project/pykmclib/0.0.1/
