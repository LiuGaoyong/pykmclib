# Changelog

All notable releases of `pykmclib` are linked to their corresponding
[PyPI release history](https://pypi.org/project/pykmclib/#history).

## [0.0.2] - Unreleased

### Breaking changes

- **Upstream front-end isolation (`src/pykmclib/_core/`)**: the five
  upstream-derived Python subpackages (`Analysis`, `CoreComponents`,
  `Exceptions`, `PluginInterfaces`, `Utilities`) moved into
  `src/pykmclib/_core/`, which is kept mechanically synchronized with
  `third_party/KMCLib/python/src/KMCLib/` by `scripts/gen_python_layer.py`.
  The documented top-level public API (`from pykmclib import ...`) and
  `pykmclib.Backend` remain fully compatible and now export the typed
  `pykmclib.core` subclasses. Code that imported internal upstream paths
  directly (such as `from pykmclib.Exceptions.Error import Error`) should
  import from top-level `pykmclib` (`from pykmclib import Error`) or from
  `pykmclib._core.*`.
- **License SPDX alignment (`GPL-3.0-only`)**: corrected the package license
  declaration from `GPL-3.0-or-later` to `GPL-3.0-only` across
  `pyproject.toml`, `src/pykmclib/__init__.py`, `cxx/bindings/module.cpp`,
  `README.md`, and `docs/` to match upstream `leetmaa/KMCLib` strictly (every
  upstream source file specifies GNU General Public License version 3 without
  an "or any later version" clause).

### Added

- **Typed `pykmclib.core` subclass layer** (`src/pykmclib/core/`): every
  simulation, analysis, and plugin class (`KMCUnitCell`, `KMCLattice`,
  `KMCLocalConfiguration`, `KMCConfiguration`, `KMCBaseProcess`, `KMCProcess`,
  `KMCBucketProcess`, `KMCInteractions`, `KMCControlParameters`,
  `KMCLatticeModel`, `KMCRateCalculatorPlugin`, `KMCAnalysisPlugin`,
  `KMCBreakerPlugin`, `OnTheFlyMSD`, `Composition`, `ProcessStatistics`,
  `TimeStepDistribution`) is now implemented as a typed subclass of its
  corresponding `pykmclib._core` class, adding:
  - `KMCLatticeModel.simulation_time`, `.configuration`, `.interactions`,
    `run(..., quiet=True)`, `pathlib.Path` trajectory paths, and empty-list
    tolerance for `analysis` / `breakers`;
  - `KMCConfiguration.from_uniform(...)`, `.type_counts()`, `.coverages()`,
    `.n_sites`, `.species`, and `len(configuration)`;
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
- **Hydra CLI usability**:
  - `model.rate_calculator` now accepts parameterized mappings via `_class_` +
    parameter keys (or `_target_` factories) in addition to dotted class paths
    and built-in C++ calculator names;
  - the `pykmclib` console script now adds the working directory (`""`) to
    `sys.path` automatically so local example models run with `pykmclib`
    directly without `PYTHONPATH=.` or `python -m pykmclib.cli`;
  - new `quiet: false` top-level Hydra config key and safe handling of
    `analysis: null` / `breakers: null`.
- **Examples**: added `examples/co_induced_clustering/` (CO-induced Cu
  clustering on Cu(111), reduced from Xu et al., *Science* 380, 70 (2023)) and
  updated all seven examples and their READMEs.
- **Bindings & containers**: `Coordinate.__len__` (returning 3), Python
  negative indexing for `Coordinate` and `TypeBucket`, and pointer-safe
  `MPI_COMM_WORLD` binding in `cxx/bindings/mpicommons.cpp` when
  `-DKMC_ENABLE_MPI=ON`.
- **Repository governance**: added `AGENTS.md` and `CHANGELOG.md`.

### Fixes

- **`diffusion1d` packaged config and README Quick Start**: fixed
  `OnTheFlyMSD` `t_max` from `2500.0` (which left 98 of 100 bins empty) to
  `50.0` with explicit `analysis_interval: 1`; refined weighted least-squares
  weights in `examples/diffusion_1d/diffusion_1d.py` to include the exact
  `+a^2` Palm-distribution intercept.
- **`examples/diffusion_3d`**: eliminated a severe non-periodic boundary
  vacancy trap at `x = 0` (where missing `x = -0.5` metal sites inside the
  radius-1.0 match shell left zero matching processes and froze vacancies at
  100% coverage) by padding `x = 0` with an inert reflecting wall layer `"W"`
  and enforcing even `size >= 2`. Measured diffusion along `y` now matches
  simple-cubic correlated tracer theory (`2 k a^2 (1 - c) f_SC(0.4)`) and
  drift along `z` matches exact ASEP drift `(k_down - k_up) a (1 - c)`.
- **`examples/ising`**: fixed `SpinOrder` to compute unbiased
  residence-time-weighted equilibrium averages (`analysis_interval=1`) instead
  of step-averaged samples, and enabled CLI temperature sweeps via
  `model.rate_calculator.kbt_over_j`.
- **`examples/co_induced_clustering`**: corrected the reduced cluster expansion
  to the exact four-term reduction of Xu et al. (2023) Table S2 Figures 5, 6,
  19, and 21 (`CO_ON_ADATOM = -0.91 eV`, effective pair energies `-0.22`,
  `-0.17`, `-0.04 eV`), removing the zero-clamping detailed-balance violation
  so 100% of hop transitions satisfy exact detailed balance to machine
  precision while reproducing bare-core, CO-decorated clusters; fixed Stage 1
  clock handoff (`model.simulation_time`), dynamic species lookup, empty-size
  guard, and cluster-bonding consistency.
- **`examples/zgb` and `examples/ruo2_co_oxidation`**: removed hardcoded type
  column indices and validated `0 < y < 1` in `zgb.py`; replaced the
  independent-events Poisson-only error comment in `ruo2_co_oxidation.py` with
  block-averaged TOF standard error estimation.
- **Backend containers & CLI/scripts**: `_StdVector` now rejects `bool` and
  negative sizes and narrows its `deepcopy` fallback exception; `cli.py`
  writes analysis tables explicitly in UTF-8 and validates non-negative
  `site_types` counts; `scripts/run_upstream_tests.py` cleans up temporary
  working directories via `TemporaryDirectory`.

### Packaging and tooling

- Added `pyright` to the `dev` dependency group and `.github/workflows/ci.yml`
  (covering `src`, `scripts`, and `tests`, excluding `src/pykmclib/_core/` and
  `third_party/`), expanded Ruff lint rules (`E`, `F`, `W`, `I`, `UP`, `B`,
  `BLE`, `SIM`, `RUF`), and enabled pytest coverage reporting on Linux/3.12.
- Updated GitHub Actions to `actions/checkout@v7`, `astral-sh/setup-uv@v7`,
  `actions/upload-artifact@v7`, `actions/download-artifact@v8`, minimal
  `permissions: contents: read`, real `git log --first-parent --no-merges`
  freeze enforcement on `third_party/KMCLib`, scoped `wheels.yml` push
  triggers, and `workflow_call` gating of `publish` / `github_release` on CI.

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

[0.0.2]: https://github.com/LiuGaoyong/pykmclib/compare/v0.0.1...HEAD
[0.0.1]: https://pypi.org/project/pykmclib/0.0.1/
