# pykmclib

[![Conda Version](https://img.shields.io/conda/vn/conda-forge/pykmclib.svg)](https://anaconda.org/conda-forge/pykmclib)
[![Conda Downloads](https://img.shields.io/conda/dn/conda-forge/pykmclib.svg)](https://anaconda.org/conda-forge/pykmclib)
[![PyPI version](https://img.shields.io/pypi/v/pykmclib)](https://pypi.org/project/pykmclib/)
[![PyPI Downloads](https://static.pepy.tech/badge/pykmclib)](https://pepy.tech/projects/pykmclib)
[![Docs](https://img.shields.io/badge/docs-EN%20%7C%20%E4%B8%AD%E6%96%87-indigo)](https://liugaoyong.github.io/pykmclib/)

**pykmclib** is a modern Python re-packaging and further development of
[KMCLib](https://github.com/leetmaa/KMCLib), a general framework for lattice
kinetic Monte Carlo (kMC) simulations. The computationally heavy core is
KMCLib's original C++ implementation (kept untouched as a frozen upstream
subtree), bound with **pybind11** and built with **scikit-build-core + CMake**,
with prebuilt wheels on PyPI and conda-forge.

- **Bilingual Documentation**: [English](https://liugaoyong.github.io/pykmclib/) | [简体中文](https://liugaoyong.github.io/pykmclib/zh/)
- **Status**: `0.2.0` (alpha). Of upstream KMCLib's 190 unit tests, 187 pass
  and 3 are known platform/NumPy/timing failures (see
  [porting-notes.md](docs/en/developer/porting-notes.md)); all 8 end-to-end
  upstream functional tests pass.

## Features

- **Untouched upstream C++ core**: the original KMCLib C++ engine lives frozen
  in `third_party/KMCLib/` and is exposed via pybind11 across Linux, macOS, and
  Windows (CPython 3.10–3.14).
- **Functional package architecture**:
  - `pykmclib._core` — mechanically synchronized mirror of upstream KMCLib's
    Python front end (`scripts/gen_python_layer.py --check` enforces zero drift).
  - `pykmclib.core` (including `pykmclib.core.backend`) — typed simulation
    kernel subclassing `_core`, adding `KMCConfiguration.from_uniform()`,
    `.type_counts()`, `.coverages()`, `.type_names()`, `.type_indices()`,
    `.types_grid()`, `KMCProcess.hop()`, `.site_reaction()`, `.pair_reaction()`,
    `KMCLatticeModel.simulation_time`, `.steps_executed`, `.available_sites`,
    `.total_rate`, `.step(n)`, shorthand `run(steps=..., seed=...)`,
    `quiet=True`, and `pathlib.Path` trajectory support.
  - `pykmclib.analysis` — `OnTheFlyMSD`, `TimeAveragedComposition` (exact
    residence-time-weighted block averages and standard errors), `EventCounter`
    (process counts and turnover frequency), `Composition`, `ProcessStatistics`,
    and `TimeStepDistribution`.
  - `pykmclib.plugins` — `KMCRateCalculatorPlugin` (zero-boxing NumPy callbacks
    and `.configured(...)`), `configure_rate_calculator()`, `KMCBreakerPlugin`,
    and `TimeLimitBreaker`.
  - `pykmclib.io` — KMCLib-style script loaders supporting `pathlib.Path`.
  - `pykmclib.cli` — multi-format `pykmclib` CLI (`python -m pykmclib.cli`)
    supporting YAML, TOML, and JSON configs, parameter overrides, and sweeps (`-m`).
- **Measured C++ & Python speedups** (bit-for-bit identical to `_core`,
  reproducible via `uv run python benchmarks/bench_kmc.py`):
  - **1.25×–1.45×** faster bare and `OnTheFlyMSD` runs via C++ chunked stepping
    (`runSteps` / `runStepsWithMSD`).
  - **2.33×** faster `TimeAveragedComposition` runs via C++-fused $O(n_{\text{types}})$
    `runStepsFused()` tracking (zero overhead vs bare C++ loop!).
  - **1.51×** faster uncached Python rate callbacks via `PyObject_VectorcallMethod`,
    interned species string caching, and direct `rate()` dispatch.
  - **10.5×–14×** faster `config.types()` and **24×+** faster
    `config.type_indices()`, plus **2.3×–2.65×** faster large-lattice setup.
- **Cross-platform optional MPI parallelism (`pykmclib[mpi]`)**:
  - Prebuilt PyPI wheels on **Linux, macOS, and Windows** ship a zero-`libmpi`
    runtime bridge (`KMC_MPI_BACKEND=bridge`) compatible with `mpi4py>=3.0` and
    **MPI 3.0 / 3.1 / 4.0 / 4.1 / 5.0** runtimes (Open MPI, MPICH, Intel MPI,
    Cray MPICH, MVAPICH, and Windows MS-MPI).
  - Serial by default (zero overhead, never imports `mpi4py`); auto-activates
    under `mpiexec` / `mpirun` / `srun`, with explicit `enable_mpi(comm)`,
    `disable_mpi()`, `use_mpi(comm)`, `mpi_info()`, `PYKMCLIB_MPI=0|1|auto`,
    and CLI `mpi=auto|true|false` controls.
  - Hardened native C MPI source builds (`-DKMC_ENABLE_MPI=ON`, `MPI::MPI_C`)
    for HPC clusters.
- **Typed package**: ships `py.typed`, generated C++ backend stubs
  (`core/backend/_backend.pyi`), and Pyright-checked APIs.

## Installation

```bash
pip install pykmclib
```

With conda:

```bash
conda install -c conda-forge pykmclib
```

Optional extras and source installs:

```bash
pip install "pykmclib[mpi]" mpich             # Linux / macOS: mpi4py + MPICH runtime (or openmpi)
pip install "pykmclib[mpi]" impi-rt           # Windows: mpi4py + Intel MPI runtime (or system MS-MPI)
pip install "pykmclib[examples]"              # adds matplotlib for example figures
pip install "pykmclib[docs]"                  # MkDocs Material bilingual docs toolchain
pip install --no-binary pykmclib pykmclib     # build from the self-contained sdist (CMake >= 3.21, C++17)
SKBUILD_CMAKE_DEFINE="KMC_ENABLE_MPI=ON" pip install --no-binary pykmclib pykmclib  # native HPC C MPI build
pip install git+https://github.com/LiuGaoyong/pykmclib.git
```

### MPI Parallelism & Multi-Core Scaling

`pykmclib` stays **serial by default** (zero `mpi4py` import or overhead) and
automatically activates MPI when launched under `mpiexec`, `mpirun`, or `srun`
with `mpi4py>=3.0` installed (supporting MPI 3.0–5.0 runtimes across Linux,
macOS, and Windows). Use `PYKMCLIB_MPI=0` for independent outer-loop parameter
sweeps, or `pykmclib.enable_mpi(comm)` / `with pykmclib.use_mpi(subcomm):` for
explicit communicator control (including `comm.Split(...)` hybrid parallelism).

Measured 1-core (serial) vs 2-core vs 4-core scaling on Apple M2 (4 Performance
+ 4 Efficiency cores, macOS arm64, Python 3.12, Open MPI 5.0.11 + `mpi4py`
4.1.2, reproducible via `uv run python benchmarks/bench_mpi.py`):

| Workload | 1 core (serial) | 2 cores (speedup) | 4 cores (speedup) | Consistency |
| --- | ---: | ---: | ---: | --- |
| Single-traj 3D 2+3-body cluster rate (`10×10×10`, `cutoff=2.2`, 40 steps) | 0.965 s | 0.543 s (**1.78×**, 89%) | 0.328 s (**2.94×**, 74%) | bit-for-bit identical |
| Single-traj 2D 2+3-body cluster rate (`20×20`, `cutoff=3.5`, 80 steps) | 0.891 s | 0.437 s (**2.04×**, 102%) | 0.246 s (**3.63×**, 91%) | bit-for-bit identical |
| Single-traj fixed-rate Langmuir (`20×20`, 20,000 steps) | 0.067 s | 0.097 s (**0.69×**, 34%) | 0.112 s (**0.59×**, 15%) | bit-for-bit identical |
| Multi-replica 2D Ising sweep (8 replicas × 12,000 steps, `PYKMCLIB_MPI=0`) | 1.578 s | 0.794 s (**1.99×**, 99%) | 0.456 s (**3.46×**, 87%) | bit-for-bit identical |

> **Guidance**: KMCLib replicates the lattice on every rank and synchronizes via
> `MPI_Allreduce` on each step, so **single-trajectory MPI accelerates expensive
> custom rate calculators** (e.g. multi-body cluster expansions or ML surrogates)
> while **cheap fixed-rate models are faster serially**; for parameter sweeps or
> ensemble averaging, run independent trajectories across ranks with
> `PYKMCLIB_MPI=0`. On homogeneous multi-core HPC nodes (without Apple M2's
> mixed Performance/Efficiency core scheduling), 4-core efficiency is higher
> still. See the [MPI Parallelism Guide](docs/en/user-guide/mpi.md).

Python 3.10 or newer is required. Prebuilt binary distributions are published on
**PyPI** (CPython 3.10–3.14 wheels) and **conda-forge** (Python 3.11–3.15
packages):

| Platform | Architectures | PyPI wheels (`cp310–cp314`) | conda-forge (`py311–py315`) |
| --- | --- | --- | --- |
| Linux | `x86_64`, `aarch64` (`arm64`) | `manylinux2014` (glibc ≥ 2.17) & `manylinux_2_28` (glibc ≥ 2.28); no `musllinux` | `linux-64`, `linux-aarch64` |
| macOS | `x86_64` (10.15+), `arm64` (11.0+) | `macosx_10_15_x86_64`, `macosx_11_0_arm64` | `osx-64`, `osx-arm64` |
| Windows | `x86_64` | `win_amd64` | `win-64` |

## Quick start

A 1D diffusion model: a periodic chain of 10 lattice sites, with a single B
atom in the middle performing a random walk in a sea of A atoms.

```python
from pykmclib import (
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    OnTheFlyMSD,
)

unit_cell = KMCUnitCell(
    cell_vectors=[[5.2, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    basis_points=[[0.0, 0.0, 0.0]],
)
lattice = KMCLattice(
    unit_cell=unit_cell, repetitions=(10, 1, 1), periodic=(True, False, False)
)

configuration = KMCConfiguration.from_uniform(
    lattice=lattice,
    default_type="A",
    overrides={5: "B"},
    possible_types=["A", "B"],
)

left = KMCProcess.hop([-1, 0, 0], species="B", vacancy="A", rate_constant=1.5)
right = KMCProcess.hop([+1, 0, 0], species="B", vacancy="A", rate_constant=1.5)
interactions = KMCInteractions(processes=[left, right], implicit_wildcards=True)

model = KMCLatticeModel(configuration=configuration, interactions=interactions)
msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="B")

model.run(
    steps=200_000,
    dump_interval=50_000,
    analysis_interval=1,
    seed=1234,
    trajectory_filename="traj.xyz",
    trajectory_type="xyz",
    analysis=[msd],
    quiet=True,
)
print(
    f"Finished at t = {model.simulation_time:.2f}, counts = {configuration.type_counts()}"
)
```

To port upstream KMCLib scripts, change `from KMCLib import ...` to
`from pykmclib import ...`. See the
[Migration Guide](docs/en/user-guide/migration.md) for details.

## Examples

[`examples/`](examples/README.md) holds seven runnable models, each validated
against an exact analytical result or primary literature (with bilingual guides
in [docs/en/examples/](docs/en/examples/index.md) and
[docs/zh/examples/](docs/zh/examples/index.md)):

| Example | Model | Shows |
| --- | --- | --- |
| [`diffusion_1d`](examples/diffusion_1d/) | random walk on a chain | basic objects, `OnTheFlyMSD`, XYZ trajectories |
| [`ising`](examples/ising/) | 2D Ising spin model | Python (`KMCRateCalculatorPlugin`) and C++ rate calculators, residence-time-weighted order parameters |
| [`diffusion_3d`](examples/diffusion_3d/) | vacancy diffusion in a fluorite oxide | multi-basis cell, reflecting wall padding, directional `OnTheFlyMSD` (confined, correlated tracer diffusion, ASEP drift) |
| [`langmuir`](examples/langmuir/) | adsorption and desorption | residence-time-weighted averages (`TimeAveragedComposition`), pure-YAML model |
| [`zgb`](examples/zgb/) | Ziff–Gulari–Barshad CO oxidation | C++-fused `TimeAveragedComposition` & `EventCounter`, custom `KMCBreakerPlugin` |
| [`ruo2_co_oxidation`](examples/ruo2_co_oxidation/) | CO oxidation at RuO₂(110) from DFT energies | 22 process kinds from Reuter & Scheffler (2006), turnover frequencies with ratio-estimator block errors |
| [`co_induced_clustering`](examples/co_induced_clustering/) | CO-driven clustering of Cu adatoms on Cu(111) (Xu et al., *Science* 2023) | reduced Table S2 cluster-expansion calculator with exact detailed balance, two-stage continued run, `TimeLimitBreaker` |

```bash
python examples/zgb/zgb.py            # prints the phase diagram of the model, about 30 s
python examples/zgb/zgb.py --plot     # also writes a figure; needs matplotlib (`examples` extra)
```

## Command line

The `pykmclib` command runs simulations from **YAML** (`PyYAML`), **TOML**, or
**JSON** configuration files with zero Hydra overhead:

```bash
pykmclib model=diffusion1d                         # packaged 1D diffusion example
pykmclib model=diffusion1d control.seed=7 control.number_of_steps=100000
pykmclib -c simulation.toml -o ./run_out           # direct TOML / JSON / YAML file
pykmclib -m model=diffusion1d control.seed=1,2,3   # parameter sweep
pykmclib --print-config model=diffusion1d          # inspect resolved config
pykmclib model=diffusion1d quiet=true              # silence KMCLib stdout banners
```

Each run writes its trajectory, one `analysis_<n>_<Plugin>.txt` (UTF-8) per
analysis plugin, and the resolved configuration snapshot
(`.pykmclib/config.yaml`) into `outputs/<date>/<time>` (or `multirun/...` with
`-m`, or `-o <dir>`). See the [CLI Guide](docs/en/getting-started/cli.md) for
all model declaration modes (pure YAML/TOML/JSON, local modules + `_class_`
rate calculators, and KMCLib scripts).

## Repository layout

```text
CMakeLists.txt             PEP 517 entry point
mkdocs.yml                 Bilingual MkDocs Material documentation config
cxx/                       CMake build glue, Linux compat shim, pybind11 bindings (`bindings/`)
third_party/KMCLib/        Frozen git subtree snapshot of upstream KMCLib (never edited)
src/pykmclib/
├── _core/                 Mechanically synced upstream Python front end (excluded from ruff/pyright)
├── core/                  Typed simulation kernel subclasses (lazy __getattr__ exports)
│   └── backend/           Compiled `_backend` extension, SWIG-style façades, `Custom`, `_backend.pyi`
├── analysis/              On-the-fly & post-run analysis plugins
├── plugins/               Custom rate calculators and loop breakers
├── io/                    KMCLib-style script loaders
└── cli/                   Multi-format CLI (`config.py`, `app.py`, `__main__.py`, `conf/`)
examples/                  Seven runnable scientific models (see examples/README.md)
benchmarks/                Performance benchmarks & bit-for-bit `_core` equivalence suite
tests/                     pytest suite
scripts/                   gen_python_layer.py, gen_stubs.py, run_upstream_tests.py, upstream_info.py
docs/                      Bilingual (en/ & zh/) MkDocs documentation + assets/
```

See [docs/en/developer/upstream-notes.md](docs/en/developer/upstream-notes.md)
for why `third_party/KMCLib` is a git subtree and how upstream syncing works.

## Development

Use [uv](https://docs.astral.sh/uv/) for the development environment:

```bash
uv sync --all-groups --extra examples --extra docs       # create .venv + compile _backend
uv run ruff check .
uv run ruff format --check .
uv run pyright
uv run pytest -q
uv run python scripts/run_upstream_tests.py --units      # upstream's 190 unit tests
uv run python scripts/run_upstream_tests.py --functests  # upstream end-to-end cases
uv run python scripts/gen_python_layer.py --check        # verify _core/ matches third_party/KMCLib
uv run python scripts/gen_stubs.py --check               # verify _backend.pyi matches bindings
uv run python benchmarks/bench_kmc.py                    # performance & bit-for-bit check
NO_MKDOCS_2_WARNING=1 uv run mkdocs build --strict       # verify bilingual docs build
uv build                                                 # wheel + sdist
```

These are the same checks CI runs (see [AGENTS.md](AGENTS.md) and
[docs/en/developer/build-and-release.md](docs/en/developer/build-and-release.md)).

## Citation

When publishing research that uses this software, please cite the KMCLib papers:

> Mikael Leetmaa and Natalia V. Skorodumova,
> *KMCLib: A general framework for lattice kinetic Monte Carlo (KMC) simulations*,
> Comput. Phys. Commun. **185** (2014) 2340.
> DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)

> Mikael Leetmaa and Natalia V. Skorodumova,
> *KMCLib 1.1: Extended random number support and technical updates*,
> Comput. Phys. Commun. **191** (2015) 119.
> DOI: [10.1016/j.cpc.2015.06.016](https://doi.org/10.1016/j.cpc.2015.06.016)

For the on-the-fly MSD algorithm, please additionally cite:

> Mikael Leetmaa and Natalia V. Skorodumova,
> *Mean square displacements with error estimates from non-equidistant time-step kinetic Monte Carlo simulations*,
> Comput. Phys. Commun. **191** (2015) 119.
> DOI: [10.1016/j.cpc.2015.02.006](https://doi.org/10.1016/j.cpc.2015.02.006)

## License

**GPL-3.0-only** (GNU General Public License version 3 only).

- **Upstream alignment**: Upstream [KMCLib](https://github.com/leetmaa/KMCLib)
  (Copyright © 2012–2016 Mikael Leetmaa) distributes every source file under
  *GNU General Public License version 3* without an "or any later version"
  clause (`GPL-3.0-only`). Because `pykmclib` links against and derives from
  KMCLib, under GPLv3 §§5(c) and 14 the combined work is distributed under
  **GPL-3.0-only**.
- **Modification notice (GPLv3 §5(a))**: `pykmclib` contains modifications and
  new Python/C++ binding code by LiuGaoyong (Copyright © 2026 LiuGaoyong),
  documented in [CHANGELOG.md](CHANGELOG.md),
  [docs/en/developer/porting-notes.md](docs/en/developer/porting-notes.md), and
  [docs/en/developer/upstream-notes.md](docs/en/developer/upstream-notes.md).
- **License texts**: The full GPLv3 text is shipped in [`LICENSE`](LICENSE)
  and upstream's copy in [`third_party/KMCLib/LICENSE.txt`](third_party/KMCLib/LICENSE.txt);
  both are included in every source distribution and wheel.
- **Corresponding source (GPLv3 §6(d))**: Complete corresponding source code
  for every binary wheel published on PyPI and conda-forge is available via the
  matching PyPI source distribution (`.tar.gz`) and the tagged GitHub release
  at <https://github.com/LiuGaoyong/pykmclib/releases>.

### Third-party components

| Component | Location / Role | License | Shipped in sdist / wheel |
| --- | --- | --- | --- |
| KMCLib (Mikael Leetmaa) | `third_party/KMCLib/` & `src/pykmclib/_core/` | `GPL-3.0-only` | C++ core in sdist (compiled into wheel); `_core/` in both |
| Solar Designer MD5 | `third_party/KMCLib/c++/externals/zip/md5.tar.gz` | Public Domain (permissive fallback) | Included in sdist; compiled into `_backend` in wheel |
| pybind11 | Build-time C++ binding headers | `BSD-3-Clause` | Build dependency only |
| CppUnit 1.12.1 | `third_party/KMCLib/c++/externals/zip/cppunit-1.12.1.tar.gz` | `LGPL-2.1` | Git snapshot only; excluded from sdist and wheels |
| NumPy / PyYAML / tomli | Runtime Python dependencies (`numpy`, `pyyaml`, and `tomli` on Python 3.10) | `BSD-3-Clause` / `MIT` | Installed separately as dependencies |

## Authors

- LiuGaoyong (liugaoyong_88@163.com) — pykmclib packaging, pybind11 bindings,
  functional Python layers, CLI, examples, and bilingual documentation
- Mikael Leetmaa — original KMCLib C++ engine and Python front end

## Links

- Documentation (EN / 中文): <https://liugaoyong.github.io/pykmclib/>
- Homepage: <https://github.com/LiuGaoyong/pykmclib>
- PyPI: <https://pypi.org/project/pykmclib/>
- conda-forge: <https://anaconda.org/conda-forge/pykmclib>
- Upstream KMCLib: <https://github.com/leetmaa/KMCLib>
- Changelog: [CHANGELOG.md](CHANGELOG.md)
- Issues: <https://github.com/LiuGaoyong/pykmclib/issues>
