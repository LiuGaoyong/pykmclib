# pykmclib

[![Conda Version](https://img.shields.io/conda/vn/conda-forge/pykmclib.svg)](https://anaconda.org/conda-forge/pykmclib)
[![Conda Downloads](https://img.shields.io/conda/dn/conda-forge/pykmclib.svg)](https://anaconda.org/conda-forge/pykmclib)
[![PyPI version](https://img.shields.io/pypi/v/pykmclib)](https://pypi.org/project/pykmclib/)
[![PyPI Downloads](https://static.pepy.tech/badge/pykmclib)](https://pepy.tech/projects/pykmclib)

**pykmclib** is a modern Python re-packaging and further development of
[KMCLib](https://github.com/leetmaa/KMCLib), a general framework for lattice
kinetic Monte Carlo (kMC) simulations. The computationally heavy core is
KMCLib's original C++ implementation (kept untouched as a frozen upstream
subtree), bound with **pybind11** and built with **scikit-build-core + CMake**,
with prebuilt wheels on PyPI and conda-forge.

> Status: `0.0.2` (alpha). Of upstream KMCLib's 190 unit tests, 187 pass and 3
> are known platform/NumPy/timing failures (see
> [docs/porting-notes.md](docs/porting-notes.md)); all 8 end-to-end upstream
> functional tests pass.

## Features

- **Untouched upstream C++ core**: the original KMCLib C++ engine lives frozen
  in `third_party/KMCLib/` and is exposed via pybind11 across Linux, macOS, and
  Windows (CPython 3.10–3.14).
- **Clean `_core` / `core` Python layering**:
  - `pykmclib._core` is a mechanically synchronized mirror of upstream KMCLib's
    Python front end (`scripts/gen_python_layer.py --check` enforces zero drift).
  - `pykmclib.core` (re-exported at package root `pykmclib`) subclasses every
    `_core` component to add full type annotations, Pythonic properties
    (`KMCLatticeModel.simulation_time`, `KMCConfiguration.type_counts()`,
    `KMCConfiguration.coverages()`, `KMCConfiguration.from_uniform()`,
    `KMCLattice.global_index()`), `pathlib.Path` trajectories, `quiet=True`
    runs, safe int-to-float coercion, and parameterized rate calculators
    (`KMCRateCalculatorPlugin.configured(...)`, `setRateCalculator(cls, **params)`).
- **Built-in scientific plugins**: `TimeAveragedComposition` (exact
  residence-time-weighted block averages and standard errors), `EventCounter`
  (process counts and turnover frequency), `TimeLimitBreaker`, and
  `suppress_output()`.
- **Hydra CLI**: run models, parameter overrides, and sweeps (`-m`) from YAML
  or KMCLib-style scripts via the `pykmclib` command, including parameterized
  Python rate calculators (`_class_` + parameters).
- **Typed package**: ships `py.typed`, generated C++ backend stubs
  (`Backend/_backend.pyi`), and Pyright-checked `pykmclib.core` APIs.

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
pip install "pykmclib[examples]"              # adds matplotlib for example figures
pip install --no-binary pykmclib pykmclib     # build from the self-contained sdist (CMake >= 3.21, C++17)
pip install git+https://github.com/LiuGaoyong/pykmclib.git
```

Python 3.10 or newer is required. Prebuilt wheels are published for CPython
3.10–3.14 on:

| Platform | Architectures | Notes |
| --- | --- | --- |
| Linux | x86_64, aarch64 (arm64) | both `manylinux2014` (glibc ≥ 2.17) and `manylinux_2_28` (glibc ≥ 2.28); pip picks the right one. No musllinux wheels |
| macOS | x86_64 (10.15+), arm64 (11.0+) | |
| Windows | x86_64 | |

## Quick start

A 1D diffusion model: a periodic chain of 10 lattice sites, with a single B
atom in the middle performing a random walk in a sea of A atoms.

```python
import numpy as np
from pykmclib import (
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    OnTheFlyMSD,
)

unit_cell = KMCUnitCell(
    cell_vectors=np.array([[5.2, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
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

left = KMCProcess(
    [[0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
    elements_before=["B", "A"],
    elements_after=["A", "B"],
    basis_sites=[0],
    rate_constant=1.5,
)
right = KMCProcess(
    [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
    elements_before=["B", "A"],
    elements_after=["A", "B"],
    basis_sites=[0],
    rate_constant=1.5,
)
interactions = KMCInteractions(processes=[left, right], implicit_wildcards=True)

model = KMCLatticeModel(configuration=configuration, interactions=interactions)
msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="B")

model.run(
    KMCControlParameters(
        number_of_steps=200_000,
        dump_interval=50_000,
        analysis_interval=1,
        seed=1234,
    ),
    trajectory_filename="traj.xyz",
    trajectory_type="xyz",
    analysis=[msd],
)
print(
    f"Finished at t = {model.simulation_time:.2f}, counts = {configuration.type_counts()}"
)
```

Concepts such as `sites`, `rates`, and `interactions` follow the upstream
KMCLib manual (<http://leetmaa.github.io/KMCLib/manual-v1.1/>). To port
upstream KMCLib scripts, change `from KMCLib import ...` to
`from pykmclib import ...`.

## Examples

[`examples/`](examples/README.md) holds seven runnable models, each with a
README comparing the simulation against an exact analytical result or primary
literature:

| Example | Model | Shows |
| --- | --- | --- |
| [`diffusion_1d`](examples/diffusion_1d/) | random walk on a chain | basic objects, `OnTheFlyMSD`, XYZ trajectories |
| [`ising`](examples/ising/) | 2D Ising spin model | Python (`KMCRateCalculatorPlugin`) and C++ rate calculators, residence-time-weighted order parameters |
| [`diffusion_3d`](examples/diffusion_3d/) | vacancy diffusion in a fluorite oxide | multi-basis cell, reflecting wall padding, directional `OnTheFlyMSD` (confined, correlated tracer diffusion, ASEP drift) |
| [`langmuir`](examples/langmuir/) | adsorption and desorption | residence-time-weighted averages (`TimeAveragedComposition`), pure-YAML model |
| [`zgb`](examples/zgb/) | Ziff–Gulari–Barshad CO oxidation | `Composition`, event counting, custom `KMCBreakerPlugin` |
| [`ruo2_co_oxidation`](examples/ruo2_co_oxidation/) | CO oxidation at RuO₂(110) from DFT energies | 22 process kinds from Reuter & Scheffler (2006), turnover frequencies with block errors |
| [`co_induced_clustering`](examples/co_induced_clustering/) | CO-driven clustering of Cu adatoms on Cu(111) (Xu et al., *Science* 2023) | reduced Table S2 cluster-expansion calculator with exact detailed balance, two-stage continued run, `TimeLimitBreaker` |

```bash
python examples/zgb/zgb.py            # prints the phase diagram of the model, about 30 s
python examples/zgb/zgb.py --plot     # also writes a figure; needs matplotlib (`examples` extra)
```

## Command line

The `pykmclib` command runs simulations from [Hydra](https://hydra.cc)
configurations (`hydra-core` is installed with `pykmclib`):

```bash
pykmclib model=diffusion1d                         # packaged 1D diffusion example
pykmclib model=diffusion1d control.seed=7 control.number_of_steps=100000
pykmclib -m model=diffusion1d control.seed=1,2,3   # parameter sweep
pykmclib model=diffusion1d quiet=true              # silence KMCLib stdout banners
```

Each run writes its trajectory, one `analysis_<n>_<Plugin>.txt` (UTF-8) per
analysis plugin, logs, and the resolved configuration (`.hydra/`) into
`outputs/<date>/<time>` (or `multirun/...` with `-m`).

A model can be defined in three ways:

- **In YAML**: declare every component with `_target_`; see
  [`src/pykmclib/conf/model/diffusion1d.yaml`](src/pykmclib/conf/model/diffusion1d.yaml)
  and [`examples/langmuir/conf/model/langmuir.yaml`](examples/langmuir/conf/model/langmuir.yaml).
  `pykmclib.cli.site_types` builds uniform site lists with index overrides.
- **From local Python helper modules**: point `_target_` at functions/classes
  in your working directory (the `pykmclib` entry point adds the current
  working directory to `sys.path` automatically):

  ```bash
  cd examples/ising
  pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
  ```

- **From upstream KMCLib-style Python scripts**:

  ```bash
  pykmclib model=script configuration_script=config.py interactions_script=processes.py
  ```

`model.rate_calculator` accepts a built-in C++ calculator name (e.g.
`IsingTestCalculator`), a dotted Python class path, a `_target_` factory, or a
parameterized `_class_` mapping (resolved via `configure_rate_calculator`).
Use `pykmclib --cfg job model=diffusion1d` to inspect the composed config
without running.

## Changes relative to upstream

| Change | Description |
| --- | --- |
| Packaging and build | scikit-build-core + CMake 3.21+, C++17; `mpiflag.h` and MD5 are generated/extracted in the build directory instead of mutating the source tree; `-Werror` and `cmake_force_cxx_compiler` dropped |
| Binding layer | SWIG → **pybind11**, supporting Linux, macOS, and Windows; Python rate callbacks implemented with pybind11 trampolines |
| `_core` / `core` layering | Upstream Python front end is mirrored verbatim (import-rewritten only) in `pykmclib._core`; `pykmclib.core` subclasses every class with type annotations, properties, and built-in plugins |
| Dependencies | Runtime dependencies are `numpy` and `hydra-core`; pybind11 and CMake are build-time only |
| Command line | New Hydra-powered `pykmclib` CLI (`cli.py` and `conf/`) |
| Import side effects | Import-time banner removed; MPI is still initialized and finalized once |
| Typing | Ships `py.typed`, generated `Backend/_backend.pyi`, and Pyright-checked `pykmclib.core` |

## Repository layout

```text
CMakeLists.txt             PEP 517 entry point
cxx/                       CMake build glue, Linux compat shim, pybind11 bindings (`bindings/`)
third_party/KMCLib/        Frozen git subtree snapshot of upstream KMCLib (never edited)
src/pykmclib/
├── _core/                 Mechanically synced upstream Python front end (excluded from ruff/pyright)
├── core/                  Typed pykmclib subclasses, plugins, and ergonomic helpers
├── Backend/               Compiled `_backend` extension, SWIG-style façades, `_backend.pyi`
├── cli.py                 Hydra CLI entry point
└── conf/                  Packaged Hydra YAML configurations
examples/                  Seven runnable scientific models (see examples/README.md)
tests/                     pytest suite
scripts/                   gen_python_layer.py, gen_stubs.py, run_upstream_tests.py, upstream_info.py
docs/                      upstream-notes.md, porting-notes.md, build-and-release.md
```

See [docs/upstream-notes.md](docs/upstream-notes.md) for why `third_party/KMCLib`
is a git subtree rather than a submodule and how upstream syncing works.

## Development

Use [uv](https://docs.astral.sh/uv/) for the development environment:

```bash
uv sync --all-groups                             # create .venv + compile the C++ extension
uv run ruff check .
uv run ruff format --check .
uv run pyright
uv run pytest -q
uv run python scripts/run_upstream_tests.py --units      # upstream's 190 unit tests
uv run python scripts/run_upstream_tests.py --functests  # upstream end-to-end cases
uv run python scripts/gen_python_layer.py --check        # verify _core/ matches third_party/KMCLib
uv run python scripts/gen_stubs.py --check               # verify _backend.pyi matches bindings
uv run python scripts/upstream_info.py                   # pinned upstream commit
uv build                                                 # wheel + sdist
```

These are the same checks CI runs (see [AGENTS.md](AGENTS.md) and
[docs/build-and-release.md](docs/build-and-release.md)).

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
  [docs/porting-notes.md](docs/porting-notes.md), and
  [docs/upstream-notes.md](docs/upstream-notes.md).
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
| NumPy / Hydra | Runtime Python dependencies (`numpy`, `hydra-core`) | `BSD-3-Clause` / `MIT` | Installed separately as dependencies |

## Authors

- LiuGaoyong (liugaoyong_88@163.com) — pykmclib packaging, pybind11 bindings,
  `pykmclib.core`, Hydra CLI, and examples
- Mikael Leetmaa — original KMCLib C++ engine and Python front end

## Links

- Homepage: <https://github.com/LiuGaoyong/pykmclib>
- PyPI: <https://pypi.org/project/pykmclib/>
- conda-forge: <https://anaconda.org/conda-forge/pykmclib>
- Upstream KMCLib: <https://github.com/leetmaa/KMCLib>
- Changelog: [CHANGELOG.md](CHANGELOG.md)
- Issues: <https://github.com/LiuGaoyong/pykmclib/issues>
