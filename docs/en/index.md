# pykmclib

**pykmclib** is a modern Python re-packaging and further development of [KMCLib](https://github.com/leetmaa/KMCLib), a general framework for lattice kinetic Monte Carlo (kMC) simulations.

The computationally heavy engine is the original KMCLib C++ core (kept untouched as a frozen upstream subtree), exposed to Python via **pybind11** and built with **scikit-build-core + CMake**, with prebuilt wheels for Linux, macOS, and Windows across CPython 3.10–3.14.

## Highlights

- **Untouched upstream C++ engine**: `third_party/KMCLib/` is strictly frozen, guaranteeing algorithmic fidelity with KMCLib while delivering modern cross-platform wheels.
- **Clean functional package layout**:
  - `pykmclib._core` — mechanically synced mirror of the upstream KMCLib Python front end.
  - `pykmclib.core` (including `pykmclib.core.backend`) — typed simulation kernel subclassing `_core` with C++ fast paths.
  - `pykmclib.analysis` — `OnTheFlyMSD`, `TimeAveragedComposition`, `EventCounter`, `Composition`, `ProcessStatistics`, `TimeStepDistribution`.
  - `pykmclib.plugins` — `KMCRateCalculatorPlugin` (zero-boxing NumPy callbacks + `.configured(...)`), `KMCBreakerPlugin`, `TimeLimitBreaker`.
  - `pykmclib.io` — KMCLib-style script loaders accepting `pathlib.Path`.
  - `pykmclib.cli` — Multi-format `pykmclib` CLI for YAML, TOML, and JSON runs and parameter sweeps.
- **Measured C++ & Python speedups** (bit-for-bit identical to upstream `_core`):
  - **1.22×–1.35×** faster bare and `OnTheFlyMSD` loops via C++ chunked stepping (`runSteps` / `runStepsWithMSD`).
  - **10.5×** faster `config.types()` and **24.1×** faster `config.type_indices()` NumPy queries.
  - **1.38×** faster `TimeAveragedComposition` runs and **2.65×** faster large-lattice initialization.
- **Scientific verification**: 7 runnable examples verified against exact theory or primary literature (Einstein diffusion, Onsager/Yang 2D Ising, Kehr–Kutner–Binder correlated 3D diffusion + ASEP drift, Langmuir isotherm, ZGB phase transitions, Reuter–Scheffler $\text{RuO}_2(110)$ catalysis, and Xu et al. *Science* 2023 CO-induced Cu clustering).

## Minimal Example

```python
import numpy as np
from pykmclib import (
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    OnTheFlyMSD,
)

cell = KMCUnitCell(
    cell_vectors=[[5.2, 0, 0], [0, 1, 0], [0, 0, 1]],
    basis_points=[[0, 0, 0]],
)
lattice = KMCLattice(
    cell, repetitions=(10, 1, 1), periodic=(True, False, False)
)
config = KMCConfiguration.from_uniform(
    lattice, default_type="A", overrides={5: "B"}, possible_types=["A", "B"]
)

processes = [
    KMCProcess.hop([-1, 0, 0], species="B", vacancy="A", rate_constant=1.5),
    KMCProcess.hop([+1, 0, 0], species="B", vacancy="A", rate_constant=1.5),
]
model = KMCLatticeModel(config, KMCInteractions(processes))
msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="B")

model.run(
    steps=200_000,
    dump_interval=50_000,
    analysis_interval=1,
    seed=2014,
    analysis=[msd],
    quiet=True,
)
print(f"t = {model.simulation_time:.2f}, steps = {model.steps_executed}")
```

## Where to Go Next

- [Installation](getting-started/installation.md) — install wheels via `pip`, `uv`, or `conda-forge`.
- [Quick Start](getting-started/quickstart.md) — build, run, and analyze your first simulation step by step.
- [User Guide](user-guide/architecture.md) — in-depth guides for lattices, custom rate calculators, analysis plugins, and performance tuning.
- [Scientific Examples](examples/index.md) — 7 validated models with equations, code, CLI sweeps, and figures.
- [API Reference](api/index.md) — auto-generated reference from typed Python sources.

## License & Citation

`pykmclib` is distributed strictly under **GNU General Public License version 3 only (`GPL-3.0-only`)**, matching upstream `leetmaa/KMCLib`. See [License & Citation](developer/license-and-citation.md) for citation BibTeX entries and license obligations.
