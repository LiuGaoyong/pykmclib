# Migration Guide

## Migrating from Upstream `KMCLib`

For almost all upstream KMCLib scripts, simply change the top-level import:

```python
# Before (upstream KMCLib)
from KMCLib import *

# After (pykmclib)
from pykmclib import (
    KMCUnitCell,
    KMCLattice,
    KMCConfiguration,
    KMCProcess,
    KMCInteractions,
    KMCControlParameters,
    KMCLatticeModel,
    OnTheFlyMSD,
)
```

### Notable Differences from Upstream KMCLib

- **No import banner**: `import pykmclib` is side-effect free on `stdout` (MPI is still initialized and finalized once automatically).
- **Silent runs**: pass `quiet=True` to `model.run(...)` instead of redirecting `sys.stdout` manually.
- **Public clock & inspection**: use `model.simulation_time`, `model.steps_executed`, `model.total_rate`, `config.type_counts()`, `config.type_names()`, and `config.type_indices()` instead of reaching into name-mangled private attributes.
- **Exact residence-time weighting**: prefer `TimeAveragedComposition` over step-averaged `Composition` for equilibrium coverages.

## Migrating from `pykmclib` 0.0.1 to 0.1.0

`v0.1.0` reorganized internal subpackages by functional responsibility while keeping the top-level `from pykmclib import ...` API 100% backward compatible.

| Old Path (`0.0.1`) | New Path (`0.1.0`) | Notes |
| :--- | :--- | :--- |
| `from pykmclib import ...` | `from pykmclib import ...` | **Unchanged** (recommended public entry point) |
| `pykmclib.Backend.Backend` | `pykmclib.core.backend.Backend` | Old `pykmclib.Backend` package removed |
| `pykmclib.Backend.Custom` | `pykmclib.core.backend.Custom` | Built-in C++ rate calculators |
| `pykmclib.Backend._backend` | `pykmclib.core.backend._backend` | Compiled pybind11 extension & `.pyi` stub |
| `pykmclib.CoreComponents.*`, `pykmclib.Analysis.*`, `pykmclib.Exceptions.*`, `pykmclib.PluginInterfaces.*`, `pykmclib.Utilities.*` | `pykmclib._core.<UpstreamSubpackage>.*` (mirror) or `pykmclib` / `pykmclib.{core,analysis,plugins,io}` (typed subclasses) | Upstream mirror isolated cleanly under `_core/` |
| `pykmclib/cli.py` + `pykmclib/conf/` | `pykmclib/cli/` (`app.py`, `__main__.py`, `conf/`) | `pykmclib` command, `python -m pykmclib.cli`, and `pykmclib.cli.site_types` remain 100% compatible |
| License `GPL-3.0-or-later` | **`GPL-3.0-only`** | Aligned strictly with upstream `leetmaa/KMCLib` |
