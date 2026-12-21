# Command Line Interface (Hydra CLI)

`pykmclib` installs a [Hydra](https://hydra.cc)-powered `pykmclib` command (also invocable as `python -m pykmclib.cli`) for running declarative YAML models, overriding any parameter on the fly, and executing multi-run parameter sweeps.

## Basic Usage

```bash
# Run the packaged 1D diffusion example
pykmclib model=diffusion1d

# Override step count, RNG seed, and silence KMCLib progress banners
pykmclib model=diffusion1d control.number_of_steps=100000 control.seed=7 quiet=true

# Multi-run parameter sweep (-m / --multirun)
pykmclib -m model=diffusion1d control.seed=1,2,3

# Inspect the composed configuration without executing
pykmclib --cfg job model=diffusion1d
```

Every run writes its resolved configuration (`.hydra/`), optional trajectory, and UTF-8 analysis tables (`analysis_<index>_<PluginName>.txt`) into `outputs/<date>/<time>` (or `multirun/<date>/<time>/<job_num>` for sweeps).

## Three Ways to Declare a Model

### 1. Pure YAML

Declare every simulation component using Hydra `_target_` keys. Use `pykmclib.cli.site_types` to generate uniform site lists with index overrides:

```yaml
# @package _global_
model:
  configuration:
    _target_: pykmclib.KMCConfiguration
    lattice:
      _target_: pykmclib.KMCLattice
      unit_cell:
        _target_: pykmclib.KMCUnitCell
        cell_vectors: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        basis_points: [[0.0, 0.0, 0.0]]
      repetitions: [20, 20, 1]
      periodic: [true, true, false]
    types:
      _target_: pykmclib.cli.site_types
      default: E
      count: 400
    possible_types: [E, A]
  interactions:
    _target_: pykmclib.KMCInteractions
    implicit_wildcards: true
    processes:
      - _target_: pykmclib.KMCProcess
        coordinates: [[0.0, 0.0, 0.0]]
        elements_before: [E]
        elements_after: [A]
        basis_sites: [0]
        rate_constant: 2.0
      - _target_: pykmclib.KMCProcess
        coordinates: [[0.0, 0.0, 0.0]]
        elements_before: [A]
        elements_after: [E]
        basis_sites: [0]
        rate_constant: 1.0

control:
  number_of_steps: 100000
  dump_interval: 100000
  analysis_interval: 1
  seed: 42

analysis:
  - _target_: pykmclib.TimeAveragedComposition
    time_interval: 5.0
```

Run from any directory with `--config-dir`:

```bash
pykmclib --config-dir examples/langmuir/conf model=langmuir adsorption_rate=4.0
```

### 2. Local Python Modules + Parameterized Rate Calculators

The `pykmclib` entry point automatically prepends the current working directory (`""`) to `sys.path`, so YAML configs can directly import local helper functions and custom rate calculators without setting `PYTHONPATH=.`:

```yaml
model:
  configuration:
    _target_: ising.build_configuration
    size: 40
  interactions:
    _target_: ising.build_interactions
  rate_calculator:
    _class_: ising.IsingRateCalculator
    kbt_over_j: 1.0
```

```bash
cd examples/ising
pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
```

`model.rate_calculator` supports four forms:

| Form | Example | Resolution |
| :--- | :--- | :--- |
| Built-in C++ name | `IsingTestCalculator` | Looked up in `pykmclib.core.backend.Custom` |
| Dotted Python class | `ising.IsingRateCalculator` | Loaded with `hydra.utils.get_class` |
| `_class_` + parameters | `{_class_: ising.IsingRateCalculator, kbt_over_j: 1.1}` | Bound via `pykmclib.configure_rate_calculator` |
| `_target_` factory | `{_target_: mymod.make_rate_calc, temp: 600}` | Instantiated via `hydra.utils.instantiate` |

### 3. Upstream KMCLib-Style Scripts

```bash
pykmclib model=script configuration_script=config.py interactions_script=processes.py
```

Relative script paths are resolved against the directory from which `pykmclib` was launched.
