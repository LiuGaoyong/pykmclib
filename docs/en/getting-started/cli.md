# Command Line Interface (CLI)

`pykmclib` installs a lightweight `pykmclib` command (also invocable as `python -m pykmclib.cli`) for running declarative **YAML**, **TOML**, and **JSON** simulations, overriding any parameter on the fly, and executing multi-run parameter sweeps—powered by `PyYAML` (with YAML 1.2 Core Schema scalar resolution), stdlib `tomllib` (`tomli` on Python 3.10), and stdlib `json`.

## Basic Usage

```bash
# Run the packaged 1D diffusion example
pykmclib model=diffusion1d

# Override step count, RNG seed, and silence KMCLib progress banners
pykmclib model=diffusion1d control.number_of_steps=100000 control.seed=7 quiet=true

# Run directly from a standalone YAML, TOML, or JSON config file
pykmclib -c simulation.toml -o ./run_out
pykmclib simulation.json control.seed=7

# Multi-run parameter sweep (-m / --multirun)
pykmclib -m model=diffusion1d control.seed=1,2,3

# Inspect the composed, interpolated configuration without executing
pykmclib --print-config model=diffusion1d
```

Every run writes its resolved configuration snapshot (`.pykmclib/config.yaml`), optional trajectory, and UTF-8 analysis tables (`analysis_<index>_<PluginName>.txt`) into `outputs/<date>/<time>` (or `multirun/<date>/<time>/<job_num>` for sweeps, or the directory given via `-o` / `--output-dir` / `output_dir=...`; legacy `hydra.run.dir=...` and `hydra.sweep.dir=...` overrides remain accepted as aliases).

## Supported Configuration Formats

All three formats share the same schema (`model`, `control`, `trajectory`, `analysis`, `breakers`, `quiet`, `mpi`), `${key}` / `${a.b}` variable interpolation, and `_target_` / `_class_` instantiation:

=== "YAML (`.yaml` / `.yml`)"

    YAML uses YAML 1.2 Core Schema rules, so chemical species such as `NO` or `ON` remain strings (not booleans) and scientific notation such as `1e5` or `1e-5` parses as `float`:

    ```yaml
    adsorption_rate: 2.0
    desorption_rate: 1.0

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
        possible_types: [E, NO]
      interactions:
        _target_: pykmclib.KMCInteractions
        implicit_wildcards: true
        processes:
          - _target_: pykmclib.KMCProcess
            coordinates: [[0.0, 0.0, 0.0]]
            elements_before: [E]
            elements_after: [NO]
            basis_sites: [0]
            rate_constant: ${adsorption_rate}
          - _target_: pykmclib.KMCProcess
            coordinates: [[0.0, 0.0, 0.0]]
            elements_before: [NO]
            elements_after: [E]
            basis_sites: [0]
            rate_constant: ${desorption_rate}

    control:
      number_of_steps: 100000
      dump_interval: 100000
      analysis_interval: 1
      seed: 42

    analysis:
      - _target_: pykmclib.TimeAveragedComposition
        time_interval: 5.0
    ```

=== "TOML (`.toml`)"

    TOML has no `null` literal: simply omit optional keys (such as `seed`, `trajectory.filename`, or `rate_calculator`) to keep their default `None` values, or set `trajectory.filename = ""` / `analysis = []`. Place top-level keys (`quiet`, `mpi`, variables) before the first `[table]` header:

    ```toml
    adsorption_rate = 2.0
    desorption_rate = 1.0
    quiet = true

    [model.configuration]
    _target_ = "pykmclib.KMCConfiguration"
    possible_types = ["E", "NO"]

    [model.configuration.lattice]
    _target_ = "pykmclib.KMCLattice"
    repetitions = [20, 20, 1]
    periodic = [true, true, false]

    [model.configuration.lattice.unit_cell]
    _target_ = "pykmclib.KMCUnitCell"
    cell_vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    basis_points = [[0.0, 0.0, 0.0]]

    [model.configuration.types]
    _target_ = "pykmclib.cli.site_types"
    default = "E"
    count = 400
    overrides = { "0" = "NO" }

    [model.interactions]
    _target_ = "pykmclib.KMCInteractions"
    implicit_wildcards = true

    [[model.interactions.processes]]
    _target_ = "pykmclib.KMCProcess"
    coordinates = [[0.0, 0.0, 0.0]]
    elements_before = ["E"]
    elements_after = ["NO"]
    basis_sites = [0]
    rate_constant = "${adsorption_rate}"

    [[model.interactions.processes]]
    _target_ = "pykmclib.KMCProcess"
    coordinates = [[0.0, 0.0, 0.0]]
    elements_before = ["NO"]
    elements_after = ["E"]
    basis_sites = [0]
    rate_constant = "${desorption_rate}"

    [control]
    number_of_steps = 100000
    dump_interval = 100000
    analysis_interval = 1
    seed = 42

    [[analysis]]
    _target_ = "pykmclib.TimeAveragedComposition"
    time_interval = 5.0
    ```

=== "JSON (`.json`)"

    ```json
    {
      "adsorption_rate": 2.0,
      "desorption_rate": 1.0,
      "model": {
        "configuration": {
          "_target_": "pykmclib.KMCConfiguration",
          "lattice": {
            "_target_": "pykmclib.KMCLattice",
            "unit_cell": {
              "_target_": "pykmclib.KMCUnitCell",
              "cell_vectors": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
              "basis_points": [[0.0, 0.0, 0.0]]
            },
            "repetitions": [20, 20, 1],
            "periodic": [true, true, false]
          },
          "types": {
            "_target_": "pykmclib.cli.site_types",
            "default": "E",
            "count": 400,
            "overrides": {"0": "NO"}
          },
          "possible_types": ["E", "NO"]
        },
        "interactions": {
          "_target_": "pykmclib.KMCInteractions",
          "implicit_wildcards": true,
          "processes": [
            {
              "_target_": "pykmclib.KMCProcess",
              "coordinates": [[0.0, 0.0, 0.0]],
              "elements_before": ["E"],
              "elements_after": ["NO"],
              "basis_sites": [0],
              "rate_constant": "${adsorption_rate}"
            },
            {
              "_target_": "pykmclib.KMCProcess",
              "coordinates": [[0.0, 0.0, 0.0]],
              "elements_before": ["NO"],
              "elements_after": ["E"],
              "basis_sites": [0],
              "rate_constant": "${desorption_rate}"
            }
          ]
        },
        "rate_calculator": null
      },
      "control": {
        "number_of_steps": 100000,
        "dump_interval": 100000,
        "analysis_interval": 1,
        "seed": 42
      },
      "analysis": [
        {
          "_target_": "pykmclib.TimeAveragedComposition",
          "time_interval": 5.0
        }
      ]
    }
    ```

Run from any directory either directly (`-c`) or via `--config-dir` (which resolves `model/<name>.{yaml,yml,toml,json}` automatically):

```bash
pykmclib --config-dir examples/langmuir/conf model=langmuir adsorption_rate=4.0
pykmclib -c simulation.toml adsorption_rate=4.0 -o ./out
```

## Local Python Modules & Parameterized Rate Calculators

The `pykmclib` entry point automatically prepends the current working directory (`""`) to `sys.path`, so configs can directly import local helper functions and custom rate calculators without setting `PYTHONPATH=.`:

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
| Dotted Python class | `ising.IsingRateCalculator` | Loaded with `pykmclib.cli.config.resolve_dotted` |
| `_class_` + parameters | `{_class_: ising.IsingRateCalculator, kbt_over_j: 1.1}` | Bound via `pykmclib.configure_rate_calculator` |
| `_target_` factory | `{_target_: mymod.make_rate_calc, temp: 600}` | Instantiated via `pykmclib.cli.config.instantiate` |

## Upstream KMCLib-Style Scripts

```bash
pykmclib model=script configuration_script=config.py interactions_script=processes.py
```

Relative script paths are resolved against the directory from which `pykmclib` was launched.
