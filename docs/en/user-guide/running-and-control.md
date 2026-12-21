# Running & Control

`KMCLatticeModel` drives the Gillespie / Bortz–Kalos–Lebowitz (BKL) continuous-time Monte Carlo loop, manages random number generation, writes trajectories, and coordinates analysis and breaker plugins.

## Control Parameters & Shorthand `run()`

You can either construct a `KMCControlParameters` object explicitly (100% compatible with upstream KMCLib) or pass shorthand keyword arguments directly to `model.run(...)`:

=== "Shorthand `run()`"

    ```python
    model.run(
        steps=100_000,
        dump_interval=10_000,
        analysis_interval=1,
        seed=42,
        quiet=True,
    )
    ```

=== "Explicit `KMCControlParameters`"

    ```python
    from pykmclib import KMCControlParameters

    ctrl = KMCControlParameters(
        number_of_steps=100_000,
        dump_interval=10_000,
        analysis_interval=1,
        seed=42,
        rng_type="MT",
    )
    model.run(control_parameters=ctrl, quiet=True)
    ```

Passing both `control_parameters` and shorthand parameters raises `pykmclib.Error` to prevent ambiguous configuration.

### Supported RNG Algorithms

| `rng_type` | C++ Generator | Notes |
| :--- | :--- | :--- |
| `"MT"` (default) | `std::mt19937` | Fast, deterministic with `seed` |
| `"MINSTD"` | `std::minstd_rand` | Minimal standard LCG |
| `"RANLUX24"` | `std::ranlux24` | High-quality lagged Fibonacci |
| `"RANLUX48"` | `std::ranlux48` | 48-bit high-quality generator |
| `"DEVICE"` | `std::random_device` | Non-deterministic hardware/OS entropy |

## Runtime Diagnostics & Interactive Stepping

`KMCLatticeModel` exposes safe, read-only diagnostics without touching private attributes:

```python
print(model.simulation_time)  # current kMC clock (0.0 before running)
print(
    model.steps_executed
)  # cumulative steps taken across run() / step() calls
print(model.available_sites)  # total matching process sites right now
print(model.total_rate)  # total escape rate R_tot (0.0 if jammed/no events)
```

Advance the simulation interactively by `n` steps with `model.step(n)`:

```python
t = model.step(50)  # executes 50 steps inside C++ and returns simulation_time
```

## Multi-Stage Continued Runs

Calling `model.run(...)` multiple times on the same `KMCLatticeModel` continues seamlessly from the current configuration and `model.simulation_time`:

```python
# Stage 1: Equilibration (no analysis overhead)
model.run(steps=100_000, dump_interval=100_000, seed=1, quiet=True)

# Stage 2: Production measurement
model.run(
    steps=100_000,
    dump_interval=100_000,
    analysis_interval=1,
    seed=2,
    analysis=[comp, counter],
    quiet=True,
)
```

To switch processes between stages (for example, turning off step-edge adatom ejection while keeping the relaxed surface, as in [CO-Induced Cu Clustering](../examples/co-induced-clustering.md)), construct a new `KMCLatticeModel(configuration=config, interactions=stage2_interactions)` using the same `KMCConfiguration` object.

## Trajectories & Output Control

- **`trajectory_type="lattice"`** (default): Python script snapshots of site species.
- **`trajectory_type="xyz"`**: Standard XYZ coordinates readable by OVITO, ASE, and VMD.
- **`dump_time_interval`**: Save snapshots at equidistant simulation-time intervals instead of fixed step intervals.
- **`pathlib.Path`**: When `trajectory_filename` is a `Path`, parent directories are created automatically.
- **`quiet=True`**: Silences `KMCLib:` progress banners written to `stdout` (also available as the `suppress_output()` context manager).
