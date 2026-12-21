# Quick Start

Every lattice kMC simulation in `pykmclib` follows five clean steps:

1. **Geometry** — define a `KMCUnitCell` and repeat it into a `KMCLattice`.
2. **State** — populate each lattice site with a species in a `KMCConfiguration`.
3. **Events** — declare elementary transitions with `KMCProcess` and bundle them in `KMCInteractions`.
4. **Driver** — bind state and events into a `KMCLatticeModel`.
5. **Run & Observe** — run for a step count or physical time using built-in analysis plugins and breakers.

## Example: Langmuir Adsorption & Desorption

Let's simulate non-interacting gas molecules adsorbing on empty sites (`E -> A`, rate $k_{\text{ads}} = 2.0$) and desorbing (`A -> E`, rate $k_{\text{des}} = 1.0$) on a $20 \times 20$ square lattice. The exact equilibrium coverage is the Langmuir isotherm:

$$\theta_{\text{eq}} = \frac{K}{1 + K} = \frac{2}{3} \approx 0.6667, \quad K = \frac{k_{\text{ads}}}{k_{\text{des}}}$$

```python
from pykmclib import (
    EventCounter,
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    TimeAveragedComposition,
    TimeLimitBreaker,
)

# 1. Unit cell & 20x20 periodic square lattice
cell = KMCUnitCell(
    cell_vectors=[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    basis_points=[[0, 0, 0]],
)
lattice = KMCLattice(
    unit_cell=cell,
    repetitions=(20, 20, 1),
    periodic=(True, True, False),
)

# 2. Initial empty surface
config = KMCConfiguration.from_uniform(
    lattice=lattice,
    default_type="E",
    possible_types=["E", "A"],
)

# 3. Elementary processes (single-site reaction factory)
adsorb = KMCProcess.site_reaction("E", "A", rate_constant=2.0)
desorb = KMCProcess.site_reaction("A", "E", rate_constant=1.0)
interactions = KMCInteractions(processes=[adsorb, desorb])

# 4. Bind model & plugins
model = KMCLatticeModel(configuration=config, interactions=interactions)
comp = TimeAveragedComposition(time_interval=5.0)
counter = EventCounter(processes=[0], skip_steps=5_000)
breaker = TimeLimitBreaker(max_time=120.0, interval=20)

# 5. Run with shorthand parameters
model.run(
    steps=500_000,
    dump_interval=500_000,
    analysis_interval=1,
    seed=42,
    analysis=[comp, counter],
    breakers=[breaker],
    quiet=True,
)

means = comp.mean_coverages(skip_blocks=2)
sems = comp.std_errors(skip_blocks=2)
print(
    f"Stopped at t = {model.simulation_time:.2f} ({model.steps_executed} steps)"
)
print(f"Coverage A = {means['A']:.4f} +/- {sems['A']:.4f}  (exact 0.6667)")
print(f"Adsorption TOF = {counter.tof():.4f} site^-1 time^-1  (exact 0.6667)")
```

## Stepping Interactively

For exploratory work in notebooks or custom outer loops, you can also step a model directly and inspect its live state:

```python
print("Initial total rate:", model.total_rate)
t1 = model.step(10)
print(f"After 10 steps: t = {t1:.4f}, counts = {config.type_counts()}")
grid = config.type_indices(reshape=True)  # shape (20, 20, 1, 1), dtype int32
```

## Saving Trajectories

Pass a string or `pathlib.Path` to `trajectory_filename`. Parent directories are created automatically when using `Path`:

```python
from pathlib import Path

model.run(
    steps=10_000,
    dump_interval=1_000,
    seed=7,
    trajectory_filename=Path("output/traj.xyz"),
    trajectory_type="xyz",
    quiet=True,
)
```

!!! tip "Residence-Time Weighting"
    In rejection-free kMC, every step has a different waiting time $\Delta t \sim \text{Exp}(R_{\text{tot}})$. Always use `TimeAveragedComposition` with `analysis_interval=1` (rather than step-averaged `Composition`) when measuring equilibrium coverages or order parameters. See [Analysis & Breakers](../user-guide/analysis-and-breakers.md).
