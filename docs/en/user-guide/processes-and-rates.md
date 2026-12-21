# Processes & Rate Calculators

Elementary events in `pykmclib` are described by `KMCProcess` (single occupancy) or `KMCBucketProcess` (multi-particle buckets) and combined into a `KMCInteractions` container, optionally paired with a custom `KMCRateCalculatorPlugin`.

## Defining Elementary Processes (`KMCProcess`)

### Convenience Factory Methods

For the three most common lattice kMC patterns, use the built-in classmethods:

```python
from pykmclib import KMCProcess

# 1. Single-site reaction (adsorption, desorption, spin flip)
adsorb = KMCProcess.site_reaction(
    "E", "CO", basis_sites=(0,), rate_constant=1.4e9
)

# 2. Nearest-neighbour hop/swap with automatic move_vectors for OnTheFlyMSD
hop_right = KMCProcess.hop(
    displacement=[1, 0, 0],
    species="A",
    vacancy="V",
    basis_sites=(0,),
    rate_constant=1.5,
    track_move=True,
)

# 3. Two-site reaction (dissociative adsorption or Langmuir-Hinshelwood reaction)
react_co2 = KMCProcess.pair_reaction(
    displacement=[0.5, 0.0, 0.0],
    before=("CO", "O"),
    after=("E", "E"),
    basis_sites=(0,),
    rate_constant=1.2e6,
)
```

### General Multi-Site Process

For arbitrary local geometries (e.g. specifying explicit blocking neighbours or multi-site patterns), use `KMCProcess(...)` directly:

```python
process = KMCProcess(
    coordinates=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
    elements_before=["A", "V", "*"],
    elements_after=["V", "A", "*"],
    move_vectors=[(0, [1, 0, 0]), (1, [-1, 0, 0])],
    basis_sites=[0],
    rate_constant=2.5,
)
```

!!! note "Counting Distinct Pairs Once"
    For symmetric two-site events such as $\text{O}_2$ dissociative adsorption (`E + E -> O + O`) on a square lattice, list only half of the bond vectors (`[1, 0, 0]` and `[0, 1, 0]`) so each undirected pair is matched once instead of twice. For asymmetric reactions (`CO + O -> E + E`), list all four directions (`±x`, `±y`).

## Bundling Interactions (`KMCInteractions`)

```python
from pykmclib import KMCInteractions

interactions = KMCInteractions(
    processes=[adsorb, hop_right, react_co2],
    implicit_wildcards=True,
)
```

Setting `implicit_wildcards=True` (the default) means unspecified sites inside the process cutoff radius match any species (`"*"`).

## Custom Rate Calculators (`KMCRateCalculatorPlugin`)

When transition rates depend on the local atomic environment (e.g. Ising neighbour interactions or a cluster-expansion Hamiltonian), subclass `KMCRateCalculatorPlugin`:

```python
import math
from pykmclib import KMCRateCalculatorPlugin


class IsingRateCalculator(KMCRateCalculatorPlugin):
    kbt_over_j: float = 1.0

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ) -> float:
        # coords is already a contiguous (N, 3) float64 NumPy array from C++
        s0 = 1 if types_before[0] == "U" else -1
        neighbors = sum(1 if sp == "U" else -1 for sp in types_before[1:])
        delta_e = 2.0 * s0 * neighbors
        return (
            rate_constant
            if delta_e <= 0.0
            else rate_constant * math.exp(-delta_e / self.kbt_over_j)
        )

    def cutoff(self) -> float:
        return 1.1  # include 1st nearest neighbours (distance 1.0)

    def cacheRates(self) -> bool:
        return True  # cache each unique local environment in C++!
```

### Parameter Binding Without Boilerplate

Upstream KMCLib instantiates rate calculators internally as `calculator_cls(configuration)` with no extra constructor arguments. `pykmclib` lets you pass parameters cleanly in three equivalent ways:

```python
# Option 1: directly in setRateCalculator
interactions.setRateCalculator(IsingRateCalculator, kbt_over_j=1.2)

# Option 2: derive a configured subclass
WarmIsing = IsingRateCalculator.configured(kbt_over_j=1.2)
interactions = KMCInteractions(processes=processes, rate_calculator=WarmIsing)

# Option 3: built-in C++ calculator by name
interactions.setRateCalculator("IsingTestCalculator")
```

### Rate Caching Rules

- Return `True` from `cacheRates()` whenever `rate()` depends **only** on `(coords, types_before, types_after, process_number)` — never on `global_coordinate` or simulation time. The C++ engine hashes each local environment and evaluates Python only once per unique configuration, running at near-C++ speed.
- If some process indices depend on position or external state (e.g. a spatially varying field), return those process indices from `excludeFromCaching()`.
- Even when `cacheRates()` is `False`, `pykmclib` passes a zero-boxing `(N, 3)` `float64` NumPy array built directly via `std::memcpy` in C++.
