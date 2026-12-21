# Ising spin model with a custom rate calculator

The second example of the KMCLib manual, after the 2D Ising model that
introduced the rejection-free ("n-fold way") kinetic Monte Carlo algorithm.

Every site of a periodic square lattice carries a spin, up (`"U"`, `s = +1`)
or down (`"D"`, `s = -1`), with nearest-neighbour ferromagnetic Hamiltonian

```text
H = −(J / 2) ∑_{⟨i,j⟩} s_i s_j
```

Under this coupling convention (`J' = J / 2`), the Onsager critical
temperature is `k_B T_c / J = 1 / ln(1 + √2) ≈ 1.1346`. Flipping a spin
changes the energy by `ΔE = J · (aligned neighbours − opposite neighbours)`,
and the Metropolis flip rate is

```text
rate = min(1, exp(−ΔE / k_B T))
```

Starting from random spins at `k_B T / J = 1.0 < k_B T_c / J`, domains of
aligned spins coarsen until one phase fills the lattice.

## What it shows

- a custom *rate calculator* derived from `KMCRateCalculatorPlugin` with
  `cutoff()`, `cacheRates()`, and parameterized binding via
  `interactions.setRateCalculator(IsingRateCalculator, kbt_over_j=...)`;
- selecting a built-in C++ calculator by name (`"IsingTestCalculator"`);
- a custom `KMCAnalysisPlugin` (`SpinOrder`) that computes unbiased
  **residence-time-weighted** equilibrium averages (`analysis_interval=1`).

## Run

```bash
python ising.py                    # Python rate calculator, about 12 s
python ising.py --calculator cpp   # the same model with the built-in C++ calculator
python ising.py --plot             # also writes output/ising.png (needs matplotlib)
python ising.py --size 100         # the lattice of the KMCLib manual
python ising.py --help
```

The results go to `output/`: `order.data` (snapshot time series) and
`spins_final.txt` (final spins as `+1` / `-1`).

## Expected result

40 × 40 lattice, 10⁶ steps at `k_B T / J = 1.0`, default seed `2014`. Once a
single domain fills the lattice, the residence-time-weighted magnetisation and
fraction of aligned neighbour pairs match the exact infinite-lattice values of
Yang (1952) and Onsager (1944):

| | start | late (time-weighted) | exact, in equilibrium |
| --- | --- | --- | --- |
| `|magnetisation|` | 0.000 | **0.915** | 0.911 |
| aligned neighbour pairs | 0.512 | **0.938** | 0.936 |

![Snapshots of the spins and the two order parameters against time](ising.png)

### Residence-time weighting vs step averaging

In rejection-free kMC, states with more minority spins have a much larger total
escape rate and therefore shorter residence times `dt`. Averaging equally over
kMC steps over-samples excited states and biases `|M|` low (for example, by
~0.05 on a 10 × 10 lattice). `SpinOrder` avoids this bias by running with
`analysis_interval=1` and weighting every sampled state by its exact
single-step residence time `dt` until the very next jump.

### Python or C++ calculator

Both calculators produce the identical trajectory for the same seed at
`k_B T / J = 1.0`. Because `IsingRateCalculator.cacheRates()` returns `True`,
Python is called only once per distinct local spin environment and both run at
nearly the same speed.

## Command line

```bash
cd examples/ising
pykmclib --config-dir conf model=ising
pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
pykmclib --config-dir conf model=ising model.rate_calculator=IsingTestCalculator
```

[`conf/model/ising.yaml`](conf/model/ising.yaml) declares the Python calculator
using `_class_: ising.IsingRateCalculator`, so `kbt_over_j` can be overridden
or swept directly from the command line. Results are written to
`analysis_0_SpinOrder.txt`.

## References

- A. B. Bortz, M. H. Kalos and J. L. Lebowitz, *A new algorithm for Monte Carlo simulation of
  Ising spin systems*, J. Comput. Phys. 17 (1975) 10.
  DOI: [10.1016/0021-9991(75)90060-1](https://doi.org/10.1016/0021-9991(75)90060-1)
- M. Leetmaa and N. V. Skorodumova, Comput. Phys. Commun. 185 (2014) 2340.
  DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- L. Onsager, Phys. Rev. 65 (1944) 117. DOI: [10.1103/PhysRev.65.117](https://doi.org/10.1103/PhysRev.65.117)
- C. N. Yang, Phys. Rev. 85 (1952) 808. DOI: [10.1103/PhysRev.85.808](https://doi.org/10.1103/PhysRev.85.808)
