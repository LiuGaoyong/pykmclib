# 2D Ising Spin Model

The classic rejection-free ("n-fold way", Bortz–Kalos–Lebowitz 1975) 2D Ising model on a periodic square lattice, demonstrating custom Python rate calculators (`KMCRateCalculatorPlugin`), rate caching, built-in C++ calculators, and residence-time-weighted equilibrium averages.

## Model & Exact Critical Behaviour

Each site carries spin `"U"` ($s_i = +1$) or `"D"` ($s_i = -1$) under the nearest-neighbour ferromagnetic Hamiltonian:

$$H = -\frac{J}{2} \sum_{\langle i,j \rangle} s_i s_j, \qquad \frac{k_B T_c}{J} = \frac{1}{\ln(1 + \sqrt{2})} \approx 1.1346$$

Flipping a spin changes energy by $\Delta E = J\,(n_{\text{aligned}} - n_{\text{opposite}})$ with Metropolis rate:

$$r = \min\!\left(1,\, \exp\!\left(-\frac{\Delta E}{k_B T}\right)\right)$$

## Verification Results

$40 \times 40$ square lattice, $10^6$ steps at $k_B T / J = 1.0 < k_B T_c / J$, seed `2014`:

| Observable | Start | Late (Residence-Time-Weighted) | Exact Infinite-Lattice (Onsager / Yang) |
| :--- | ---: | ---: | ---: |
| $|M|$ (magnetisation) | 0.000 | **0.915** | 0.911 |
| Aligned neighbour pair fraction | 0.512 | **0.938** | 0.936 |

![Ising spin snapshots and order parameters](../assets/figures/ising.png)

### Key Insights

- **Residence-time weighting**: minority spins flip much faster than bulk spins, making excited states shorter-lived. `SpinOrder` runs at `analysis_interval=1` and weights every snapshot by its exact single-step residence time $\Delta t$, eliminating step-averaging bias.
- **Python vs C++ calculator**: because `IsingRateCalculator.cacheRates()` returns `True`, Python is evaluated only once per unique 5-site neighbourhood, matching the built-in `"IsingTestCalculator"` trajectory bit-for-bit at nearly identical speed.

## Running the Example

```bash
# Python custom rate calculator (~12 s)
python examples/ising/ising.py --plot

# Built-in C++ calculator
python examples/ising/ising.py --calculator cpp

# Hydra CLI temperature sweep
cd examples/ising
pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
```

## References

- A. B. Bortz, M. H. Kalos, and J. L. Lebowitz, *J. Comput. Phys.* **17**, 10 (1975). DOI: [10.1016/0021-9991(75)90060-1](https://doi.org/10.1016/0021-9991(75)90060-1)
- L. Onsager, *Phys. Rev.* **65**, 117 (1944). DOI: [10.1103/PhysRev.65.117](https://doi.org/10.1103/PhysRev.65.117)
- C. N. Yang, *Phys. Rev.* **85**, 808 (1952). DOI: [10.1103/PhysRev.85.808](https://doi.org/10.1103/PhysRev.85.808)
