# ZGB Model of CO Oxidation

The Ziff–Gulari–Barshad (ZGB) lattice model of irreversible CO oxidation exhibits two distinct non-equilibrium kinetic phase transitions as a function of the CO gas mole fraction $y \in (0, 1)$.

## Elementary Processes

On a periodic $40 \times 40$ square lattice (`"E"`, `"CO"`, `"O"`):

1. **CO adsorption**: $\text{E} \to \text{CO}$ with rate $y$.
2. **Dissociative $\text{O}_2$ adsorption**: $\text{E} + \text{E} \to \text{O} + \text{O}$ with rate $(1 - y)/2$ per distinct nearest-neighbour pair (`[1, 0, 0]` and `[0, 1, 0]`).
3. **Rapid $\text{CO}_2$ formation**: $\text{CO} + \text{O} \to \text{E} + \text{E}$ with rate $k_{\text{rxn}} = 1000$ along all four directions.

## Phase Diagram & Verification

$40 \times 40$ lattice, $10^5$ equilibration steps + $10^5$ measurement steps per $y$, using C++-fused `TimeAveragedComposition` and `EventCounter` (with custom `Poisoned` `KMCBreakerPlugin` stopping poisoned states cleanly):

| $y$ | $\theta_{\text{CO}}$ | $\theta_{\text{O}}$ | $\text{CO}_2$ Rate | Regime |
| ---: | ---: | ---: | ---: | :--- |
| 0.30–0.37 | 0.0000 | 1.0000 | 0.0000 | O poisoned |
| 0.39 | 0.0003 | 0.9510 | 0.0190 | Reactive (near $y_1 = 0.3874$; $y\theta_E = 0.0190$) |
| 0.44 | 0.0037 | 0.7616 | 0.1030 | Reactive |
| 0.50 | 0.0186 | 0.5779 | 0.2016 | Reactive (flux check: $y\theta_E = 0.2018$) |
| 0.52 | 0.0547 | 0.4641 | 0.2499 | Reactive (peak near $y_2 = 0.5256$) |
| 0.54–0.60 | 1.0000 | 0.0000 | 0.0000 | CO poisoned |

![ZGB coverages and CO2 production rate](../assets/figures/zgb.png)

!!! tip "Residence-Time Weighting vs Step Averaging in Stiff ZGB"
    Because $k_{\text{rxn}} = 1000 \gg 1$, every transient $\text{CO}-\text{O}$ pair lives only a tiny fraction of a typical adsorption step. Step-averaged `Composition` over-weights those pre-reaction states and inflates $\theta_{\text{CO}}$ by ~75% near $y_1$ (`0.0005` instead of `0.0003` at $y = 0.39$). Using `TimeAveragedComposition` removes this bias completely and restores exact steady-state flux balance $\text{TOF} = y\,\theta_E$.

Literature infinite-lattice transitions occur at $y_1 = 0.3874$ (continuous, Voigt & Ziff 1997) and $y_2 = 0.5256$ (first-order, Ziff & Brosilow 1992).

## Running the Example

```bash
# Standalone script (~30 s)
python examples/zgb/zgb.py --plot

# CLI sweep
cd examples/zgb
pykmclib -m --config-dir conf model=zgb model.interactions.y=0.35,0.45,0.50,0.55
```

## References

- R. M. Ziff, E. Gulari, and Y. Barshad, *Phys. Rev. Lett.* **56**, 2553 (1986). DOI: [10.1103/PhysRevLett.56.2553](https://doi.org/10.1103/PhysRevLett.56.2553)
- A. P. J. Jansen, *An Introduction to Kinetic Monte Carlo Simulations of Surface Reactions*, Springer (2012). DOI: [10.1007/978-3-642-29488-4](https://doi.org/10.1007/978-3-642-29488-4)
