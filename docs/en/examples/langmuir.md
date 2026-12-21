# Langmuir Adsorption

The canonical surface kinetics benchmark with an exact analytical isotherm: non-interacting molecules adsorb on empty sites (`E -> A`, rate $k_{\text{ads}}$) and desorb (`A -> E`, rate $k_{\text{des}}$) on a periodic $20 \times 20$ square lattice.

## Analytical Isotherm

$$\theta_{\text{eq}} = \frac{K}{1 + K}, \qquad K = \frac{k_{\text{ads}}}{k_{\text{des}}}$$

## Verification Results

$20 \times 20$ sites, $10^5$ steps per value of $K$, using exact residence-time-weighted block averages (`TimeAveragedCoverage` / `pykmclib.TimeAveragedComposition`):

| $K$ | Coverage (kMC) | Exact Langmuir | Deviation |
| ---: | :---: | ---: | ---: |
| 0.10 | $0.0911 \pm 0.0005$ | 0.0909 | $+0.0002$ |
| 0.25 | $0.1989 \pm 0.0009$ | 0.2000 | $-0.0011$ |
| 0.50 | $0.3334 \pm 0.0013$ | 0.3333 | $+0.0001$ |
| 1.00 | $0.5015 \pm 0.0014$ | 0.5000 | $+0.0015$ |
| 2.00 | $0.6691 \pm 0.0013$ | 0.6667 | $+0.0024$ |
| 4.00 | $0.7996 \pm 0.0009$ | 0.8000 | $-0.0004$ |
| 10.0 | $0.9099 \pm 0.0005$ | 0.9091 | $+0.0009$ |

![Langmuir coverage vs exact isotherm](../assets/figures/langmuir.png)

!!! tip "Why Time Weighting Matters Here"
    At $K = 0.1$ or $10$, step-averaged `Composition` shifts the measured coverage by $\sim \pm 0.001$ (twice the statistical standard error) because total escape rate varies with coverage. `TimeAveragedComposition` removes this bias completely.

## Running the Example

```bash
# Standalone script (~5 s)
python examples/langmuir/langmuir.py --plot

# Pure-YAML Hydra CLI sweep (runs from any directory)
pykmclib -m --config-dir examples/langmuir/conf model=langmuir adsorption_rate=0.1,1.0,10.0
```

## Reference

- I. Langmuir, *J. Am. Chem. Soc.* **40**, 1361 (1918). DOI: [10.1021/ja02242a004](https://doi.org/10.1021/ja02242a004)
