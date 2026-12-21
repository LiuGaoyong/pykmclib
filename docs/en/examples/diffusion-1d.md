# 1D Tracer Diffusion

Adapted from the first example of the KMCLib manual: a single `"B"` particle performing an unbiased continuous-time random walk in a sea of `"A"` particles on a periodic 10-site chain ($a = 5.2\text{ \AA}$, hop rate $k = 1.5$ per direction).

## Analytical Theory

For an unbiased 1D continuous-time random walk sampled at jump epochs (the Palm distribution), the mean square displacement is exactly linear in time lag $t$:

$$\text{MSD}(t) = 2 k a^2 t + a^2, \qquad D = k a^2 = 40.56\text{ \AA}^2/\text{time}$$

The constant offset $+a^2$ arises because every sampled interval begins and ends on a jump epoch, adding one guaranteed jump beyond the $2kt$ Poisson hops expected inside duration $t$.

## Verification Results

Default seed `2014`, $10^6$ steps (`analysis_interval=1`):

| Quantity | Exact Theory | kMC Simulation |
| :--- | ---: | ---: |
| Slope ($\text{\AA}^2/\text{time}$) | 81.12 | 80.41 |
| Intercept ($\text{\AA}^2$) | 27.04 | 27.40 |
| Diffusion coefficient $D$ ($\text{\AA}^2/\text{time}$) | 40.56 | 40.20 |

![1D diffusion MSD vs exact theory](../assets/figures/diffusion_1d.png)

!!! note "Accurate Fitting"
    1. Always set `analysis_interval=1` when using `OnTheFlyMSD`; skipping steps distorts short-lag bins.
    2. Because `OnTheFlyMSD` estimates bin errors proportionally to the measured value, the example script weights its linear least-squares fit using the model proportionality $t + 1/(2k)$ to avoid downward fluctuation bias.

## Running the Example

```bash
# Standalone script (~5 s)
python examples/diffusion_1d/diffusion_1d.py --plot

# Packaged Hydra CLI model
pykmclib model=diffusion1d control.number_of_steps=200000 control.seed=2014
```

## References

- M. Leetmaa and N. V. Skorodumova, *Comput. Phys. Commun.* **185**, 2340 (2014). DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- M. Leetmaa and N. V. Skorodumova, *Comput. Phys. Commun.* **191**, 119 (2015). DOI: [10.1016/j.cpc.2015.02.006](https://doi.org/10.1016/j.cpc.2015.02.006)
