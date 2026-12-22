# 3D Vacancy Diffusion

Oxygen vacancies diffusing through a two-basis fluorite-structured oxide slab ($a = 2.782\text{ \AA}$, vacancy concentration $c = 0.40$), demonstrating three distinct transport regimes simultaneously along $x$, $y$, and $z$.

## Model Design

The unit cell has two basis sites:

- **Basis 0** `(0, 0, 0)`: oxygen sublattice holding `"O"` or vacancy `"V"` (mobile, 6 nearest neighbours).
- **Basis 1** `(0.5, 0.5, 0.5)`: static metal/dopant checkerboard (`"M"`, `"D"`, `"E"`).

| Axis | Boundary & Rates | Transport Regime |
| :--- | :--- | :--- |
| $x$ | Non-periodic slab between reflecting walls | Confined diffusion (MSD saturates) |
| $y$ | Periodic, symmetric rate $k = 1.0$ | Correlated tracer self-diffusion |
| $z$ | Periodic, biased $k_{\text{down}} = 1.1$, $k_{\text{up}} = 0.9$ | Diffusion + collective ASEP drift |

### Reflecting Wall Padding at $x = 0$

Because the metal basis point at $(0.5, 0.5, 0.5)$ lies at distance $\sqrt{3}/2 \approx 0.866 < 1.0$ from oxygen sites, the radius-1.0 hop matching shell includes 8 surrounding metal sites. Without padding, oxygen sites at $x = 0$ lack the four $x = -0.5$ metal neighbours and become a one-way trap. `build_configuration` pads $x = 0$ with an inert reflecting wall layer `"W"` on a $(\text{size}+1) \times \text{size} \times \text{size}$ grid (requiring even $\text{size} \ge 4$), giving every active oxygen layer $x = 1\dots\text{size}$ a complete 8-fold metal shell.

## Verification Results

$12^3$ active cells ($13 \times 12 \times 12$ with wall), 500,000 steps, seed `2014`:

| Quantity | kMC Simulation | Analytical Theory | Formula |
| :--- | ---: | ---: | :--- |
| MSD slope along $y$ ($\text{\AA}^2/\text{time}$) | **7.89** | **8.20** (bulk; uncorrelated: 9.29) | $2 k a^2 (1 - c) f_{\text{SC}}(c)$, $f_{\text{SC}}(0.4) = 0.883$ |
| Drift velocity $v_z$ ($\text{\AA}/\text{time}$) | **0.343** | **0.334** | $(k_{\text{down}} - k_{\text{up}})\, a\, (1 - c)$ |
| Ratio (long / short slope) along $x$ | **0.33** | $< 1$ | Confined between walls |

![3D vacancy MSD along x, y, and z](../assets/figures/diffusion_3d.png)

Along $y$, tagged-vacancy self-diffusion is reduced by backward-hop correlations ($f_{\text{SC}}(c) < 1$); `sc_correlation_factor` uses the closed-form Nakazato–Kitahara (1980) / Tahir-Kheli–Elliott (1983) formula ($f_{\text{SC}}(0.4) = 0.883$, matching Kehr, Kutner & Binder 1981 to ~1%; the finite 12-layer slab's two 5-coordinated walls slightly strengthen correlation relative to bulk). Meanwhile, collective drift along $z$ obeys the exact mean-field ASEP blocking factor $(1 - c)$, extracted via $\text{MSD}_z(t) - \text{MSD}_y(t) = (v_z t)^2$.

## Running the Example

```bash
# Standalone script (~30 s)
python examples/diffusion_3d/diffusion_3d.py --plot

# CLI parameter sweep
cd examples/diffusion_3d
pykmclib -m --config-dir conf model=diffusion_3d model.interactions.rate_constant_down=1.0,1.1,1.3
```

## References

- M. Leetmaa and N. V. Skorodumova, *Comput. Phys. Commun.* **185**, 2340 (2014). DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- K. Nakazato and K. Kitahara, *Prog. Theor. Phys.* **64**, 2261 (1980). DOI: [10.1143/PTP.64.2261](https://doi.org/10.1143/PTP.64.2261)
- K. W. Kehr, R. Kutner, and K. Binder, *Phys. Rev. B* **23**, 4931 (1981). DOI: [10.1103/PhysRevB.23.4931](https://doi.org/10.1103/PhysRevB.23.4931)
- R. A. Tahir-Kheli and R. J. Elliott, *Phys. Rev. B* **27**, 844 (1983). DOI: [10.1103/PhysRevB.27.844](https://doi.org/10.1103/PhysRevB.27.844)
