# CO Oxidation at $\text{RuO}_2(110)$

A first-principles heterogeneous catalysis benchmark reproducing K. Reuter and M. Scheffler, *Phys. Rev. B* **73**, 045433 (2006).

## Surface Geometry & DFT Kinetics

The rectangular surface unit cell ($6.43\text{ \AA} \times 3.12\text{ \AA}$) contains two distinct adsorption sites:

- **Basis 0 (`"br"`)**: bridge site.
- **Basis 1 (`"cus"`)**: coordinatively unsaturated site.

All 22 process kinds (36 directional `KMCProcess` entries) span nearly **30 orders of magnitude** in rate constants ($8 \times 10^{-21}\text{ s}^{-1}$ to $1.4 \times 10^9\text{ s}^{-1}$) derived directly from Table III DFT energies via statistical mechanics:

- **Adsorption**: impingement rate $k_{\text{ads}} = p A_{\text{st}} / \sqrt{2\pi m k_B T}$ ($A_{\text{st}} = 0.5 A_{\text{uc}}$).
- **Desorption**: exact detailed balance $k_{\text{des}} = k_{\text{ads}} \exp\!\big((E_b - \mu_{\text{gas}})/k_B T\big)$.
- **Diffusion & Reaction**: harmonic transition-state theory $f\,(k_B T / h)\exp(-\Delta E / k_B T)$ ($f = 1$ for hops, $f^{\text{des,TST}} = 0.5$ for $\text{CO}_2$ formation).

## Verification Results

$T = 600\text{ K}$, $p(\text{O}_2) = 1\text{ atm}$, $10 \times 10$ unit cells (200 sites), 250,000 equilibration + 250,000 measurement steps (10-block TOF standard errors):

| Condition ($600\text{ K}, 1\text{ atm O}_2, 7\text{ atm CO}$) | `pykmclib` | Reuter & Scheffler (2006) |
| :--- | ---: | ---: |
| Turnover frequency TOF ($\text{site}^{-1}\text{s}^{-1}$) | $(2.08 \pm 0.06) \times 10^4$ | $2.2 \times 10^4$ |
| Bridge occupation ($\text{O} / \text{CO}$) | $0.97 / 0.03$ | $0.94 / 0.06$ |
| CUS occupation ($\text{O} / \text{CO}$) | $0.23 / 0.76$ | $0.26 / 0.73$ |
| Share of $\text{CO}_{\text{cus}} + \text{O}_{\text{cus}}$ | 0.90 | 0.86 |
| Share of $\text{CO}_{\text{br}} + \text{O}_{\text{cus}}$ | 0.08 | 0.13 |

![RuO2(110) TOF and sublattice occupations vs p(CO)](../assets/figures/ruo2_co_oxidation.png)

!!! note "Ratio-Estimator Block Error Estimation"
    Near the active-state onset ($p(\text{CO}) = 4\text{ atm}$), surface-coverage fluctuations create correlated reaction bursts and cause equal-step blocks to span >20× different physical durations $\Delta t_b$. Using the exact delta-method ratio-estimator standard error for $\sum N_b / (S \sum \Delta t_b)$ yields an unbiased TOF uncertainty ($\pm 2.5 \times 10^2$), avoiding both the understated naive Poisson bound ($\pm 29$) and the distorted unweighted per-block rate variance ($\pm 8.3 \times 10^2$).

## Running the Example

```bash
# Full p(CO) pressure scan (~1 min)
python examples/ruo2_co_oxidation/ruo2_co_oxidation.py --plot

# Single pressure point
python examples/ruo2_co_oxidation/ruo2_co_oxidation.py --p-co 7 --steps 1000000

# CLI sweep
cd examples/ruo2_co_oxidation
pykmclib -m --config-dir conf model=ruo2_co_oxidation model.interactions.p_co=2,7,15
```

## References

- K. Reuter and M. Scheffler, *Phys. Rev. B* **73**, 045433 (2006). DOI: [10.1103/PhysRevB.73.045433](https://doi.org/10.1103/PhysRevB.73.045433)
- M. Andersen, C. Panosetti, and K. Reuter, *Front. Chem.* **7**, 202 (2019). DOI: [10.3389/fchem.2019.00202](https://doi.org/10.3389/fchem.2019.00202)
