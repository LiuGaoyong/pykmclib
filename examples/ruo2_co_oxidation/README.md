# CO oxidation at RuO₂(110)

A first-principles kinetic Monte Carlo model from the literature reproduced
with `pykmclib`: K. Reuter and M. Scheffler, *Phys. Rev. B* **73**, 045433
(2006).

## The model

The surface consists of alternating rows of bridge (`"br"`) and coordinatively
unsaturated (`"cus"`) sites. One surface unit cell (`6.43 Å × 3.12 Å`) holds
one site of each kind:

```text
   br   cus   br   cus          each site: empty ("E"), "O", or "CO"
    |    |    |    |
   br   cus   br   cus          neighbours: two along the same row,
    |    |    |    |            two in the adjacent rows on either side
   br   cus   br   cus
```

All 22 process types (36 directional `KMCProcess` entries; the paper counts 26
by including negligible CO₂ re-adsorption) use the exact DFT binding energies,
diffusion barriers, and reaction barriers from Table III of Reuter & Scheffler
(2006), at `T = 600 K`, `p(CO) = 7 atm`, `p(O₂) = 1 atm`:

| process | on / between | rate constant (s⁻¹) |
| ------- | ------------ | ------------------- |
| CO adsorption | `br`, `cus` | 1.4 × 10⁹ |
| CO desorption | `br` / `cus` | 5.5 × 10⁴ / 1.8 × 10⁷ |
| O₂ adsorption on an empty pair | `br-br`, `br-cus`, `cus-cus` | 1.9 × 10⁸ |
| O₂ desorption | `br-br` / `br-cus` / `cus-cus` | 8.0 × 10⁻²¹ / 6.7 × 10⁻¹⁰ / 56 |
| CO hop | `br→br` / `br→cus` / `cus→br` / `cus→cus` | 1.1 × 10⁸ / 0.45 / 150 / 0.066 |
| O hop | `br→br` / `br→cus` / `cus→br` / `cus→cus` | 1.6 × 10⁷ / 6.0 × 10⁻⁷ / 5.0 × 10⁴ / 0.45 |
| CO + O → CO₂ | `CO br + O br` / `CO br + O cus` / `CO cus + O br` / `CO cus + O cus` | 1.6 / 1.2 × 10⁶ / 520 / 1.7 × 10⁵ |

Rate expressions verified against Section II.B and Table III of the paper:

- **Adsorption**: impingement rate `p A_st / √(2π m k_B T)` with active area
  `A_st = 0.5 A_uc` for each CO site and for each O₂ site pair (`br-br`,
  `br-cus`, `cus-cus`), barrierless (`S̃ = 1`).
- **Desorption**: detailed balance `k_des = k_ads · exp((E_b − μ_gas) / k_B T)`,
  where `μ_gas` is computed for an ideal rigid-rotor harmonic-oscillator gas
  (giving `μ_O(1 atm) = −0.27, −0.61, −1.10 eV` at `300, 600, 1000 K`, matching
  Table I of Reuter & Scheffler 2001).
- **Diffusion and reaction**: `f · (k_B T / h) · exp(−ΔE / k_B T)` with
  `f = 1` for hops and `f^des,TST = 0.5` for CO₂ formation reactions.

## What it shows

- a two-basis surface lattice with processes connecting unlike sublattices;
- rate constants spanning nearly 30 orders of magnitude derived directly from
  DFT energies and statistical mechanics;
- `TurnoverFrequency`: counting CO₂ events by reaction pathway with
  **block-averaged** standard error estimation;
- `SiteOccupation`: unbiased single-step residence-time-weighted sublattice
  occupations.

## Run

```bash
python ruo2_co_oxidation.py                     # scan of p(CO), about 1 min
python ruo2_co_oxidation.py --plot              # also writes output/ruo2_co_oxidation.png (needs matplotlib)
python ruo2_co_oxidation.py --p-co 7 --steps 1000000
python ruo2_co_oxidation.py --help
```

The results go to `output/scan.data`.

## Expected result

600 K, 1 atm O₂, 10 × 10 unit cells (200 sites). Each run starts from
O-covered bridge rows and empty cus rows, runs 250 000 steps to adapt and
250 000 steps to measure (divided into 10 equal-step blocks for the TOF
standard error):

| p(CO) (atm) | TOF (site⁻¹ s⁻¹) | O on br | CO on br | O on cus | CO on cus | share of CO cus + O cus |
| ----------- | ---------------- | ------- | -------- | -------- | --------- | ----------------------- |
| 1 | 14.0 ± 0.6 | 1.000 | 0.000 | 1.000 | 0.000 | 0.99 |
| 2 | 48.6 ± 5.2 | 1.000 | 0.000 | 0.999 | 0.001 | 0.99 |
| 4 | (8.6 ± 2.5) × 10² | 0.999 | 0.001 | 0.953 | 0.046 | 0.96 |
| 7 | (2.08 ± 0.06) × 10⁴ | 0.968 | 0.032 | 0.231 | 0.759 | 0.90 |
| 10 | (1.38 ± 0.08) × 10⁴ | 0.913 | 0.087 | 0.121 | 0.871 | 0.79 |
| 15 | (7.47 ± 0.66) × 10³ | 0.853 | 0.147 | 0.036 | 0.958 | 0.81 |
| 25 | (2.78 ± 0.45) × 10³ | 0.893 | 0.107 | 0.011 | 0.984 | 0.67 |

![Turnover frequency and site occupations against the CO pressure](ruo2_co_oxidation.png)

Comparison at the most active conditions (`600 K`, `1 atm O₂`, `7 atm CO`):

| 600 K, 1 atm O₂, 7 atm CO | this example | Reuter & Scheffler (2006) |
| ------------------------- | ------------ | ------------------------- |
| TOF (site⁻¹ s⁻¹) | 2.1 × 10⁴ | 2.2 × 10⁴ |
| bridge sites: O / CO | 0.97 / 0.03 | 0.94 / 0.06 |
| cus sites: O / CO | 0.23 / 0.76 | 0.26 / 0.73 |
| share of CO cus + O cus | 0.90 | 0.86 |
| share of CO br + O cus | 0.08 | 0.13 |

Notes when interpreting the scan:

- **Correlated fluctuations and ratio-estimator block errors**: reaction events
  are correlated through surface-coverage fluctuations rather than independent
  Poisson counts, and equal-step blocks span widely varying physical times
  `Δt_b` (by >20× near the active-state onset at `p(CO) = 4 atm`).
  `TurnoverFrequency.tof_error()` therefore uses the exact delta-method
  ratio-estimator standard error for `∑ N_b / (S ∑ Δt_b)`, yielding
  `±2.5 × 10²` at `4 atm` (neither understating uncertainty like naive Poisson
  `±29` nor distorting it via unweighted per-block rate variance `±8.3 × 10²`).
- **Slow bridge rows**: oxygen leaves bridge sites primarily via
  `CO cus + O br` (`520 s⁻¹`), whereas `CO cus` desorbs at `1.8 × 10⁷ s⁻¹`.
  500 000 steps span less than a millisecond at `p(CO) >= 7 atm`, shorter than
  the ~0.1 s induction period noted in the paper, so bridge occupations at
  `10–25 atm` still carry memory of the initial state (`--bridge CO` shows the
  CO-covered branch).

## Command line

```bash
cd examples/ruo2_co_oxidation
pykmclib --config-dir conf model=ruo2_co_oxidation
pykmclib -m --config-dir conf model=ruo2_co_oxidation model.interactions.p_co=2,7,15
```

Each run writes `analysis_0_TurnoverFrequency.txt` and
`analysis_1_SiteOccupation.txt` (both skipping the first 250 000 steps).

## References

- K. Reuter and M. Scheffler, *First-principles kinetic Monte Carlo simulations for
  heterogeneous catalysis: Application to the CO oxidation at RuO₂(110)*,
  Phys. Rev. B 73 (2006) 045433.
  DOI: [10.1103/PhysRevB.73.045433](https://doi.org/10.1103/PhysRevB.73.045433)
- K. Reuter and M. Scheffler, *Composition, structure, and stability of RuO₂(110) as a function
  of oxygen pressure*, Phys. Rev. B 65 (2001) 035406.
  DOI: [10.1103/PhysRevB.65.035406](https://doi.org/10.1103/PhysRevB.65.035406)
- M. Andersen, C. Panosetti and K. Reuter, *A practical guide to surface kinetic Monte Carlo
  simulations*, Front. Chem. 7 (2019) 202 (section 6.1).
  DOI: [10.3389/fchem.2019.00202](https://doi.org/10.3389/fchem.2019.00202)
- M. J. Hoffmann, S. Matera and K. Reuter, *kmos: A lattice kinetic Monte Carlo framework*,
  Comput. Phys. Commun. 185 (2014) 2138.
  DOI: [10.1016/j.cpc.2014.04.003](https://doi.org/10.1016/j.cpc.2014.04.003)
