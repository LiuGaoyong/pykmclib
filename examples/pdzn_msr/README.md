# Methanol steam reforming (MSR) on PdZn(111)

Reproduction of the comparative mean-field microkinetic model (MF-MKM) and
kinetic Monte Carlo (`ads-kMC` and `log-kMC`) study of methanol steam reforming
on periodic hexagonal PdZn(111):

> Y. Jiang, Y. Huang, H. Guo, H. Zhu, and Z.-X. Chen,
> *"Comparative simulations of methanol steam reforming on PdZn alloy using
> kinetic Monte Carlo and mean-field microkinetic model,"*
> **J. Chem. Phys.** **161**, 024701 (2024).
> DOI: [10.1063/5.0206139](https://doi.org/10.1063/5.0206139)

## What is included

- **[pdzn_msr.py](pdzn_msr.py)** — Standalone Python driver implementing:
  - All 28 elementary steps from Table I (23 reversible surface reactions
    `R1–R23` and 5 adsorption/desorption steps `R24–R28`) across 16 lattice
    states (`E` for empty site `*` + 15 surface adsorbates) at $P = 1\text{ atm}$,
    $\text{CH}_3\text{OH}:\text{H}_2\text{O} = 1:2$, $T = 423\text{–}623\text{ K}$.
  - Pure-NumPy steady-state MF-MKM solver and analytical implicit-function
    Campbell Degree of Rate Control (DRC) calculator ($\sum_i X_{\text{RC},i} = 1$).
  - Native `pykmclib` `ads-kMC` (`--diffusion-mode hop`, default, C++-fused
    `TimeAveragedComposition` & `EventCounter`) with equilibrium-preserving
    quasi-equilibrium scaling ($K_i = k_{f,i}/k_{b,i}$ conserved), plus
    `--diffusion-mode redistribute` (native C++ post-step 5% adsorbate
    redistribution via `pykmclib.RandomRedistribution`) and
    Guerrero–Wolf `log-kMC` comparison.
  - SI Section S2 / Table SI three-step `ads-kMC` scaling benchmark.
- **[pdzn_msr.ipynb](pdzn_msr.ipynb)** — Pre-executed Jupyter notebook with
  complete references and clickable DOI links, full 28-step kinetic tables,
  core simulation parameter tables, quantitative comparison tables, and all
  reproduced figures embedded inline.
- **[conf/model/pdzn_msr.yaml](conf/model/pdzn_msr.yaml)** — `pykmclib` CLI
  configuration supporting single-point runs and `-m` temperature sweeps.

## Running

```bash
# Full reproduction across 423-623 K + SI Table SI benchmark + figures
cd examples/pdzn_msr
python pdzn_msr.py --plot --compare-redistribute

# Quick single-temperature run via the pykmclib CLI
pykmclib --config-dir conf model=pdzn_msr
pykmclib -m --config-dir conf model=pdzn_msr model.interactions.temperature=423,523,623
```

## Reproduced summary (`30 x 30` hexagonal lattice, 2,000,000 steps/T)

| $T$ (K) | `*` MKM / `pykmclib` (%) | `OH*` MKM / `pykmclib` (%) | `OH*` Paper Table II (%) | $\text{CO}_2$ Sel. MKM / `pykmclib` (%) | Paper `ads-kMC` Sel. (%) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 423 | 88.62 / 76.37 | 9.41 / 21.68 | 9.25 / 20.90 | 99.99 / 99.50 | 100.0 |
| 473 | 97.67 / 92.44 | 1.94 / 7.01 | 1.92 / 6.61 | 99.58 / 91.92 | 99.5 |
| 523 | 99.52 / 97.68 | 0.38 / 2.07 | 0.39 / 0.92 | 76.97 / 74.25 | 70.1 |
| 573 | 99.87 / 99.21 | 0.09 / 0.64 | 0.09 / 0.14 | 12.94 / 25.00 | 10.0 |
| 623 | 99.95 / 99.61 | 0.02 / 0.30 | 0.02 / 0.03 | 1.63 / 8.89 | 0.4 |

Native C++ `RandomRedistribution(fraction=0.05, interval=1, mode="adsorbates", empty_species="E")` at 523 K (`300,000` steps) yields `* = 98.55%` and `OH* = 0.94%` (matching Paper Table II `99.00%` / `0.92%`).

## Key references

- Y. Jiang, Y. Huang, H. Guo, H. Zhu, and Z.-X. Chen, *J. Chem. Phys.* **161**, 024701 (2024). DOI: [10.1063/5.0206139](https://doi.org/10.1063/5.0206139)
- C. Rameshan et al., *Angew. Chem., Int. Ed.* **49**, 3224–3227 (2010). DOI: [10.1002/anie.200905815](https://doi.org/10.1002/anie.200905815)
- S. Guerrero and E. E. Wolf, *AIChE J.* **55**, 3022–3025 (2009). DOI: [10.1002/aic.11941](https://doi.org/10.1002/aic.11941)
- C. T. Campbell, *ACS Catal.* **7**, 2770–2779 (2017). DOI: [10.1021/acscatal.7b00115](https://doi.org/10.1021/acscatal.7b00115)
- M. J. Hoffmann and T. Bligaard, *J. Chem. Theory Comput.* **14**, 1583–1593 (2018). DOI: [10.1021/acs.jctc.7b00683](https://doi.org/10.1021/acs.jctc.7b00683)
