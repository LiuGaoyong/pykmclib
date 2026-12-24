# $\text{CO}_2$ hydrogenation to ethanol on $\text{Pd}_2\text{Cu}(110)$

Reproduction of the microkinetic modeling (MF-MKM) and kinetic Monte Carlo
(`ads-kMC`, fast vs. slow surface diffusion) study of $\text{CO}_2$
hydrogenation to ethanol on periodic rectangular $\text{Pd}_2\text{Cu}(110)$:

> Y. Jiang, H. Guo, F. Cheng, and Z.-X. Chen,
> *"Kinetic Simulations of $\text{CO}_2$ Hydrogenation to Ethanol on
> $\text{Pd}_2\text{Cu}(110)$,"*
> **J. Phys. Chem. C** **129**(17), 8096–8105 (2025).
> DOI: [10.1021/acs.jpcc.4c08652](https://doi.org/10.1021/acs.jpcc.4c08652)

Core reaction-network energetics and reactant/water adsorption parameters are
cross-checked against Ref. 17 and its Supporting Information:

> H. Guo, H. Zhu, G.-Y. Liu, and Z.-X. Chen,
> *"General Reaction Network Exploration Scheme Based on Graph Theory
> Representation and Depth First Search Applied to $\text{CO}_2$ Hydrogenation
> on $\text{Pd}_2\text{Cu}$ Catalyst,"*
> **ACS Catal.** **14**, 5720–5734 (2024).
> DOI: [10.1021/acscatal.4c00067](https://doi.org/10.1021/acscatal.4c00067)

## What is included

- **[pd2cu_co2_ethanol.py](pd2cu_co2_ethanol.py)** — Standalone Python driver
  implementing:
  - Complete 22-step core surface reaction network (`R1–R22`, including Table 1
    footnotes *c*/*d*: `-0.20 eV` on `R1` & `R18`, `+0.20 eV` on `R20`) plus
    7 gas-phase adsorption/desorption species (`CO2`, `H2`, `CO`, `CH4`,
    `CH3OH`, `C2H5OH`, `H2O`) across 22 surface states at $P = 32\text{ atm}$,
    $\text{CO}_2:\text{H}_2 = 1:3$, $T = 400\text{–}480\text{ K}$.
  - Pure-NumPy steady-state MF-MKM solver and exact analytical implicit-function
    Campbell DRC ($\sum_i X_{\text{RC},i} = 1$) & Stegelmann DSC
    ($\sum_i X_{\text{SC},i} = 0$) calculator.
  - Native `pykmclib` `ads-kMC` (`--diffusion-mode hop`, default, C++-fused
    `TimeAveragedComposition` & `EventCounter`) contrasting **fast** and
    **slow** surface diffusion (reproducing the Table 3 `H*`/`CO*` coverage
    inversion, `H2COOH` channel collapse, and `CHOH -> COH -> C -> CH`
    mechanism switch of Fig. 8), plus `--diffusion-mode redistribute` powered
    by native C++ `pykmclib.RandomRedistribution` (zero Python callback
    overhead) for direct replication of the paper's 5% random redistribution
    protocol.
- **[pd2cu_co2_ethanol.ipynb](pd2cu_co2_ethanol.ipynb)** — Pre-executed Jupyter
  notebook with explicit references and clickable DOI links, complete 22-step
  core reaction & 7-species adsorption tables (including Ref. 17 verification
  notes), core simulation parameter tables, quantitative comparison tables, and
  all reproduced figures embedded inline.
- **[conf/model/pd2cu_co2_ethanol.yaml](conf/model/pd2cu_co2_ethanol.yaml)** —
  `pykmclib` CLI configuration for single-point runs and `-m` temperature sweeps.

## Running

```bash
# Full reproduction across 400-480 K (MF-MKM, DRC/DSC, fast & slow ads-kMC + plots)
cd examples/pd2cu_co2_ethanol
python pd2cu_co2_ethanol.py --plot --compare-redistribute

# Quick single-temperature run via the pykmclib CLI
pykmclib --config-dir conf model=pd2cu_co2_ethanol
pykmclib -m --config-dir conf model=pd2cu_co2_ethanol model.interactions.temperature=400,440,480
```

## Reproduced summary (`30 x 30` rectangular lattice, 250k–1.2M steps/T)

| $T$ (K) | `H*` MKM / fast / slow (%) | `CO*` MKM / fast / slow (%) | $\text{C}_2\text{H}_5\text{OH}$ Sel. MKM / fast / slow (%) | `R3` (`H2COOH`) fast → slow (%) | `R10` (`COH`) fast → slow (%) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 400 | 30.2 / 8.6 / 67.8 | 69.8 / 88.4 / 22.5 | 86.6 / 62.2 / 96.1 | 43.9 → 11.8 | 1.2 → 22.3 |
| 420 | 34.3 / 19.9 / 63.5 | 65.7 / 73.6 / 26.3 | 88.3 / 78.8 / 91.0 | 47.4 → 4.7 | 0.7 → 19.9 |
| 440 | 38.9 / 36.6 / 56.1 | 61.1 / 56.6 / 32.1 | 89.5 / 79.4 / 86.5 | 42.1 → 1.4 | 0.4 → 19.2 |
| 460 | 43.7 / 52.7 / 75.2 | 56.3 / 41.1 / 18.3 | 88.5 / 80.5 / 78.3 | 46.2 → 1.4 | 0.9 → 28.6 |
| 480 | 48.2 / 67.8 / 69.9 | 51.8 / 25.9 / 21.1 | 82.6 / 70.4 / 60.4 | 48.3 → 0.6 | 0.5 → 22.1 |

Native C++ `RandomRedistribution(fraction=0.05, interval=1, mode="adsorbates", empty_species="E")` at 440 K (`80,000` steps) yields `H* = 36.8%`, `CO* = 53.1%`, `* = 0.0431%` (Paper Table 2: `0.056%`), and directly recovers JPCC Fig. 6 carbon fluxes `R3 = 59.4` (`54.5`), `R12 (CH3OH) = 15.2` (`13.0`), and `R15 = 27.4` (`22.2`) with `146` EtOH, `75` MeOH, and `73` CH4 turnovers.

## Key references

- Y. Jiang, H. Guo, F. Cheng, and Z.-X. Chen, *J. Phys. Chem. C* **129**, 8096–8105 (2025). DOI: [10.1021/acs.jpcc.4c08652](https://doi.org/10.1021/acs.jpcc.4c08652)
- H. Guo, H. Zhu, G.-Y. Liu, and Z.-X. Chen, *ACS Catal.* **14**, 5720–5734 (2024). DOI: [10.1021/acscatal.4c00067](https://doi.org/10.1021/acscatal.4c00067)
- H. Guo, T.-T. Shi, J.-T. Chen, and Z.-X. Chen, *J. Phys. Chem. C* **127**, 10097–10106 (2023). DOI: [10.1021/acs.jpcc.3c01165](https://doi.org/10.1021/acs.jpcc.3c01165)
- S. Bai et al., *J. Am. Chem. Soc.* **139**, 6827–6830 (2017). DOI: [10.1021/jacs.7b03101](https://doi.org/10.1021/jacs.7b03101)
- C. T. Campbell, *ACS Catal.* **7**, 2770–2779 (2017). DOI: [10.1021/acscatal.7b00115](https://doi.org/10.1021/acscatal.7b00115)
- C. Stegelmann et al., *J. Catal.* **221**, 630–649 (2004). DOI: [10.1016/j.jcat.2003.10.004](https://doi.org/10.1016/j.jcat.2003.10.004)
