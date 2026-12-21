# CO-Induced Clustering of Cu on Cu(111)

A reduced single-sublattice cluster-expansion kMC model reproducing the mechanism reported in L. Xu et al., *Science* **380**, 70 (2023): adsorbed CO pulls kink atoms from Cu step edges onto Cu(111) terraces, where they diffuse and coalesce into 20–50 atom Cu islands with bare cores and CO-decorated rims.

## Exact 4-Term Table S2 Reduction

On the triangular Cu(111) fcc hollow lattice (`"E"`, `"Cu"`, `"CuCO"`), the effective Hamiltonian is reduced directly from four on-site and 1NN figures in Table S2 / Fig. S6A of Xu et al. (2023):

| Table S2 Figure | Configuration | ECI (eV) | Effective Pair Term | Value (eV) |
| :--- | :--- | ---: | :--- | ---: |
| Fig. 5 | $\text{Cu}-\text{Cu}$ 1NN pair | $-0.22$ | $\varepsilon_{\text{Cu}-\text{Cu}}$ | $-0.22$ |
| Fig. 6 | $\text{CuCO}$ on-site | $-1.93$ | Isolated CO binding ($-1.93 + 6 \times 0.17$) | $-0.91$ |
| Fig. 19 | $\text{CuCO}-\text{CuCO}$ 1NN pair | $+0.30$ | $\varepsilon_{\text{CuCO}-\text{CuCO}} = -2\text{Fig.21} + \text{Fig.19}$ | $-0.04$ |
| Fig. 21 | $\text{CuCO}$ next to empty hollow 1NN | $+0.17$ | $\varepsilon_{\text{Cu}-\text{CuCO}} = -\text{Fig.21}$ | $-0.17$ |

Because every effective pair energy is non-positive, the detachment energy $E_{\text{kept}} - E_{\text{bind}}(\text{init})$ is unconditionally non-negative and **100% of hop and CO adsorption/desorption transitions satisfy exact detailed balance to machine precision** (verified in `tests/test_examples.py`).

## Verification Results

$30 \times 30$ terrace, $T = 298\text{ K}$, $p(\text{CO}) = 0.3\text{ Torr}$, two-stage continued run (ejection up to $0.25\text{ ML}$ followed by relaxation):

| Ejection Barrier (eV) | Wall Time | Model Time | Clusters | Largest Island | $\text{CO}/\text{atom}$ | CO on Interior | CO on Periphery |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **0.20** (STM default) | 0.5 s | 57 µs | 6 | 50 | **0.33** | **0.02** | **0.42** |
| 0.25 | 1.2 s | 0.44 ms | 2 | 154 | 0.28 | 0.01 | 0.40 |
| 0.30 | 3.5 s | 2.8 ms | 1 | 225 | 0.24 | 0.05 | 0.42 |
| 0.35 (DFT) | 9.2 s | 16.6 ms | 1 | 225 | 0.15 | 0.04 | 0.42 |

With the default `0.20 eV` barrier, all six final clusters (`50, 46, 41, 37, 26, 25` atoms) lie within the experimental 20–50 atom range, $\text{CO}/\text{atom} = 0.33$ matches Fig. S15 (`0.33`), and cluster cores are bare (`0.02`) while rims stay CO-decorated (`0.42`).

![CO-induced Cu clustering at 0.20 eV barrier](../assets/figures/co_induced_clustering.png)

![CO-induced Cu clustering at 0.30 eV barrier](../assets/figures/co_induced_clustering_0.30eV.png)

## Running the Example

```bash
# Default STM-fitted barrier (0.20 eV, ~0.5 s)
python examples/co_induced_clustering/co_induced_clustering.py --plot

# Higher barrier (0.30 eV)
python examples/co_induced_clustering/co_induced_clustering.py --ejection-barrier 0.30 --plot

# Hydra CLI sweep over ejection barriers
cd examples/co_induced_clustering
pykmclib -m --config-dir conf model=co_induced_clustering model.rate_calculator.ejection_barrier=0.20,0.30,0.35
```

## Reference

- L. Xu, K. G. Papanikolaou, B. A. J. Lechner, L. Je, G. A. Somorjai, M. Salmeron, and M. Mavrikakis, *Science* **380**, 70 (2023). DOI: [10.1126/science.add0089](https://doi.org/10.1126/science.add0089)
