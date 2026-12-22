# CO-induced formation of Cu clusters on Cu(111)

A reduced single-sublattice version of the kinetic Monte Carlo case study in
L. Xu, K. G. Papanikolaou, B. A. J. Lechner, L. Je, G. A. Somorjai, M. Salmeron
and M. Mavrikakis, *Formation of active sites on transition metals through
reaction-driven migration of surface atoms*, *Science* **380**, 70 (2023).

Using DFT, STM, and Zacros KMC simulations (supplementary materials, "Kinetic
Monte Carlo Simulations"), the paper shows that CO pulls kink atoms out of
step edges on Cu(874); those adatoms diffuse across the Cu(111) terrace and
coalesce into clusters of ~20–50 atoms decorated with CO around their rim,
forming active sites far more reactive for CO oxidation than extended Cu
facets.

## The model

The lattice holds the fcc hollow sites of a Cu(111) terrace (`30 × 30` by
default). Each site is empty (`"E"`), holds a bare Cu adatom (`"Cu"`), or holds
a CO-covered Cu adatom (`"CuCO"`).

| process | rate |
| ------- | ---- |
| ejection: a CO-covered step atom appears on an empty site | fixed rate per empty site until 25 % of a monolayer has been ejected (the step-to-terrace ratio of Cu(874)) |
| hop of an adatom to an empty neighbouring site | `ν exp(−(E_a + (E_kept − E_bind)) / k_B T)` |
| CO adsorption on a bare adatom | kinetic theory of gases, `6.6 × 10⁴ s⁻¹` at `298 K`, `0.3 Torr` |
| CO desorption from `CuCO` | from adsorption by exact detailed balance |

### Exact 4-term reduction of Table S2 (Figs. 5, 6, 19, 21)

Rather than fitting ad-hoc pair numbers, the Hamiltonian is reduced directly
from four on-site and 1NN figures in Table S2 / Fig. S6A of Xu et al. (2023):

| Table S2 figure | configuration | ECI (eV) |
| --------------- | ------------- | -------- |
| Fig. 5 | `Cu–Cu` 1NN pair | `−0.22` |
| Fig. 6 | `CuCO` on-site | `−1.93` |
| Fig. 19 | `CuCO–CuCO` 1NN pair | `+0.30` |
| Fig. 21 | `CuCO` adjacent to a bare Cu(111) top atom and empty 1NN hollow | `+0.17` |

Because an isolated `CuCO` on the triangular hollow lattice has 6 empty nearest
neighbours (`6 × +0.17 eV`), rewriting Fig. 21 in terms of occupied neighbours
yields an exact equivalent pair Hamiltonian on the single hollow sublattice:

| effective term | formula | value (eV) |
| -------------- | ------- | ---------- |
| isolated CO binding on a Cu adatom | `−1.93 + 6 × 0.17` | `−0.91` |
| `Cu–Cu` 1NN pair | Fig. 5 | `−0.22` |
| `Cu–CuCO` 1NN pair | `−`Fig. 21 | `−0.17` |
| `CuCO–CuCO` 1NN pair | `−2 ×`Fig. 21 `+` Fig. 19 | `−0.04` |

Two physical consequences follow immediately:

1. **Exact detailed balance everywhere**: every effective pair energy is
   non-positive (`≤ 0`), so the initial-state detachment energy
   `E_kept − E_bind(initial)` is unconditionally non-negative and never clamps
   at zero. Every hop transition (`Cu` and `CuCO`) and every CO
   adsorption/desorption pair satisfies exact detailed balance
   `k_fwd / k_bwd = exp(−ΔE / k_B T)` to machine precision (verified
   unconditionally by `tests/test_examples.py`).
2. **Bare Cu core with CO-decorated rim**: CO binding weakens with adatom
   coordination—from `−0.91 eV` on an isolated adatom to `−0.61 eV` on a
   6-coordinated interior Cu atom surrounded by bare Cu (and weaker still next
   to another `CuCO`), so interior atoms spontaneously shed CO while rim atoms
   retain it.

Hop barriers follow Fig. 4C (`E_a = 0.04 eV` on the free terrace, `0.15 eV`
sliding along a cluster edge while keeping at least one bond). Ejection uses
the paper's STM-fitted barrier (`0.20 eV`) by default; the DFT value is
`0.35 eV`.

Two simplifications relative to the full Zacros model of Xu et al. (2023):

- **Reduced attempt frequency (`10⁸ s⁻¹`)**: like the paper's stiffness
  scaling, lowering the hop/ejection prefactor from `~10¹³ s⁻¹` makes diffusion
  tractable while keeping every barrier and equilibrium ratio exact; model
  clocks therefore read microseconds–milliseconds instead of minutes.
- **Implicit step-edge reservoir & single hollow sublattice**: the paper
  explicitly models step sites, terrace top-site CO (`~0.06 ML`), hollow-site
  cluster CO (`COhc*`, e.g. Fig. 17), and 22 cluster-expansion figures; here
  step ejection is a constant flux per empty site until `0.25 ML` is reached.

## What it shows

- a `KMCRateCalculatorPlugin` deriving all rates from a reduced cluster
  expansion with unconditional exact detailed balance;
- `KMCConfiguration.type_counts()`, `KMCLatticeModel.simulation_time`,
  `TimeLimitBreaker`, and `model.run(..., quiet=True)`;
- continuing the same `KMCConfiguration` in a second stage with ejection
  switched off;
- periodic hexagonal cluster labelling (`label_clusters`) consistent with
  coordination analysis (`describe`).

## Run

```bash
python co_induced_clustering.py                          # about 0.5 s
python co_induced_clustering.py --plot                   # also writes output/co_induced_clustering.png
python co_induced_clustering.py --ejection-barrier 0.35  # the DFT barrier, about 9 s
python co_induced_clustering.py --help
```

The results go to `output/clusters.data` (time series) and `output/final.txt`
(final configuration).

## Expected result

With the default barrier (`0.20 eV`), the step edge exhausts at `28.3 µs` of
model time and the terrace relaxes for another `28.7 µs` (`57.0 µs` total,
wall time `~0.5 s`):

| | a third ejected | ejection done | relaxed |
| --- | ---: | ---: | ---: |
| ejected atoms | 75 | 225 | 225 |
| clusters | 12 | 7 | 6 |
| largest cluster | 20 | 50 | 50 |
| CO per ejected atom | 0.53 | 0.40 | **0.33** |
| CO on periphery atoms | 0.57 | 0.49 | **0.42** |
| CO on interior atoms | 0.00 | 0.00 | **0.02** |
| interior atoms per atom | 0.07 | 0.18 | 0.21 |

Final cluster sizes: `50, 46, 41, 37, 26, 25`—all six islands fall right inside
the paper's 20–50 atom range, `CO/atom = 0.33` matches Fig. S15 (`0.33`), and
cluster interiors are nearly completely bare (`0.02`) while CO decorates the
periphery (`0.42`).

![Snapshots and time series with the default barrier (0.20 eV)](co_induced_clustering.png)

Raising the ejection barrier slows the incoming adatom flux relative to
diffusion, allowing islands to coarsen into fewer, more compact hexagonal
clusters (`30 × 30` sites, seed `2023`, end of relaxation):

| barrier (eV) | wall time | model time | clusters | largest | CO / atom | interior fraction | CO on interior | CO on periphery |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.20 (default) | 0.5 s | 57 µs | 6 | 50 | 0.33 | 0.21 | 0.02 | 0.42 |
| 0.25 | 1.2 s | 0.44 ms | 2 | 154 | 0.28 | 0.33 | 0.01 | 0.40 |
| 0.30 | 3.5 s | 2.8 ms | 1 | 225 | 0.24 | 0.49 | 0.05 | 0.42 |
| 0.35 (DFT) | 9.2 s | 16.6 ms | 1 | 225 | 0.15 | 0.71 | 0.04 | 0.42 |

![Snapshots and time series with a barrier of 0.30 eV](co_induced_clustering_0.30eV.png)

Across all four barriers, the periphery remains CO-decorated (`0.40–0.42`) and
cluster interiors remain nearly bare (`0.01–0.05`). On the compact `30 × 30`
terrace, slower ejection (`0.30–0.35 eV`) lets the adatoms ripen into a single
large 225-atom island.

## Command line

```bash
cd examples/co_induced_clustering
pykmclib --config-dir conf model=co_induced_clustering
pykmclib --config-dir conf model=co_induced_clustering model.configuration.size=40
pykmclib -m --config-dir conf model=co_induced_clustering model.rate_calculator.ejection_barrier=0.20,0.30,0.35
```

[`conf/model/co_induced_clustering.yaml`](conf/model/co_induced_clustering.yaml)
runs the ejection stage using `_class_: co_induced_clustering.ClusteringRateCalculator`,
so parameters such as `ejection_barrier` or `temperature` can be overridden
or swept directly on the command line. Results are written to
`analysis_0_ClusterStatistics.txt`.

## References

- L. Xu, K. G. Papanikolaou, B. A. J. Lechner, L. Je, G. A. Somorjai, M. Salmeron and
  M. Mavrikakis, *Formation of active sites on transition metals through reaction-driven
  migration of surface atoms*, Science 380 (2023) 70.
  DOI: [10.1126/science.add0089](https://doi.org/10.1126/science.add0089)
- B. Eren, D. Zherebetskyy, L. L. Patera, C. H. Wu, H. Bluhm, C. Africh, L.-W. Wang,
  G. A. Somorjai and M. Salmeron, *Activation of Cu(111) surface by decomposition into
  nanoclusters driven by CO adsorption*, Science 351 (2016) 475.
  DOI: [10.1126/science.aad8868](https://doi.org/10.1126/science.aad8868)
- M. Stamatakis and D. G. Vlachos, J. Chem. Phys. 134 (2011) 214115 (Zacros).
  DOI: [10.1063/1.3596751](https://doi.org/10.1063/1.3596751)
