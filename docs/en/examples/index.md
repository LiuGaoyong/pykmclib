# Scientific Examples Overview

`pykmclib` includes seven runnable lattice kMC models under `examples/`, each validated quantitatively against exact analytical results or primary peer-reviewed literature and runnable both as a standalone Python script and via the `pykmclib` CLI.

| Example | Physical System | Verified Against | Key `pykmclib` Features |
| :--- | :--- | :--- | :--- |
| [1D Diffusion](diffusion-1d.md) | Single tracer random walk on a periodic chain | Exact Palm-distribution MSD: $2ka^2t + a^2$ | Core objects, `OnTheFlyMSD`, XYZ trajectories, packaged CLI model |
| [3D Vacancy Diffusion](diffusion-3d.md) | Oxygen vacancies in a fluorite-type oxide slab | Confined ($x$), correlated tracer diffusion ($y$, Kehr et al. 1981), exact ASEP drift ($z$) | Multi-basis cell, reflecting wall `"W"` padding, directional `OnTheFlyMSD` |
| [2D Ising Spin Model](ising.md) | Ferromagnetic spins coarsening below $T_c$ | Exact Onsager (1944) & Yang (1952) equilibrium values | Python `KMCRateCalculatorPlugin`, rate caching, built-in C++ calculator, residence-time weighting |
| [Langmuir Adsorption](langmuir.md) | Non-interacting surface adsorption & desorption | Exact Langmuir isotherm $\theta = K/(1+K)$ | `TimeAveragedComposition`, block standard errors, pure-YAML CLI model |
| [ZGB CO Oxidation](zgb.md) | Ziff–Gulari–Barshad catalytic CO oxidation | Kinetic phase transitions $y_1 = 0.3874$, $y_2 = 0.5256$, exact flux balance $\text{TOF} = y\theta_E$ | Pair processes, C++-fused `TimeAveragedComposition` & `EventCounter`, custom poisoning `KMCBreakerPlugin` |
| [$\text{RuO}_2(110)$ CO Oxidation](ruo2-co-oxidation.md) | First-principles CO oxidation (22 process kinds from DFT) | Reuter & Scheffler (2006) TOF and sublattice occupations | Multi-basis surface reactions, 30 orders of magnitude in rates, block-averaged TOF errors |
| [CO-Induced Cu Clustering](co-induced-clustering.md) | CO-driven adatom migration & island ripening on Cu(111) | Xu et al. (*Science* 2023) Table S2 4-term reduction, exact detailed balance, $\text{CO}/\text{atom} \approx 0.33$ | Reduced cluster-expansion calculator, two-stage continued run, `TimeLimitBreaker` |

## Running the Examples

Install the optional `examples` extra if you want `--plot` figure output:

```bash
pip install "pykmclib[examples]"   # or in a checkout: uv sync --extra examples
python examples/langmuir/langmuir.py --plot
```

Every script supports `--seed`, `--output-dir`, `--plot`, and `--help`, and exposes reusable `build_configuration` and `build_interactions` functions consumed directly by its companion CLI YAML config.
