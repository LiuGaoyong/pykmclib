# pykmclib examples

Nine lattice kinetic Monte Carlo models, each in its own directory with a
runnable script, a README comparing the simulation against an exact analytical
result or primary literature, and (except for the first, which ships inside
`pykmclib/cli/conf`) a YAML configuration for the `pykmclib` command. The first
three are adapted from the
[KMCLib manual](http://leetmaa.github.io/KMCLib/manual-v1.1/); the remaining
six are surface catalysis and adlayer models from the literature.

| Example | Model | Checked against | Run time |
| ------- | ----- | --------------- | -------- |
| [diffusion_1d](diffusion_1d/) | random walk of one particle on a chain | exact MSD (`2 k a² t + a²`) | ~5 s |
| [ising](ising/) | 2D Ising spins ordering below `T_c` | exact residence-time-weighted magnetisation and energy (Yang, Onsager) | ~12 s |
| [diffusion_3d](diffusion_3d/) | oxygen vacancies in a fluorite-type oxide slab | confined (`x`), correlated tracer diffusion (`y`, Nakazato–Kitahara 1980 / Kehr et al. 1981), exact ASEP drift (`z`) | ~30 s |
| [langmuir](langmuir/) | adsorption and desorption on a surface | exact Langmuir isotherm | ~3 s |
| [zgb](zgb/) | Ziff–Gulari–Barshad model of CO oxidation | kinetic phase transitions `y₁`, `y₂` (Ziff et al. 1986), exact flux balance `TOF = y θ_E` | ~25 s |
| [ruo2_co_oxidation](ruo2_co_oxidation/) | CO oxidation at RuO₂(110), 22 process kinds from DFT energies | turnover frequency with ratio-estimator block errors and site occupations (Reuter & Scheffler 2006) | ~1 min |
| [co_induced_clustering](co_induced_clustering/) | CO-driven clustering of Cu adatoms on Cu(111), exact 4-term Table S2 reduction | exact detailed balance, bare Cu cores, CO-decorated rim (`CO/atom ≈ 0.33`, Xu et al. 2023) | ~1 s |
| [pdzn_msr](pdzn_msr/) | methanol steam reforming (MSR) on hexagonal PdZn(111), 28 elementary steps, MF-MKM + `ads-kMC` + `log-kMC` + DRC | Table II coverages, `OH*` elevation, Fig. 4 $\text{CO}_2$ selectivity & SI Table SI (Jiang et al. 2024; Rameshan et al. 2010) | ~3 min |
| [pd2cu_co2_ethanol](pd2cu_co2_ethanol/) | $\text{CO}_2$ hydrogenation to ethanol on rectangular $\text{Pd}_2\text{Cu}(110)$, 22 core steps, MF-MKM + DRC/DSC + fast/slow `ads-kMC` | Tables 2–3 coverages, Fig. 4 ethanol selectivity, Fig. 5 DRC/DSC & Fig. 8 diffusion mechanism switch (Jiang et al. 2025; Guo et al. 2024) | ~4 min |

Which example demonstrates which part of `pykmclib`:

| Feature | Examples |
| ------- | -------- |
| lattice, configuration, processes, running a model | all; simplest in `diffusion_1d` and `langmuir` |
| several sites per unit cell, `basis_sites` | `diffusion_3d`, `ruo2_co_oxidation` |
| processes on pairs of sites | `diffusion_1d`, `diffusion_3d`, `zgb`, `ruo2_co_oxidation` |
| `OnTheFlyMSD` | `diffusion_1d`, `diffusion_3d` |
| `TimeAveragedComposition` / `EventCounter` (C++-fused) | `langmuir`, `zgb`, `pdzn_msr`, `pd2cu_co2_ethanol` |
| multi-step heterogeneous catalysis (`ads-kMC`, MF-MKM, DRC/DSC, notebooks) | `pdzn_msr`, `pd2cu_co2_ethanol` |
| custom rates: `KMCRateCalculatorPlugin`, `.configured(...)`, built-in C++ calculators | `ising`, `co_induced_clustering` |
| rates from a cluster expansion with exact detailed balance | `co_induced_clustering` |
| custom analysis (`KMCAnalysisPlugin`) & residence-time weighting | `ising`, `ruo2_co_oxidation`, `co_induced_clustering` |
| stopping a run (`KMCBreakerPlugin`, `TimeLimitBreaker`) | `zgb`, `co_induced_clustering` |
| continuing a run & `model.simulation_time` / `quiet=True` | `zgb`, `ruo2_co_oxidation`, `co_induced_clustering` |
| trajectory output (`pathlib.Path` & XYZ) | `diffusion_1d` |

## Running the scripts

The scripts require `pykmclib` and `numpy`:

```bash
python examples/langmuir/langmuir.py
python examples/langmuir/langmuir.py --help
```

Every script accepts `--seed` and `--output-dir` (default: `output/` next to
the script) and prints a comparison against theory or literature. `--plot`
additionally writes the figure shown in the example's README (requires
`matplotlib`, installed by the `examples` extra):

```bash
pip install "pykmclib[examples]"      # or, in a checkout: uv sync --extra examples
python examples/langmuir/langmuir.py --plot
```

Without `matplotlib`, `--plot` prints a short notice and exits cleanly.

## Running the configurations

Every model also runs through the `pykmclib` CLI command, supporting
overrides and parameter sweeps (`-m`):

```bash
# Declared entirely in YAML: runs from anywhere.
pykmclib --config-dir examples/langmuir/conf model=langmuir adsorption_rate=4.0

# Built by functions/classes in the local script: run from that example directory.
cd examples/zgb
pykmclib -m --config-dir conf model=zgb model.interactions.y=0.35,0.45,0.55

# Parameterized Python rate calculator override:
cd examples/ising
pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
```

The `pykmclib` console script adds the current working directory to `sys.path`
automatically, so local modules such as `zgb` or `ising` can be imported
directly without `PYTHONPATH=.` or `python -m pykmclib.cli`. Each run writes
its results to `outputs/<date>/<time>` (`multirun/...` for sweeps).

## Writing your own

All scripts follow the same structure:

```python
def build_configuration(...):   # lattice and initial occupations
def build_interactions(...):    # elementary processes and rate constants
def main(argv=None):            # run, analyse, compare
```

`build_configuration` and `build_interactions` are the same callables
referenced by the CLI YAML files, so one model definition drives both
standalone Python scripts and CLI sweeps.

## References

- M. Leetmaa and N. V. Skorodumova, Comput. Phys. Commun. 185 (2014) 2340.
  DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- K. Nakazato and K. Kitahara, Prog. Theor. Phys. 64 (1980) 2261.
  DOI: [10.1143/PTP.64.2261](https://doi.org/10.1143/PTP.64.2261)
- K. W. Kehr, R. Kutner and K. Binder, Phys. Rev. B 23 (1981) 4931.
  DOI: [10.1103/PhysRevB.23.4931](https://doi.org/10.1103/PhysRevB.23.4931)
- R. A. Tahir-Kheli and R. J. Elliott, Phys. Rev. B 27 (1983) 844.
  DOI: [10.1103/PhysRevB.27.844](https://doi.org/10.1103/PhysRevB.27.844)
- A. B. Bortz, M. H. Kalos and J. L. Lebowitz, J. Comput. Phys. 17 (1975) 10.
  DOI: [10.1016/0021-9991(75)90060-1](https://doi.org/10.1016/0021-9991(75)90060-1)
- I. Langmuir, J. Am. Chem. Soc. 40 (1918) 1361.
  DOI: [10.1021/ja02242a004](https://doi.org/10.1021/ja02242a004)
- R. M. Ziff, E. Gulari and Y. Barshad, Phys. Rev. Lett. 56 (1986) 2553.
  DOI: [10.1103/PhysRevLett.56.2553](https://doi.org/10.1103/PhysRevLett.56.2553)
- A. P. J. Jansen, *An Introduction to Kinetic Monte Carlo Simulations of Surface Reactions*,
  Springer (2012). DOI: [10.1007/978-3-642-29488-4](https://doi.org/10.1007/978-3-642-29488-4)
- K. Reuter and M. Scheffler, Phys. Rev. B 73 (2006) 045433.
  DOI: [10.1103/PhysRevB.73.045433](https://doi.org/10.1103/PhysRevB.73.045433)
- M. Andersen, C. Panosetti and K. Reuter, Front. Chem. 7 (2019) 202.
  DOI: [10.3389/fchem.2019.00202](https://doi.org/10.3389/fchem.2019.00202)
- L. Xu, K. G. Papanikolaou, B. A. J. Lechner, L. Je, G. A. Somorjai, M. Salmeron and
  M. Mavrikakis, Science 380 (2023) 70.
  DOI: [10.1126/science.add0089](https://doi.org/10.1126/science.add0089)
- Y. Jiang, Y. Huang, H. Guo, H. Zhu and Z.-X. Chen, J. Chem. Phys. 161 (2024) 024701.
  DOI: [10.1063/5.0206139](https://doi.org/10.1063/5.0206139)
- H. Guo, H. Zhu, G.-Y. Liu and Z.-X. Chen, ACS Catal. 14 (2024) 5720.
  DOI: [10.1021/acscatal.4c00067](https://doi.org/10.1021/acscatal.4c00067)
- Y. Jiang, H. Guo, F. Cheng and Z.-X. Chen, J. Phys. Chem. C 129 (2025) 8096.
  DOI: [10.1021/acs.jpcc.4c08652](https://doi.org/10.1021/acs.jpcc.4c08652)

Each example README lists the full citations for its model.
