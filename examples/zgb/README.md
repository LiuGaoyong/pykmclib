# The Ziff–Gulari–Barshad model of CO oxidation

A classic model of non-equilibrium statistical physics. Three kinds of
processes on a square lattice produce two kinetic phase transitions:

- CO adsorbs on an empty site (`E -> CO`, rate `y`);
- O₂ adsorbs dissociatively on two neighbouring empty sites (`E + E -> O + O`,
  rate `(1 − y) / 2` per distinct nearest-neighbour pair);
- adsorbed CO and O on neighbouring sites react to CO₂ and desorb immediately
  (`CO + O -> E + E`, rate `1000`, much faster than adsorption).

Time is measured in units where one gas molecule impinges per site per unit
time. Depending on the CO gas mole fraction `y` (`0 < y < 1`), the surface
poisons with oxygen (`y < y₁`), sustains steady CO₂ production (`y₁ < y < y₂`),
or poisons with CO (`y > y₂`).

## What it shows

- pair processes listed so each distinct nearest-neighbour pair is counted once;
- the built-in C++-fused `TimeAveragedComposition` and `EventCounter` plugins
  for exact residence-time-weighted coverages and CO₂ turnover rates;
- a `KMCBreakerPlugin` (`Poisoned`) that ends the run cleanly upon poisoning;
- running a model in two stages (equilibration followed by measurement) with
  `quiet=True`.

## Run

```bash
python zgb.py            # about 30 s
python zgb.py --plot     # also writes output/zgb.png (needs matplotlib)
python zgb.py --help
```

The results go to `output/phase_diagram.data`.

## Expected result

40 × 40 sites; for each `y`, 10⁵ steps to reach steady state and 10⁵ steps to
measure. The rate is CO₂ molecules formed per site and unit time:

| y | CO coverage | O coverage | CO₂ rate | state |
| ---- | ----------- | ---------- | -------- | ----------- |
| 0.30 | 0.0000 | 1.0000 | 0.0000 | O poisoned |
| 0.34 | 0.0000 | 1.0000 | 0.0000 | O poisoned |
| 0.37 | 0.0000 | 1.0000 | 0.0000 | O poisoned |
| 0.39 | 0.0003 | 0.9510 | 0.0190 | reactive |
| 0.41 | 0.0012 | 0.8577 | 0.0576 | reactive |
| 0.44 | 0.0037 | 0.7616 | 0.1030 | reactive |
| 0.47 | 0.0077 | 0.6778 | 0.1483 | reactive |
| 0.50 | 0.0186 | 0.5779 | 0.2016 | reactive |
| 0.52 | 0.0547 | 0.4641 | 0.2499 | reactive |
| 0.53 | 0.2691 | 0.2892 | 0.2336 | reactive |
| 0.54 | 1.0000 | 0.0000 | 0.0000 | CO poisoned |
| 0.56 | 1.0000 | 0.0000 | 0.0000 | CO poisoned |
| 0.60 | 1.0000 | 0.0000 | 0.0000 | CO poisoned |

![Coverages and CO2 production rate against y](zgb.png)

Large-lattice literature transitions sit at `y₁ = 0.3874` (Voigt & Ziff 1997,
continuous) and `y₂ = 0.5256` (Ziff & Brosilow 1992, first-order). As a steady-state
flux consistency check, CO reacts at the same rate it adsorbs:

- at `y = 0.39`: `y · θ_E = 0.39 × (1 − 0.0003 − 0.9510) = 0.0190` vs `0.0190` counted;
- at `y = 0.50`: `y · θ_E = 0.50 × (1 − 0.0186 − 0.5779) = 0.2018` vs `0.2016` counted.

Notes when comparing numbers:

- `y = 0.53` lies just above `y₂`; the surface is drifting toward CO poisoning
  (`θ_CO = 0.27`) but has not finished poisoning within 2 × 10⁵ steps.
- **Why `TimeAveragedComposition` matters in ZGB**: because the reaction rate
  (`1000`) is orders of magnitude larger than adsorption (`~1`), every adsorbed
  CO sitting next to an O atom lives only a tiny fraction of a normal step
  duration. Step-averaged `Composition` over-weights those transient
  pre-reaction states, inflating `θ_CO` by ~75 % near `y₁` (`0.0005` instead of
  the exact `0.0003` at `y = 0.39`).
- Using a finite reaction rate (`1000`) instead of instantaneous reaction
  shifts `y₁`/`y₂` slightly relative to the idealised ZGB limit.

## Command line

```bash
cd examples/zgb
pykmclib --config-dir conf model=zgb
pykmclib -m --config-dir conf model=zgb model.interactions.y=0.35,0.45,0.50,0.55
```

[`conf/model/zgb.yaml`](conf/model/zgb.yaml) writes
`analysis_0_TimeAveragedComposition.txt` and `analysis_1_EventCounter.txt` into
the CLI run directory.

## References

- R. M. Ziff, E. Gulari and Y. Barshad, *Kinetic phase transitions in an irreversible
  surface-reaction model*, Phys. Rev. Lett. 56 (1986) 2553.
  DOI: [10.1103/PhysRevLett.56.2553](https://doi.org/10.1103/PhysRevLett.56.2553)
- A. P. J. Jansen, *An Introduction to Kinetic Monte Carlo Simulations of Surface Reactions*,
  Springer (2012), section 7.4.3.
  DOI: [10.1007/978-3-642-29488-4](https://doi.org/10.1007/978-3-642-29488-4)
- C. A. Voigt and R. M. Ziff, Phys. Rev. E 56 (1997) R6241.
  DOI: [10.1103/PhysRevE.56.R6241](https://doi.org/10.1103/PhysRevE.56.R6241)
- R. M. Ziff and B. J. Brosilow, Phys. Rev. A 46 (1992) 4630.
  DOI: [10.1103/PhysRevA.46.4630](https://doi.org/10.1103/PhysRevA.46.4630)
