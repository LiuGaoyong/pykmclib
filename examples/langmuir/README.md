# Langmuir adsorption

The simplest surface model with an exact analytical answer.

Every site of a square lattice is empty (`"E"`) or holds one adsorbed molecule
(`"A"`). Molecules adsorb on empty sites with rate constant `k_ads`
(proportional to gas pressure) and desorb with rate constant `k_des`, with no
lateral interactions. In equilibrium, the fraction of occupied sites follows
the Langmuir isotherm:

```text
coverage = K / (1 + K),    K = k_ads / k_des
```

## What it shows

- single-site adsorption and desorption processes;
- residence-time-weighted block averaging with ratio-estimator standard errors
  via the built-in C++-fused `pykmclib.TimeAveragedComposition` plugin (in both
  the Python script and the pure-YAML CLI configuration);
- running a quiet series of simulations (`model.run(..., quiet=True)`).

## Run

```bash
python langmuir.py            # about 3 s
python langmuir.py --plot     # also writes output/langmuir.png (needs matplotlib)
python langmuir.py --help
```

The results go to `output/isotherm.data`.

## Expected result

20 × 20 sites, 10⁵ steps for each value of `K`:

| K | coverage (kMC) | Langmuir | deviation |
| ---- | --------------- | -------- | --------- |
| 0.10 | 0.0911 ± 0.0005 | 0.0909 | +0.0002 |
| 0.25 | 0.1989 ± 0.0009 | 0.2000 | −0.0011 |
| 0.50 | 0.3333 ± 0.0013 | 0.3333 | −0.0000 |
| 1.00 | 0.5015 ± 0.0014 | 0.5000 | +0.0015 |
| 2.00 | 0.6693 ± 0.0013 | 0.6667 | +0.0026 |
| 4.00 | 0.7996 ± 0.0009 | 0.8000 | −0.0004 |
| 10.0 | 0.9099 ± 0.0005 | 0.9091 | +0.0009 |

The deviations scatter around zero and are comparable to the standard errors
(up to 2.0σ in this run).

![Coverage against K with the Langmuir isotherm](langmuir.png)

### Average over time, not over steps

A kMC step spans a different residence time in every state: short when many
processes are available, long when few are. An equilibrium observable therefore
has to be weighted by the residence time spent in each state. Upstream
`Composition` averages over steps within each block, which shifts the coverage
here by ~±0.001 at `K = 0.1` and `10` (twice the statistical error).
`pykmclib.TimeAveragedComposition` performs exact residence-time weighting
fused directly inside the C++ stepping loop with virtually zero overhead.

## Command line

The model is also declared entirely in YAML in
[`conf/model/langmuir.yaml`](conf/model/langmuir.yaml), using
`pykmclib.TimeAveragedComposition`, and runs from any directory:

```bash
pykmclib --config-dir examples/langmuir/conf model=langmuir
pykmclib -m --config-dir examples/langmuir/conf model=langmuir adsorption_rate=0.1,1.0,10.0
```

Each run writes its residence-time-weighted block table to
`analysis_0_TimeAveragedComposition.txt`.

## Reference

- I. Langmuir, *The adsorption of gases on plane surfaces of glass, mica and platinum*,
  J. Am. Chem. Soc. 40 (1918) 1361. DOI: [10.1021/ja02242a004](https://doi.org/10.1021/ja02242a004)
