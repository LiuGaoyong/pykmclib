# One-dimensional diffusion

The first example of the KMCLib manual: a single particle performing a random
walk on a periodic chain.

A periodic chain of 10 sites, `a = 5.2 Å` apart, holds one `"B"` particle in a
sea of `"A"` particles. The `"B"` particle swaps place with its left or its
right neighbour, each with rate constant `k = 1.5` per unit of time. Its mean
square displacement (MSD) is collected on the fly during the run.

## What it shows

- the core objects: `KMCUnitCell`, `KMCLattice`, `KMCConfiguration`,
  `KMCProcess`, `KMCInteractions`, `KMCLatticeModel`, `KMCControlParameters`;
- the built-in `OnTheFlyMSD` analysis (`printResults`, `results`, `stdDev`,
  `safeCutoff`);
- writing a trajectory in XYZ format using a `pathlib.Path`.

## Run

```bash
python diffusion_1d.py            # about 5 s
python diffusion_1d.py --plot     # also writes output/diffusion_1d.png (needs matplotlib)
python diffusion_1d.py --help
```

The results go to `output/`: `msd.data` (the table printed by `OnTheFlyMSD`)
and `traj.xyz`.

## Expected result

For an unbiased continuous-time random walk with hop length `a` and per-direction
rate `k`, the MSD recorded at event times (Palm distribution) is an exact
straight line in the time lag `t`:

```text
MSD(t) = 2 k a² t + a²
```

The slope is twice the diffusion coefficient, `D = k a² = 40.56 Å²` per unit
time. The offset `+a²` appears because positions are sampled immediately after
a hop: an interval between two recorded jump epochs always includes the jump
that terminates it, on top of the `2 k t` Poisson jumps expected inside an
interval of duration `t`.

| | slope (Å² per unit time) | offset (Å²) | D = slope / 2 (Å² per unit time) |
| --- | --- | --- | --- |
| exact | 81.12 | 27.04 | 40.56 |
| kMC, default seed (`2014`, 10⁶ steps) | 80.41 | 27.40 | 40.20 |

![MSD of the particle with the fitted and the exact line](diffusion_1d.png)

Two details matter for accurate fitting:

- Positions must be recorded after every step (`analysis_interval=1`). If only
  every `n`-th step is recorded, the MSD remains linear at long time lags but
  bends at short lags.
- `OnTheFlyMSD` estimates the error of each bin as a fraction of the measured
  MSD value. To avoid biasing the fit toward points that fluctuate low, the
  least-squares weights use the relative errors scaled by the exact model
  proportionality `t + 1 / (2 k)` (accounting for the `+a²` Palm-distribution
  offset).

## Command line

This model ships with `pykmclib` as a built-in Hydra configuration
(`t_max=50.0`, `analysis_interval=1`):

```bash
pykmclib model=diffusion1d
pykmclib model=diffusion1d control.number_of_steps=200000 control.seed=2014
```

## References

- M. Leetmaa and N. V. Skorodumova, *KMCLib: A general framework for lattice kinetic Monte Carlo
  (KMC) simulations*, Comput. Phys. Commun. 185 (2014) 2340.
  DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- M. Leetmaa and N. V. Skorodumova, *Mean square displacements with error estimates from
  non-equidistant time-step kinetic Monte Carlo simulations*, Comput. Phys. Commun. 191 (2015) 119.
  DOI: [10.1016/j.cpc.2015.02.006](https://doi.org/10.1016/j.cpc.2015.02.006)
