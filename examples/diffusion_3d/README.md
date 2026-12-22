# Three-dimensional vacancy diffusion

Adapted from the third example of the KMCLib manual: oxygen vacancies moving
through a fluorite-structured oxide slab.

The unit cell has two basis sites: an oxygen site at `(0, 0, 0)` holding an
oxygen ion (`"O"`) or a vacancy (`"V"`), and a metal site at `(0.5, 0.5, 0.5)`
holding a metal ion (`"M"`), a dopant (`"D"`), or empty (`"E"`). Only the
oxygen sublattice is mobile: a vacancy swaps with an oxygen ion on one of its
six nearest oxygen neighbours (`a = 2.782 Å`). The metal/dopant sublattice is
present as a static structural background (with fixed hop rates here; a custom
rate calculator can be attached to make barriers depend on nearby dopants).
40 % of the active oxygen sites are vacant (`c = 0.4`).

Three choices make the vacancy mean square displacement (MSD) behave
differently along each axis:

| axis | set-up | behaviour |
| ---- | ------ | --------- |
| `x` | non-periodic (`size` active layers between two reflecting walls) | confined diffusion (MSD saturates) |
| `y` | periodic, rate `k = 1.0` both ways | ordinary correlated tracer diffusion |
| `z` | periodic, rate `0.9` up and `1.1` down | diffusion plus collective drift |

### Reflecting-wall boundary design (`x = 0`)

Because the metal basis point sits at `(0.5, 0.5, 0.5)`—distance
`√3 / 2 ≈ 0.866 < 1.0` from its surrounding oxygen sites—the radius-1.0 match
shell of a nearest-neighbour oxygen hop includes 8 metal sites. On a raw
non-periodic `x` slab without wall padding, oxygen sites at `x = 0` lack the
four `x = -0.5` metal neighbours, so `KMCLib`'s `Matcher` finds **zero**
matching processes at `x = 0` while `-x` hops from `x = 1` still inject
vacancies into `x = 0`, creating a one-way boundary trap.

`build_configuration` avoids this artifact cleanly by padding `x = 0` with one
inert reflecting wall layer (`"W"`) on a `(size + 1, size, size)` grid and
requiring an even `size >= 4` (so the alternating fluorite metal checkerboard
matches seamlessly across the periodic `y` and `z` boundaries with distinct
nearest neighbours). Every active oxygen layer `x = 1..size` then has a
complete, symmetric 8-fold metal shell and stays uniformly equilibrated at
`c = 0.40`.

## What it shows

- a unit cell with two basis points and processes restricted to one sublattice
  (`basis_sites=[0]`);
- a slab periodic in two directions only with properly padded reflecting walls;
- `OnTheFlyMSD` for many particles, resolved by Cartesian direction.

## Run

```bash
python diffusion_3d.py            # about 30 s
python diffusion_3d.py --plot     # also writes output/diffusion_3d.png (needs matplotlib)
python diffusion_3d.py --help
```

The results go to `output/msd.data`.

## Expected result

12³ active cells (13 × 12 × 12 including the inert `x = 0` wall), 500 000 kMC
steps, default seed `2014`. Slopes of the vacancy MSD at short and long time
lags (up to safe cutoff `t ≈ 42.5`), in Å² per unit time:

| direction | short lags | long lags | ratio | expected |
| --------- | ---------- | --------- | ----- | -------- |
| `x` | 5.00 | 1.66 | 0.33 | `< 1`, confined |
| `y` | 8.09 | 7.75 | 0.96 | `= 1`, diffusion |
| `z` | 9.82 | 16.23 | 1.65 | `> 1`, drift |

![MSD of the vacancies along x, y and z](diffusion_3d.png)

Comparison against analytical theory at vacancy concentration `c = 0.4`:

| quantity | kMC | theory | formula |
| --- | --- | --- | --- |
| slope along `y` (Å² per unit time) | **7.89** | **8.20** (bulk; uncorrelated: 9.29) | `2 k a² (1 − c) f_SC(c)`, with `f_SC(0.4) = 0.883` |
| drift velocity along `z` (Å per unit time) | **0.343** | **0.334** | `(k_down − k_up) a (1 − c)` |

Unlike the collective ASEP drift along `z`—which obeys the exact mean-field
blocking factor `(1 − c)`—tracer self-diffusion of tagged vacancies along `y`
is reduced by backward-hop correlations (`f_SC(c) < 1`). `sc_correlation_factor`
evaluates the closed-form Nakazato–Kitahara (1980) / Tahir-Kheli–Elliott (1983)
interpolation between `f(0) = 1` and the exact simple-cubic single-vacancy limit
`f₀ = 0.653109` (`f_SC(0.4) = 0.883`, accurate to ~1% against the Monte Carlo
data of Kehr, Kutner & Binder 1981; the two 5-coordinated boundary layers
`x = 1` and `x = size` of the finite `size = 12` slab slightly strengthen
backward correlation relative to infinite bulk). The drift velocity is
extracted from `MSD_z(t) − MSD_y(t) = (v t)²`.

## Command line

```bash
cd examples/diffusion_3d
pykmclib --config-dir conf model=diffusion_3d
pykmclib -m --config-dir conf model=diffusion_3d model.interactions.rate_constant_down=1.0,1.1,1.3
```

[`conf/model/diffusion_3d.yaml`](conf/model/diffusion_3d.yaml) calls
`diffusion_3d.build_configuration` and `diffusion_3d.build_interactions` from
the current directory (`pykmclib` adds the working directory to `sys.path`
automatically).

## References

- M. Leetmaa and N. V. Skorodumova, Comput. Phys. Commun. 185 (2014) 2340.
  DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- K. Nakazato and K. Kitahara, *Site blocking effect in tracer diffusion on a
  lattice*, Prog. Theor. Phys. 64 (1980) 2261.
  DOI: [10.1143/PTP.64.2261](https://doi.org/10.1143/PTP.64.2261)
- K. W. Kehr, R. Kutner and K. Binder, *Diffusion in concentrated lattice
  gases: Self-diffusion of noninteracting particles in three-dimensional
  lattices*, Phys. Rev. B 23 (1981) 4931.
  DOI: [10.1103/PhysRevB.23.4931](https://doi.org/10.1103/PhysRevB.23.4931)
- R. A. Tahir-Kheli and R. J. Elliott, *Correlated random walk in lattices:
  Tracer diffusion at general concentration*, Phys. Rev. B 27 (1983) 844.
  DOI: [10.1103/PhysRevB.27.844](https://doi.org/10.1103/PhysRevB.27.844)
