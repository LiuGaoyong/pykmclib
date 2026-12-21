# Lattice & Configuration

This guide covers defining crystal geometry with `KMCUnitCell` and `KMCLattice`, and managing site occupancies with `KMCConfiguration`.

## Unit Cell (`KMCUnitCell`)

A `KMCUnitCell` defines three primitive lattice vectors (rows $\mathbf{a}, \mathbf{b}, \mathbf{c}$) and fractional basis coordinates inside $[0, 1)^3$. Integer inputs are safely coerced to floats:

```python
from pykmclib import KMCUnitCell

# Two-basis RuO2(110) surface cell: bridge ("br") and cus ("cus") sites
cell = KMCUnitCell(
    cell_vectors=[
        [6.43, 0.0, 0.0],
        [0.0, 3.12, 0.0],
        [0.0, 0.0, 10.0],
    ],
    basis_points=[
        [0.0, 0.0, 0.0],  # basis 0: bridge
        [0.5, 0.0, 0.0],  # basis 1: cus
    ],
)

print(cell.n_basis)  # 2
print(cell.volume)  # 200.616
print(cell.cell_vectors)  # (3, 3) float64 ndarray
print(cell.basis_points)  # (2, 3) float64 ndarray
```

## Periodic and Slab Lattices (`KMCLattice`)

Repeat a `KMCUnitCell` by `(na, nb, nc)` with per-axis periodicity `(pa, pb, pc)`:

```python
from pykmclib import KMCLattice

lattice = KMCLattice(
    unit_cell=cell,
    repetitions=(10, 10, 1),
    periodic=(True, True, False),
)

print(len(lattice))  # 200
print(lattice.shape)  # (10, 10, 1, 2)
print(lattice.global_index(3, 4, 0, b=1))  # flat site index
```

Sites are indexed in C-order `(i, j, k, b)` where `b` (basis index) varies fastest and `i` (cell index along $\mathbf{a}$) varies slowest.

!!! warning "Non-Periodic Boundaries with Multi-Basis Cells"
    When an axis is non-periodic and your unit cell has internal basis offsets (such as oxygen at `(0, 0, 0)` and metal at `(0.5, 0.5, 0.5)`), the outermost layer at `i = 0` lacks negative-direction neighbours inside the matching shell. Pad non-periodic walls with an inert species (e.g. `"W"`) as demonstrated in [3D Vacancy Diffusion](../examples/diffusion-3d.md).

## Configurations (`KMCConfiguration`)

### Uniform + Overrides (`from_uniform`)

For most simulations, `KMCConfiguration.from_uniform` avoids manually constructing long species lists:

```python
from pykmclib import KMCConfiguration

config = KMCConfiguration.from_uniform(
    lattice=lattice,
    default_type="E",
    overrides={0: "O", 1: "CO"},
    possible_types=["E", "O", "CO"],
)
```

### Standard Formats & NumPy Array Support

`KMCConfiguration` supports all three upstream formats plus direct 1D/ND NumPy string arrays:

1. **Short format** (flat list or NumPy string array of length `len(lattice)`):
   ```python
   import numpy as np

   grid = np.full((10, 10, 1, 2), "E", dtype="<U2")
   grid[:, :, 0, 0] = "O"  # bridge rows start oxygen-covered
   config = KMCConfiguration(
       lattice=lattice, types=grid, possible_types=["E", "O", "CO"]
   )
   ```
2. **Long format** (sparse `(i, j, k, b, species)` tuples + `default_type`).
3. **Bucket format** (multi-particle counts per site, e.g. `[[(2, "A")], [(1, "B")], ...]`; every site must contain at least one species entry).

## Fast Inspection & Vectorized Queries

| Method / Property | Return Type | Notes |
| :--- | :--- | :--- |
| `config.n_sites` / `len(config)` | `int` | Total number of lattice sites |
| `config.species` | `tuple[str, ...]` | Registered species (excluding wildcard `"*"`) |
| `config.type_names()` | `tuple[str, ...]` | Backend species names ordered by integer type ID |
| `config.species_index("CO")` | `int` | Integer ID for `"CO"` matching `type_indices()` |
| `config.type_counts()` | `dict[str, int]` | Current particle count per species (excluding `"*"`) |
| `config.coverages()` | `dict[str, float]` | Current fractional coverage (`count / n_sites`) per species |
| `config.types()` | `list[str]` | Current site species (C++ `siteTypes()` fast path: **10.5× faster**) |
| `config.type_indices(reshape=False)` | `np.ndarray` (`int32`) | Contiguous integer species grid (**24.1× faster** than legacy `types()`) |
| `config.types_grid()` | `np.ndarray` | Single-occupancy species reshaped to `(na, nb, nc, n_basis)` |

### Example: Fast Sublattice Coverage with `type_indices()`

```python
grid_ids = config.type_indices(reshape=True)  # shape (10, 10, 1, 2), int32
o_id = config.species_index("O")
co_id = config.species_index("CO")

theta_o_br = (grid_ids[:, :, 0, 0] == o_id).mean()
theta_co_cus = (grid_ids[:, :, 0, 1] == co_id).mean()
```
