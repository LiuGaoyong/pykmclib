"""Unit cell and lattice classes subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from pykmclib._core.CoreComponents.KMCLattice import (
    KMCLattice as _CoreKMCLattice,
)
from pykmclib._core.CoreComponents.KMCUnitCell import (
    KMCUnitCell as _CoreKMCUnitCell,
)

from ._coercion import coerce_float_matrix
from .exceptions import Error

__all__ = ["KMCLattice", "KMCUnitCell"]


class KMCUnitCell(_CoreKMCUnitCell):
    """Unit cell of a lattice KMC simulation.

    Subclasses :class:`pykmclib._core.CoreComponents.KMCUnitCell.KMCUnitCell`,
    adding safe integer-to-float coercion for ``cell_vectors`` and
    ``basis_points``, Pythonic read-only properties, and a readable ``repr``.
    """

    def __init__(
        self,
        cell_vectors: Any = None,
        basis_points: Any = None,
    ) -> None:
        coerced_cells = coerce_float_matrix(cell_vectors)
        coerced_basis = coerce_float_matrix(basis_points)
        if isinstance(coerced_cells, (list, np.ndarray)):
            try:
                arr = np.asarray(coerced_cells, dtype=float)
            except (TypeError, ValueError):
                arr = None
            if arr is not None and not np.all(np.isfinite(arr)):
                raise Error("All cell_vectors entries must be finite numbers.")
        if isinstance(coerced_basis, (list, np.ndarray)):
            try:
                arr_b = np.asarray(coerced_basis, dtype=float)
            except (TypeError, ValueError):
                arr_b = None
            if arr_b is not None and not np.all(np.isfinite(arr_b)):
                raise Error("All basis_points entries must be finite numbers.")
        super().__init__(
            cell_vectors=coerced_cells,
            basis_points=coerced_basis,
        )

    @property
    def cell_vectors(self) -> np.ndarray:
        """Primitive cell vectors as a ``(3, 3)`` array (rows are a, b, c)."""
        return np.asarray(self.cellVectors(), dtype=float)

    @property
    def basis_points(self) -> np.ndarray:
        """Fractional basis coordinates as an ``(N, 3)`` array."""
        return np.asarray(self.basis(), dtype=float)

    @property
    def n_basis(self) -> int:
        """Number of basis sites in the primitive unit cell."""
        return len(self.basis())

    @property
    def volume(self) -> float:
        """Volume of the primitive unit cell."""
        return float(abs(np.linalg.det(self.cell_vectors)))

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(n_basis={self.n_basis}, "
            f"volume={self.volume:.6g})"
        )


class KMCLattice(_CoreKMCLattice):
    """Repeated periodic or non-periodic lattice built from a :class:`KMCUnitCell`.

    Subclasses :class:`pykmclib._core.CoreComponents.KMCLattice.KMCLattice`,
    adding ``len(lattice)``, Pythonic geometry properties, and public
    :meth:`global_index`.
    """

    def __init__(
        self,
        unit_cell: Any = None,
        repetitions: Sequence[int] | None = None,
        periodic: Sequence[bool] | None = None,
    ) -> None:
        super().__init__(
            unit_cell=unit_cell,
            repetitions=repetitions,
            periodic=periodic,
        )

    @property
    def unit_cell(self) -> _CoreKMCUnitCell:
        """The primitive unit cell of this lattice."""
        return self.unitCell()

    @property
    def n_sites(self) -> int:
        """Total number of lattice sites."""
        return len(self.sites())

    @property
    def shape(self) -> tuple[int, int, int, int]:
        """Grid shape ``(na, nb, nc, n_basis)``."""
        na, nb, nc = self.repetitions()
        return (int(na), int(nb), int(nc), len(self.basis()))

    def global_index(self, i: int, j: int, k: int, b: int = 0) -> int:
        """Return the flat site index for cell ``(i, j, k)`` and basis ``b``."""
        coords = (i, j, k, b)
        if any(
            isinstance(v, bool) or not isinstance(v, (int, np.integer))
            for v in coords
        ):
            raise TypeError("Lattice indices (i, j, k, b) must be integers")
        ci, cj, ck, cb = (int(v) for v in coords)
        na, nb, nc, n_basis = self.shape
        if not (
            0 <= ci < na and 0 <= cj < nb and 0 <= ck < nc and 0 <= cb < n_basis
        ):
            raise ValueError(
                f"Lattice index {(ci, cj, ck, cb)} is outside lattice shape "
                f"{(na, nb, nc, n_basis)}"
            )
        return int(self._globalIndex(ci, cj, ck, cb))

    def __len__(self) -> int:
        return self.n_sites

    def __repr__(self) -> str:
        reps = tuple(int(v) for v in self.repetitions())
        per = tuple(bool(v) for v in self.periodic())
        return (
            f"{type(self).__name__}(repetitions={reps}, periodic={per}, "
            f"n_sites={self.n_sites})"
        )
