"""Global and local lattice configuration classes subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from pykmclib._core.CoreComponents.KMCConfiguration import (
    KMCConfiguration as _CoreKMCConfiguration,
)
from pykmclib._core.CoreComponents.KMCLattice import (
    KMCLattice as _CoreKMCLattice,
)
from pykmclib._core.CoreComponents.KMCLocalConfiguration import (
    KMCLocalConfiguration as _CoreKMCLocalConfiguration,
)

from ._coercion import coerce_float_matrix
from .backend import Backend as _Backend
from .backend._backend import Configuration as _ExtConfiguration
from .exceptions import Error

__all__ = ["KMCConfiguration", "KMCLocalConfiguration"]


class KMCLocalConfiguration(_CoreKMCLocalConfiguration):
    """Local environment around a central lattice site.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCLocalConfiguration.KMCLocalConfiguration`.
    """

    def __init__(
        self,
        coordinates: Any = None,
        types: Any = None,
        center: int | None = None,
    ) -> None:
        super().__init__(
            coordinates=coerce_float_matrix(coordinates),
            types=types,
            center=center,
        )

    def __len__(self) -> int:
        return len(self.coordinates())

    def __repr__(self) -> str:
        return f"{type(self).__name__}(n_sites={len(self)})"


class KMCConfiguration(_CoreKMCConfiguration):
    """Lattice site occupancy configuration for a KMC simulation.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCConfiguration.KMCConfiguration`,
    adding :meth:`from_uniform`, :meth:`type_names`, :meth:`type_indices`,
    :meth:`types_grid`, :meth:`species_index`, :meth:`type_counts`,
    :meth:`coverages`, ``np.ndarray`` string input support, C++ fast paths for
    :meth:`types` and backend construction, and ``len(configuration)``.
    """

    def __init__(
        self,
        lattice: _CoreKMCLattice | None = None,
        types: Any = None,
        possible_types: Sequence[str] | None = None,
        default_type: str | None = None,
    ) -> None:
        resolved_types = types
        if isinstance(types, np.ndarray):
            if types.dtype.kind in ("U", "S"):
                resolved_types = [
                    item.decode("utf-8")
                    if isinstance(item, bytes)
                    else str(item)
                    for item in types.ravel().tolist()
                ]
            elif types.dtype == object:
                flat = types.ravel().tolist()
                if flat and all(
                    isinstance(item, (str, bytes)) for item in flat
                ):
                    resolved_types = [
                        item.decode("utf-8")
                        if isinstance(item, bytes)
                        else item
                        for item in flat
                    ]
        resolved_possible = (
            list(possible_types)
            if isinstance(possible_types, tuple)
            else possible_types
        )
        super().__init__(
            lattice=lattice,
            types=resolved_types,
            possible_types=resolved_possible,
            default_type=default_type,
        )
        self._use_buckets = bool(
            getattr(self, "_KMCConfiguration__use_buckets", False)
        )

    @classmethod
    def from_uniform(
        cls,
        lattice: _CoreKMCLattice,
        default_type: str,
        overrides: Mapping[int | tuple[int, ...], str] | None = None,
        possible_types: Sequence[str] | None = None,
    ) -> KMCConfiguration:
        """Build a configuration filled with ``default_type`` plus optional site overrides.

        :param lattice: Lattice geometry (a :class:`KMCLattice`).
        :param default_type: Species assigned to every site not in ``overrides``.
        :param overrides: Optional mapping ``{site_index: species}`` or
            ``{(i, j, k[, b]): species}`` using cell/basis coordinates.
        :param possible_types: Optional list of all allowed species names.
        """
        if not isinstance(lattice, _CoreKMCLattice):
            raise Error(
                "The lattice given to KMCConfiguration.from_uniform must be of type KMCLattice."
            )
        count = len(lattice.sites())
        reps = tuple(int(v) for v in lattice.repetitions())
        n_basis = len(lattice.basis())
        site_list = [default_type] * count
        for raw_index, species in (overrides or {}).items():
            if isinstance(raw_index, tuple):
                if len(raw_index) not in (3, 4):
                    raise ValueError(
                        "Coordinate override keys must be 3-tuples (i, j, k) "
                        f"or 4-tuples (i, j, k, b), got {raw_index!r}"
                    )
                if any(
                    isinstance(v, bool) or not isinstance(v, (int, np.integer))
                    for v in raw_index
                ):
                    raise Error("Coordinate override entries must be integers.")
                i, j, k = (
                    int(raw_index[0]),
                    int(raw_index[1]),
                    int(raw_index[2]),
                )
                b = int(raw_index[3]) if len(raw_index) == 4 else 0
                if not (
                    0 <= i < reps[0]
                    and 0 <= j < reps[1]
                    and 0 <= k < reps[2]
                    and 0 <= b < n_basis
                ):
                    raise ValueError(
                        f"site coordinates {raw_index!r} are outside lattice "
                        f"shape {(reps[0], reps[1], reps[2], n_basis)}"
                    )
                index = int(lattice._globalIndex(i, j, k, b))
            else:
                if isinstance(raw_index, bool) or not isinstance(
                    raw_index, (int, np.integer)
                ):
                    raise Error("Site override indices must be integers.")
                index = int(raw_index)
                if not 0 <= index < count:
                    raise ValueError(
                        f"site index {index} is outside the range 0..{count - 1}"
                    )
            site_list[index] = species
        return cls(
            lattice=lattice,
            types=site_list,
            possible_types=list(possible_types)
            if possible_types is not None
            else None,
        )

    def _backend(self) -> Any:
        cached = getattr(self, "_KMCConfiguration__backend", None)
        if cached is not None:
            return cached
        if self._use_buckets:
            return super()._backend()
        raw_types = getattr(self, "_KMCConfiguration__types", None)
        if not isinstance(raw_types, list) or not all(
            isinstance(item, str) for item in raw_types
        ):
            return super()._backend()
        coords = np.ascontiguousarray(self.sites(), dtype=np.float64)
        backend = _Backend.Configuration(
            coords,
            raw_types,
            dict(self.possibleTypes()),
        )
        setattr(self, "_KMCConfiguration__backend", backend)  # noqa: B010
        return backend

    def types(self) -> list[Any]:
        """Return the current site species from the C++ backend."""
        cpp_config = self._backend()
        if isinstance(cpp_config, _ExtConfiguration):
            result: list[Any] = _ExtConfiguration.siteTypes(
                cpp_config, not self._use_buckets
            )
            setattr(self, "_KMCConfiguration__types", result)  # noqa: B010
            return result
        return super().types()

    @property
    def n_sites(self) -> int:
        """Total number of lattice sites in this configuration."""
        return len(self.sites())

    @property
    def species(self) -> tuple[str, ...]:
        """Possible species names registered on this configuration (excluding ``'*'``)."""
        return tuple(str(name) for name in self.possibleTypes() if name != "*")

    def type_names(self) -> tuple[str, ...]:
        """Return backend species names ordered by their integer type index."""
        cpp_config = self._backend()
        names = (
            _ExtConfiguration.typeNames(cpp_config)
            if isinstance(cpp_config, _ExtConfiguration)
            else cpp_config.typeNames()
        )
        return tuple(str(name) for name in names)

    def species_index(self, species: str) -> int:
        """Return the integer type index corresponding to ``species``.

        Matches the values returned by :meth:`type_indices`.
        """
        possible = self.possibleTypes()
        if species == "*" or species not in possible:
            raise KeyError(f"Unknown species {species!r}")
        return int(possible[species])

    def type_indices(self, *, reshape: bool = False) -> np.ndarray:
        """Return a contiguous ``int32`` NumPy array of species indices per site.

        :param reshape: When ``True``, reshape to ``(na, nb, nc, n_basis)``.
        :returns: 1D (or 4D) ``np.int32`` array whose integer codes match
            :meth:`species_index` and :meth:`type_names`.
        """
        cpp_config = self._backend()
        indices = _ExtConfiguration.siteTypeIndices(cpp_config)
        if reshape:
            na, nb, nc = self.cellRepetitions()
            n_basis = len(self.lattice().basis())
            return indices.reshape((int(na), int(nb), int(nc), n_basis))
        return indices

    def types_grid(self) -> np.ndarray:
        """Return single-occupancy site species reshaped to ``(na, nb, nc, n_basis)``."""
        if self._use_buckets:
            raise ValueError(
                "types_grid() requires single-occupancy configurations"
            )
        na, nb, nc = self.cellRepetitions()
        n_basis = len(self.lattice().basis())
        return np.asarray(self.types()).reshape(
            (int(na), int(nb), int(nc), n_basis)
        )

    def type_counts(self) -> dict[str, int]:
        """Return the current particle count per species (excluding ``'*'``)."""
        cpp_config = self._backend()
        if isinstance(cpp_config, _ExtConfiguration):
            counts = _ExtConfiguration.particlesPerType(cpp_config)
            names = _ExtConfiguration.typeNames(cpp_config)
        else:
            counts = self.particlesPerType()
            names = cpp_config.typeNames()
        return {
            str(name): int(count)
            for name, count in zip(names, counts, strict=True)
            if name != "*"
        }

    def coverages(self) -> dict[str, float]:
        """Return the per-site occupation (count / ``n_sites``) of each species."""
        n = self.n_sites
        return {name: count / n for name, count in self.type_counts().items()}

    def __len__(self) -> int:
        return self.n_sites

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(n_sites={self.n_sites}, "
            f"species={self.species!r})"
        )
