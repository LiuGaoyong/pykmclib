"""Global and local lattice configuration classes subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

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
    adding :meth:`from_uniform`, :meth:`type_counts`, :meth:`coverages`,
    ``len(configuration)``, and Pythonic inspection properties.
    """

    def __init__(
        self,
        lattice: _CoreKMCLattice | None = None,
        types: Any = None,
        possible_types: Sequence[str] | None = None,
        default_type: str | None = None,
    ) -> None:
        resolved_possible = (
            list(possible_types)
            if isinstance(possible_types, tuple)
            else possible_types
        )
        super().__init__(
            lattice=lattice,
            types=types,
            possible_types=resolved_possible,
            default_type=default_type,
        )

    @classmethod
    def from_uniform(
        cls,
        lattice: _CoreKMCLattice,
        default_type: str,
        overrides: Mapping[int, str] | None = None,
        possible_types: Sequence[str] | None = None,
    ) -> KMCConfiguration:
        """Build a configuration filled with ``default_type`` plus optional site overrides.

        :param lattice: Lattice geometry (a :class:`KMCLattice`).
        :param default_type: Species assigned to every site not in ``overrides``.
        :param overrides: Optional mapping ``{site_index: species}``.
        :param possible_types: Optional list of all allowed species names.
        """
        if not isinstance(lattice, _CoreKMCLattice):
            raise Error(
                "The lattice given to KMCConfiguration.from_uniform must be of type KMCLattice."
            )
        count = len(lattice.sites())
        site_list = [default_type] * count
        for raw_index, species in (overrides or {}).items():
            if isinstance(raw_index, bool):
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

    @property
    def n_sites(self) -> int:
        """Total number of lattice sites in this configuration."""
        return len(self.sites())

    @property
    def species(self) -> tuple[str, ...]:
        """Possible species names registered on this configuration (excluding ``'*'``)."""
        return tuple(str(name) for name in self.possibleTypes() if name != "*")

    def type_counts(self) -> dict[str, int]:
        """Return the current particle count per species (excluding ``'*'``)."""
        counts = self.particlesPerType()
        names = self._backend().typeNames()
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
