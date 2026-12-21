"""Elementary process classes subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from pykmclib._core.CoreComponents.KMCBaseProcess import (
    KMCBaseProcess as _CoreKMCBaseProcess,
)
from pykmclib._core.CoreComponents.KMCBucketProcess import (
    KMCBucketProcess as _CoreKMCBucketProcess,
)
from pykmclib._core.CoreComponents.KMCProcess import (
    KMCProcess as _CoreKMCProcess,
)

from ._coercion import coerce_float, coerce_float_matrix

__all__ = ["KMCBaseProcess", "KMCBucketProcess", "KMCProcess"]


def _coerce_move_vectors(move_vectors: Any) -> Any:
    """Coerce numeric displacement vectors in ``move_vectors`` to floats."""
    if not isinstance(move_vectors, (list, tuple)):
        return move_vectors
    coerced: list[Any] = []
    for item in move_vectors:
        if not isinstance(item, tuple) or len(item) != 2:
            return move_vectors
        idx, vec = item
        if isinstance(vec, (list, tuple)) and len(vec) == 3:
            vec_floats: list[float] = []
            for component in vec:
                if isinstance(component, bool):
                    return move_vectors
                conv = coerce_float(component)
                if not isinstance(conv, float):
                    return move_vectors
                vec_floats.append(conv)
            coerced.append((idx, vec_floats))
        else:
            coerced.append(item)
    return coerced


class KMCBaseProcess(_CoreKMCBaseProcess):
    """Base class for elementary KMC processes.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCBaseProcess.KMCBaseProcess`.
    """

    def __init__(
        self,
        coordinates: Any = None,
        basis_sites: Sequence[int] | None = None,
        rate_constant: float | None = None,
    ) -> None:
        super().__init__(
            coordinates=coerce_float_matrix(coordinates),
            basis_sites=basis_sites,
            rate_constant=coerce_float(rate_constant),
        )


class KMCProcess(_CoreKMCProcess):
    """Single-occupancy elementary lattice KMC process.

    Subclasses :class:`pykmclib._core.CoreComponents.KMCProcess.KMCProcess`,
    allowing integer or float ``rate_constant`` and ``coordinates`` inputs.
    """

    def __init__(
        self,
        coordinates: Any = None,
        elements_before: Sequence[str] | None = None,
        elements_after: Sequence[str] | None = None,
        move_vectors: Any = None,
        basis_sites: Sequence[int] | None = None,
        rate_constant: float | None = None,
    ) -> None:
        super().__init__(
            coordinates=coerce_float_matrix(coordinates),
            elements_before=list(elements_before)
            if isinstance(elements_before, tuple)
            else elements_before,
            elements_after=list(elements_after)
            if isinstance(elements_after, tuple)
            else elements_after,
            move_vectors=_coerce_move_vectors(move_vectors),
            basis_sites=basis_sites,
            rate_constant=coerce_float(rate_constant),
        )

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(before={self.elementsBefore()!r}, "
            f"after={self.elementsAfter()!r}, "
            f"rate_constant={self.rateConstant():.6g})"
        )


class KMCBucketProcess(_CoreKMCBucketProcess):
    """Multi-particle bucket elementary lattice KMC process.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCBucketProcess.KMCBucketProcess`,
    allowing integer or float ``rate_constant`` and ``coordinates`` inputs.
    """

    def __init__(
        self,
        coordinates: Any = None,
        minimum_match: Any = None,
        update: Any = None,
        basis_sites: Sequence[int] | None = None,
        rate_constant: float | None = None,
    ) -> None:
        super().__init__(
            coordinates=coerce_float_matrix(coordinates),
            minimum_match=minimum_match,
            update=update,
            basis_sites=basis_sites,
            rate_constant=coerce_float(rate_constant),
        )

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(basis_sites={list(self.basisSites())!r}, "
            f"rate_constant={self.rateConstant():.6g})"
        )
