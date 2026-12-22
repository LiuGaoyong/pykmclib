"""Elementary process classes subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np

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
from .exceptions import Error

__all__ = ["KMCBaseProcess", "KMCBucketProcess", "KMCProcess"]


def _coerce_finite_rate(rate_constant: Any) -> Any:
    """Coerce ``rate_constant`` to float and reject NaN/inf."""
    resolved = coerce_float(rate_constant)
    if isinstance(resolved, float) and not math.isfinite(resolved):
        raise Error(
            "The 'rate_constant' parameter must be a finite non-negative number."
        )
    return resolved


def _coerce_displacement(displacement: Sequence[float]) -> list[float]:
    """Validate and convert a 3D fractional displacement vector to floats."""
    if isinstance(displacement, (str, bytes)) or len(displacement) != 3:
        raise ValueError("displacement must be a 3-element numeric vector")
    vec: list[float] = []
    for component in displacement:
        if isinstance(component, bool):
            raise TypeError("displacement entries must be real numbers")
        conv = coerce_float(component)
        if not isinstance(conv, float):
            raise TypeError("displacement entries must be real numbers")
        vec.append(conv)
    if vec[0] == 0.0 and vec[1] == 0.0 and vec[2] == 0.0:
        raise ValueError("displacement must be non-zero")
    return vec


def _coerce_move_vectors(move_vectors: Any) -> Any:
    """Coerce numeric displacement vectors in ``move_vectors`` to floats."""
    if not isinstance(move_vectors, (list, tuple)):
        return move_vectors
    coerced: list[Any] = []
    for item in move_vectors:
        if not isinstance(item, (tuple, list)) or len(item) != 2:
            return move_vectors
        raw_idx, vec = item
        if isinstance(raw_idx, bool) or not isinstance(
            raw_idx, (int, np.integer)
        ):
            return move_vectors
        idx = int(raw_idx)
        if isinstance(vec, np.ndarray):
            if (
                vec.ndim != 1
                or vec.shape[0] != 3
                or not np.issubdtype(vec.dtype, np.number)
                or np.issubdtype(vec.dtype, np.bool_)
            ):
                return move_vectors
            coerced.append((idx, [float(x) for x in vec.tolist()]))
        elif isinstance(vec, (list, tuple)) and len(vec) == 3:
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
            return move_vectors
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
            rate_constant=_coerce_finite_rate(rate_constant),
        )


class KMCProcess(_CoreKMCProcess):
    """Single-occupancy elementary lattice KMC process.

    Subclasses :class:`pykmclib._core.CoreComponents.KMCProcess.KMCProcess`,
    allowing integer or float ``rate_constant`` and ``coordinates`` inputs and
    providing convenience factories :meth:`hop`, :meth:`site_reaction`, and
    :meth:`pair_reaction`.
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
            rate_constant=_coerce_finite_rate(rate_constant),
        )

    @classmethod
    def hop(
        cls,
        displacement: Sequence[float],
        species: str,
        vacancy: str = "V",
        *,
        basis_sites: Sequence[int] = (0,),
        rate_constant: float = 1.0,
        track_move: bool = True,
    ) -> KMCProcess:
        """Build a two-site swap/diffusion hop ``(species, vacancy) -> (vacancy, species)``.

        :param displacement: 3D fractional displacement ``[dx, dy, dz]`` from
            the origin site to the destination site.
        :param species: Mobile species initially at the origin site.
        :param vacancy: Species (or vacancy) initially at the destination site.
        :param basis_sites: Basis site indices where the origin may sit.
        :param rate_constant: Elementary transition rate constant.
        :param track_move: When ``True`` (default), attach explicit
            ``move_vectors`` so atom IDs and :class:`OnTheFlyMSD` track the hop.
        """
        disp = _coerce_displacement(displacement)
        move_vectors = (
            [(0, disp), (1, [-disp[0], -disp[1], -disp[2]])]
            if track_move
            else None
        )
        return cls(
            coordinates=[[0.0, 0.0, 0.0], disp],
            elements_before=[species, vacancy],
            elements_after=[vacancy, species],
            move_vectors=move_vectors,
            basis_sites=list(basis_sites),
            rate_constant=rate_constant,
        )

    @classmethod
    def site_reaction(
        cls,
        before: str,
        after: str,
        *,
        basis_sites: Sequence[int] = (0,),
        rate_constant: float = 1.0,
    ) -> KMCProcess:
        """Build a single-site reaction ``[before] -> [after]`` (adsorption, desorption, flip)."""
        return cls(
            coordinates=[[0.0, 0.0, 0.0]],
            elements_before=[before],
            elements_after=[after],
            basis_sites=list(basis_sites),
            rate_constant=rate_constant,
        )

    @classmethod
    def pair_reaction(
        cls,
        displacement: Sequence[float],
        before: Sequence[str],
        after: Sequence[str],
        *,
        basis_sites: Sequence[int] = (0,),
        rate_constant: float = 1.0,
        move_vectors: Any = None,
    ) -> KMCProcess:
        """Build a two-site reaction ``before -> after`` separated by ``displacement``."""
        if len(before) != 2 or len(after) != 2:
            raise ValueError(
                "pair_reaction requires 2-element 'before' and 'after' sequences"
            )
        disp = _coerce_displacement(displacement)
        return cls(
            coordinates=[[0.0, 0.0, 0.0], disp],
            elements_before=list(before),
            elements_after=list(after),
            move_vectors=move_vectors,
            basis_sites=list(basis_sites),
            rate_constant=rate_constant,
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
            rate_constant=_coerce_finite_rate(rate_constant),
        )

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(basis_sites={list(self.basisSites())!r}, "
            f"rate_constant={self.rateConstant():.6g})"
        )
