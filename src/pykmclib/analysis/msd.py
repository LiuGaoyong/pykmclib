"""Mean square displacement analysis plugin subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import math

from pykmclib._core.Analysis.OnTheFlyMSD import (
    OnTheFlyMSD as _CoreOnTheFlyMSD,
)
from pykmclib.core._coercion import coerce_float
from pykmclib.core.exceptions import Error

__all__ = ["OnTheFlyMSD"]


class OnTheFlyMSD(_CoreOnTheFlyMSD):
    """On-the-fly mean square displacement analysis plugin.

    Subclasses :class:`pykmclib._core.Analysis.OnTheFlyMSD.OnTheFlyMSD`,
    accepting integer or float ``t_max``.
    """

    def __init__(
        self,
        history_steps: int | None = None,
        n_bins: int | None = None,
        t_max: float | None = None,
        track_type: str | None = None,
    ) -> None:
        resolved_t_max = coerce_float(t_max)
        if isinstance(resolved_t_max, float) and not math.isfinite(
            resolved_t_max
        ):
            raise Error(
                "The 't_max' parameter must be a finite positive number."
            )
        super().__init__(
            history_steps=history_steps,
            n_bins=n_bins,
            t_max=resolved_t_max,
            track_type=track_type,
        )
        self._history_steps = 5 if history_steps is None else int(history_steps)
        self._n_bins = 100 if n_bins is None else int(n_bins)
        self._t_max = 100.0 if resolved_t_max is None else float(resolved_t_max)
        self._track_type = str(track_type)

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}("
            f"track_type={self._track_type!r}, "
            f"history_steps={self._history_steps}, "
            f"n_bins={self._n_bins}, "
            f"t_max={self._t_max:.6g})"
        )
