"""Time-step distribution analysis plugin subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import math

from pykmclib._core.Analysis.TimeStepDistribution import (
    TimeStepDistribution as _CoreTimeStepDistribution,
)
from pykmclib._core.Exceptions.Error import Error
from pykmclib.core._coercion import coerce_float

__all__ = ["TimeStepDistribution"]


class TimeStepDistribution(_CoreTimeStepDistribution):
    """KMC time-step histogram analysis plugin.

    Subclasses
    :class:`pykmclib._core.Analysis.TimeStepDistribution.TimeStepDistribution`,
    accepting integer or float ``binsize``.
    """

    def __init__(self, binsize: float | None = None) -> None:
        resolved = coerce_float(binsize)
        if isinstance(resolved, float) and not math.isfinite(resolved):
            raise Error(
                "The 'binsize' parameter must be a finite positive number."
            )
        super().__init__(binsize=resolved)
        self._binsize = 1.0 if resolved is None else float(resolved)

    def __repr__(self) -> str:
        return f"{type(self).__name__}(binsize={self._binsize:.6g})"
