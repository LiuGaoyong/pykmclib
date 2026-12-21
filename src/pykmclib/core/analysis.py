"""Built-in upstream analysis plugins subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from collections.abc import Sequence

from pykmclib._core.Analysis.Composition import (
    Composition as _CoreComposition,
)
from pykmclib._core.Analysis.OnTheFlyMSD import (
    OnTheFlyMSD as _CoreOnTheFlyMSD,
)
from pykmclib._core.Analysis.ProcessStatistics import (
    ProcessStatistics as _CoreProcessStatistics,
)
from pykmclib._core.Analysis.TimeStepDistribution import (
    TimeStepDistribution as _CoreTimeStepDistribution,
)

from ._coercion import coerce_float

__all__ = [
    "Composition",
    "OnTheFlyMSD",
    "ProcessStatistics",
    "TimeStepDistribution",
]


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


class Composition(_CoreComposition):
    """Step-averaged composition analysis plugin (upstream compatible).

    Subclasses :class:`pykmclib._core.Analysis.Composition.Composition`,
    accepting integer or float ``time_interval``.  For exact residence-time
    weighting, prefer :class:`pykmclib.core.TimeAveragedComposition`.
    """

    def __init__(self, time_interval: float | None = None) -> None:
        resolved = coerce_float(time_interval)
        super().__init__(time_interval=resolved)
        self._time_interval = 1.0 if resolved is None else float(resolved)

    def __repr__(self) -> str:
        return f"{type(self).__name__}(time_interval={self._time_interval:.6g})"


class ProcessStatistics(_CoreProcessStatistics):
    """Process execution statistics analysis plugin.

    Subclasses
    :class:`pykmclib._core.Analysis.ProcessStatistics.ProcessStatistics`,
    accepting integer or float ``time_interval``.
    """

    def __init__(
        self,
        processes: Sequence[int] | None = None,
        time_interval: float | None = None,
        spatially_resolved: bool | None = None,
    ) -> None:
        resolved = coerce_float(time_interval)
        super().__init__(
            processes=processes,
            time_interval=resolved,
            spatially_resolved=spatially_resolved,
        )
        self._processes = [int(p) for p in processes] if processes else []
        self._time_interval = 1.0 if resolved is None else float(resolved)

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}("
            f"processes={self._processes!r}, "
            f"time_interval={self._time_interval:.6g})"
        )


class TimeStepDistribution(_CoreTimeStepDistribution):
    """KMC time-step histogram analysis plugin.

    Subclasses
    :class:`pykmclib._core.Analysis.TimeStepDistribution.TimeStepDistribution`,
    accepting integer or float ``binsize``.
    """

    def __init__(self, binsize: float | None = None) -> None:
        resolved = coerce_float(binsize)
        super().__init__(binsize=resolved)
        self._binsize = 1.0 if resolved is None else float(resolved)

    def __repr__(self) -> str:
        return f"{type(self).__name__}(binsize={self._binsize:.6g})"
