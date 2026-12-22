"""Loop-termination breaker plugins subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from pykmclib._core.Exceptions.Error import Error
from pykmclib._core.PluginInterfaces.KMCBreakerPlugin import (
    KMCBreakerPlugin as _CoreKMCBreakerPlugin,
)

__all__ = ["KMCBreakerPlugin", "TimeLimitBreaker"]


class KMCBreakerPlugin(_CoreKMCBreakerPlugin):
    """Base class for custom KMC loop termination criteria.

    Subclasses
    :class:`pykmclib._core.PluginInterfaces.KMCBreakerPlugin.KMCBreakerPlugin`.
    """

    def setup(self, step: int, time: float, configuration: Any) -> None:
        super().setup(step, time, configuration)

    def evaluate(self, step: int, time: float, configuration: Any) -> bool:  # pyright: ignore[reportIncompatibleMethodOverride]
        return bool(super().evaluate(step, time, configuration))

    def interval(self) -> int:  # pyright: ignore[reportIncompatibleMethodOverride]
        return int(super().interval())


class TimeLimitBreaker(KMCBreakerPlugin):
    """Stop a KMC simulation once simulation time reaches ``max_time``."""

    def __init__(self, max_time: float, *, interval: int = 1) -> None:
        super().__init__()
        if isinstance(max_time, bool) or not isinstance(
            max_time, (int, float, np.integer, np.floating)
        ):
            raise Error("The 'max_time' parameter must be a positive number.")
        limit = float(max_time)
        if not math.isfinite(limit) or limit <= 0.0:
            raise Error(
                "The 'max_time' parameter must be a finite positive number."
            )
        if (
            isinstance(interval, bool)
            or not isinstance(interval, (int, np.integer))
            or int(interval) < 1
        ):
            raise Error("The 'interval' parameter must be a positive integer.")

        self._max_time = limit
        self._interval = int(interval)
        self._triggered = False
        self._stop_step: int | None = None
        self._stop_time: float | None = None

    def setup(self, step: int, time: float, configuration: Any) -> None:
        self._triggered = False
        self._stop_step = None
        self._stop_time = None

    @property
    def max_time(self) -> float:
        """Target simulation time threshold."""
        return self._max_time

    @property
    def triggered(self) -> bool:
        """Whether the breaker stopped the simulation."""
        return self._triggered

    @property
    def stop_step(self) -> int | None:
        """Step at which the breaker fired, or ``None`` if not triggered."""
        return self._stop_step

    @property
    def stop_time(self) -> float | None:
        """Simulation time at which the breaker fired, or ``None`` if not triggered."""
        return self._stop_time

    def interval(self) -> int:
        return self._interval

    def evaluate(self, step: int, time: float, configuration: Any) -> bool:
        if float(time) >= self._max_time:
            self._triggered = True
            self._stop_step = int(step)
            self._stop_time = float(time)
            return True
        return False

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(max_time={self._max_time:.6g}, "
            f"interval={self._interval}, triggered={self._triggered})"
        )
