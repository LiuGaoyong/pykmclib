"""Simulation control parameters subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import math

from pykmclib._core.CoreComponents.KMCControlParameters import (
    KMCControlParameters as _CoreKMCControlParameters,
)

from ._coercion import coerce_float
from .exceptions import Error

__all__ = ["KMCControlParameters"]


class KMCControlParameters(_CoreKMCControlParameters):
    """Control parameters governing a KMC simulation run.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCControlParameters.KMCControlParameters`,
    accepting integer or float ``dump_time_interval`` and exposing Pythonic
    read-only properties.
    """

    def __init__(
        self,
        number_of_steps: int | None = None,
        dump_interval: int | None = None,
        analysis_interval: int | None = None,
        seed: int | None = None,
        dump_time_interval: float | None = None,
        rng_type: str | None = None,
    ) -> None:
        resolved_dti = coerce_float(dump_time_interval)
        if isinstance(resolved_dti, float) and not math.isfinite(resolved_dti):
            raise Error(
                "The 'dump_time_interval' parameter must be a finite positive number."
            )
        super().__init__(
            number_of_steps=number_of_steps,
            dump_interval=dump_interval,
            analysis_interval=analysis_interval,
            seed=seed,
            dump_time_interval=resolved_dti,
            rng_type=rng_type,
        )

    @property
    def number_of_steps(self) -> int:
        """Total number of KMC steps to execute."""
        return int(self.numberOfSteps())

    @property
    def dump_interval(self) -> int | None:
        """Step interval between trajectory dumps, or ``None``."""
        val = self.dumpInterval()
        return None if val is None else int(val)

    @property
    def dump_time_interval(self) -> float | None:
        """Simulation-time interval between trajectory dumps, or ``None``."""
        val = self.dumpTimeInterval()
        return None if val is None else float(val)

    @property
    def analysis_interval(self) -> int:
        """Step interval between calls to analysis plugins."""
        return int(self.analysisInterval())

    @property
    def rng_seed(self) -> int:
        """Random number generator seed (non-shadowing alias for ``seed()``)."""
        return int(self.seed())

    @property
    def time_seed(self) -> bool:
        """Whether the RNG is seeded from wall-clock time."""
        return bool(self.timeSeed())

    @property
    def rng_type(self) -> int:
        """Backend RNG enum value."""
        return int(self.rngType())

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(number_of_steps={self.number_of_steps}, "
            f"dump_interval={self.dump_interval}, "
            f"analysis_interval={self.analysis_interval})"
        )
