"""Process execution statistics and event-counting analysis plugins."""

from __future__ import annotations

import sys
from collections.abc import Sequence
from typing import IO, Any

import numpy as np

from pykmclib._core.Analysis.ProcessStatistics import (
    ProcessStatistics as _CoreProcessStatistics,
)
from pykmclib._core.Exceptions.Error import Error
from pykmclib.core._coercion import coerce_float
from pykmclib.core.backend._backend import Configuration as _ExtConfiguration
from pykmclib.core.backend.Backend import MPICommons

from .base import KMCAnalysisPlugin

__all__ = ["EventCounter", "ProcessStatistics"]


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


class EventCounter(KMCAnalysisPlugin):
    """Count executions of selected process indices and compute turnover rates.

    Records exact event counts over the measurement window after ``skip_steps``
    (requires ``analysis_interval=1`` so every step is observed).
    """

    def __init__(
        self,
        processes: Sequence[int],
        *,
        skip_steps: int = 0,
    ) -> None:
        super().__init__()
        if not processes:
            raise Error(
                "The 'processes' parameter must be a non-empty sequence of process indices."
            )
        cleaned: list[int] = []
        for proc in processes:
            if (
                isinstance(proc, bool)
                or not isinstance(proc, (int, np.integer))
                or int(proc) < 0
            ):
                raise Error(
                    "Each entry in 'processes' must be a non-negative integer."
                )
            cleaned.append(int(proc))
        if (
            isinstance(skip_steps, bool)
            or not isinstance(skip_steps, (int, np.integer))
            or int(skip_steps) < 0
        ):
            raise Error(
                "The 'skip_steps' parameter must be a non-negative int."
            )

        self._processes: tuple[int, ...] = tuple(dict.fromkeys(cleaned))
        self._skip_steps = int(skip_steps)
        self._n_sites = 0
        self._cpp_config: _ExtConfiguration | None = None
        self._start_time = 0.0
        self._end_time = 0.0
        self._count = 0
        self._per_process: dict[int, int] = dict.fromkeys(self._processes, 0)

    def setup(self, step: int, time: float, configuration: Any) -> None:
        cpp_config = configuration._backend()
        self._cpp_config = (
            cpp_config if isinstance(cpp_config, _ExtConfiguration) else None
        )
        self._n_sites = len(configuration.sites())
        t0 = float(time)
        self._start_time = t0
        self._end_time = t0
        self._count = 0
        self._per_process = dict.fromkeys(self._processes, 0)

    def registerStep(self, step: int, time: float, configuration: Any) -> None:
        now = float(time)
        if step <= self._skip_steps:
            self._start_time = now
            self._end_time = now
            return
        self._end_time = now
        proc = (
            _ExtConfiguration.latestEventProcess(self._cpp_config)
            if self._cpp_config is not None
            else int(configuration.latestEventProcess())
        )
        if proc in self._per_process:
            self._count += 1
            self._per_process[proc] += 1

    def finalize(self) -> None:
        pass

    @property
    def count(self) -> int:
        """Total number of matching events recorded after ``skip_steps``."""
        return self._count

    @property
    def per_process(self) -> dict[int, int]:
        """Event counts broken down by process index."""
        return dict(self._per_process)

    @property
    def elapsed_time(self) -> float:
        """Simulation time spanned by the measurement window."""
        return self._end_time - self._start_time

    @property
    def rate(self) -> float:
        """Total matching events per unit simulation time."""
        dt = self.elapsed_time
        return self._count / dt if dt > 0.0 else 0.0

    def tof(self, n_sites: int | None = None) -> float:
        """Turnover frequency (events per site per unit simulation time)."""
        sites = self._n_sites if n_sites is None else int(n_sites)
        if sites <= 0:
            return 0.0
        return self.rate / float(sites)

    def printResults(self, stream: IO[str] = sys.stdout) -> None:
        """Write a concise event-count and TOF summary."""
        if not MPICommons.isMaster():
            return
        stream.write(
            f"processes    : {list(self._processes)}\n"
            f"skip_steps   : {self._skip_steps}\n"
            f"events       : {self._count}\n"
            f"elapsed_time : {self.elapsed_time:.6e}\n"
            f"rate         : {self.rate:.6e}\n"
            f"tof          : {self.tof():.6e}\n"
        )
