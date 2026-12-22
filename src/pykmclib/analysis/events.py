"""Process execution statistics and event-counting analysis plugins."""

from __future__ import annotations

import math
import sys
from collections.abc import Iterable, Sequence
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
        if isinstance(resolved, float) and not math.isfinite(resolved):
            raise Error(
                "The 'time_interval' parameter must be a finite positive number."
            )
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
    (requires ``analysis_interval=1`` so every step is observed).  When
    ``block_steps`` is given, also records per-block event counts and durations
    for ratio-estimator block standard errors via :meth:`tof_error`.
    """

    def __init__(
        self,
        processes: Sequence[int],
        *,
        skip_steps: int = 0,
        block_steps: int | None = None,
    ) -> None:
        super().__init__()
        if isinstance(processes, (str, bytes)) or not isinstance(
            processes, Iterable
        ):
            raise Error(
                "The 'processes' parameter must be a non-empty sequence of process indices."
            )
        raw_procs = list(processes)
        if not raw_procs:
            raise Error(
                "The 'processes' parameter must be a non-empty sequence of process indices."
            )
        cleaned: list[int] = []
        for proc in raw_procs:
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
        resolved_block_steps = 0
        if block_steps is not None:
            if (
                isinstance(block_steps, bool)
                or not isinstance(block_steps, (int, np.integer))
                or int(block_steps) < 1
            ):
                raise Error(
                    "The 'block_steps' parameter must be a positive integer."
                )
            resolved_block_steps = int(block_steps)

        self._processes: tuple[int, ...] = tuple(dict.fromkeys(cleaned))
        self._skip_steps = int(skip_steps)
        self._block_steps = resolved_block_steps
        self._n_sites = 0
        self._initialized = False
        self._cpp_config: _ExtConfiguration | None = None
        self._last_step = 0
        self._start_time = 0.0
        self._end_time = 0.0
        self._count = 0
        self._per_process: dict[int, int] = dict.fromkeys(self._processes, 0)
        self._block_start_time = 0.0
        self._block_step_count = 0
        self._block_events = 0
        self._block_event_counts: list[int] = []
        self._block_durations: list[float] = []

    def setup(self, step: int, time: float, configuration: Any) -> None:
        cpp_config = configuration._backend()
        self._cpp_config = (
            cpp_config if isinstance(cpp_config, _ExtConfiguration) else None
        )
        self._n_sites = len(configuration.sites())
        self._initialized = True
        t0 = float(time)
        self._last_step = int(step)
        self._start_time = t0
        self._end_time = t0
        self._count = 0
        self._per_process = dict.fromkeys(self._processes, 0)
        self._block_start_time = t0
        self._block_step_count = 0
        self._block_events = 0
        self._block_event_counts = []
        self._block_durations = []

    def registerStep(self, step: int, time: float, configuration: Any) -> None:
        if not self._initialized:
            raise Error(
                "EventCounter.setup() must be called before registerStep()."
            )
        cur_step = int(step)
        if cur_step - self._last_step != 1:
            raise Error(
                "EventCounter requires analysis_interval=1 so every KMC step "
                f"is observed (jumped from step {self._last_step} to {cur_step})."
            )
        self._last_step = cur_step
        now = float(time)
        if cur_step <= self._skip_steps:
            self._start_time = now
            self._end_time = now
            self._block_start_time = now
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
            self._block_events += 1
        if self._block_steps > 0:
            self._block_step_count += 1
            if self._block_step_count >= self._block_steps:
                dt = now - self._block_start_time
                if dt > 0.0:
                    self._block_event_counts.append(self._block_events)
                    self._block_durations.append(dt)
                self._block_start_time = now
                self._block_step_count = 0
                self._block_events = 0

    def _export_cpp_state(
        self,
    ) -> tuple[
        int,
        int,
        float,
        float,
        int,
        list[int],
        list[int],
        float,
        int,
        int,
    ]:
        procs = list(self._processes)
        counts = [self._per_process[p] for p in procs]
        return (
            self._skip_steps,
            self._block_steps,
            self._start_time,
            self._end_time,
            self._count,
            procs,
            counts,
            self._block_start_time,
            self._block_step_count,
            self._block_events,
        )

    def _import_cpp_state(self, state: tuple[Any, ...], done: int) -> None:
        (
            start_time,
            end_time,
            count,
            per_proc_counts,
            block_start_time,
            block_step_count,
            block_events,
            new_block_events,
            new_block_durations,
        ) = state
        self._last_step += int(done)
        self._start_time = float(start_time)
        self._end_time = float(end_time)
        self._count = int(count)
        for proc, val in zip(self._processes, per_proc_counts, strict=True):
            self._per_process[proc] = int(val)
        self._block_start_time = float(block_start_time)
        self._block_step_count = int(block_step_count)
        self._block_events = int(block_events)
        if new_block_events:
            self._block_event_counts.extend(int(v) for v in new_block_events)
            self._block_durations.extend(float(v) for v in new_block_durations)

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

    def _resolve_n_sites(self, n_sites: int | None) -> int:
        if n_sites is None:
            return self._n_sites
        if isinstance(n_sites, bool) or not isinstance(
            n_sites, (int, np.integer)
        ):
            raise TypeError("n_sites must be a positive integer")
        sites = int(n_sites)
        if sites <= 0:
            raise ValueError(f"n_sites must be positive, got {sites}")
        return sites

    def tof(self, n_sites: int | None = None) -> float:
        """Turnover frequency (events per site per unit simulation time)."""
        sites = self._resolve_n_sites(n_sites)
        if sites <= 0:
            return 0.0
        return self.rate / float(sites)

    def tof_error(self, n_sites: int | None = None) -> float:
        """Standard error of :meth:`tof` via ratio-estimator block averaging.

        When ``block_steps`` produced at least two completed blocks, computes
        the exact delta-method standard error for the ratio estimator
        ``sum(N_b) / (n_sites * sum(dt_b))``; otherwise falls back to the
        Poisson counting bound ``tof / sqrt(count)``.
        """
        sites = self._resolve_n_sites(n_sites)
        if sites <= 0:
            return 0.0
        if len(self._block_event_counts) >= 2:
            counts = np.asarray(self._block_event_counts, dtype=float)
            durations = np.asarray(self._block_durations, dtype=float)
            total_dt = float(np.sum(durations))
            if total_dt > 0.0:
                n_blk = len(counts)
                r_hat = float(np.sum(counts)) / (float(sites) * total_dt)
                residuals = counts - float(sites) * r_hat * durations
                return float(
                    math.sqrt(
                        (n_blk / (n_blk - 1.0)) * float(np.sum(residuals**2))
                    )
                    / (float(sites) * total_dt)
                )
        return self.tof(sites) / math.sqrt(self._count) if self._count else 0.0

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

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(processes={list(self._processes)!r}, "
            f"skip_steps={self._skip_steps}, count={self._count})"
        )
