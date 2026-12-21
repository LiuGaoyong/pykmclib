"""Plugin base classes and built-in analysis/breaker plugins subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import inspect
import sys
from collections.abc import Sequence
from typing import IO, Any, TypeVar, cast

import numpy as np

from pykmclib._core.PluginInterfaces.KMCAnalysisPlugin import (
    KMCAnalysisPlugin as _CoreKMCAnalysisPlugin,
)
from pykmclib._core.PluginInterfaces.KMCBreakerPlugin import (
    KMCBreakerPlugin as _CoreKMCBreakerPlugin,
)
from pykmclib._core.PluginInterfaces.KMCRateCalculatorPlugin import (
    KMCRateCalculatorPlugin as _CoreKMCRateCalculatorPlugin,
)
from pykmclib.Backend.Backend import MPICommons

from .exceptions import Error

__all__ = [
    "EventCounter",
    "KMCAnalysisPlugin",
    "KMCBreakerPlugin",
    "KMCRateCalculatorPlugin",
    "TimeAveragedComposition",
    "TimeLimitBreaker",
    "configure_rate_calculator",
]

_RateCalcT = TypeVar("_RateCalcT", bound=_CoreKMCRateCalculatorPlugin)


def configure_rate_calculator(
    cls: type[_RateCalcT], **params: Any
) -> type[_RateCalcT]:
    """Derive a parameterized :class:`KMCRateCalculatorPlugin` subclass.

    KMCLib instantiates custom rate calculators internally as
    ``calculator_cls(configuration)`` with no extra constructor arguments.
    This helper binds class attributes cleanly without boilerplate subclassing.
    """
    if not inspect.isclass(cls) or not issubclass(
        cls, _CoreKMCRateCalculatorPlugin
    ):
        raise TypeError(
            "configure_rate_calculator expects a KMCRateCalculatorPlugin subclass"
        )
    if cls in (_CoreKMCRateCalculatorPlugin, KMCRateCalculatorPlugin):
        raise Error(
            "The rate calculator class must be a concrete subclass of KMCRateCalculatorPlugin."
        )
    if not params:
        return cls
    namespace = dict(params)
    namespace["__module__"] = cls.__module__
    return cast(
        type[_RateCalcT], type(f"{cls.__name__}Configured", (cls,), namespace)
    )


class KMCRateCalculatorPlugin(_CoreKMCRateCalculatorPlugin):
    """Base class for Python custom rate calculators.

    Subclasses
    :class:`pykmclib._core.PluginInterfaces.KMCRateCalculatorPlugin.KMCRateCalculatorPlugin`
    and adds :meth:`configured` for binding parameters without manual wrapper classes.
    """

    @classmethod
    def configured(cls: type[_RateCalcT], **params: Any) -> type[_RateCalcT]:
        """Return a subclass of ``cls`` with the given class attributes bound."""
        return configure_rate_calculator(cls, **params)

    def initialize(self) -> None:
        super().initialize()

    def rate(
        self,
        coords: Any,
        types_before: Any,
        types_after: Any,
        rate_constant: float,
        process_number: int,
        global_coordinate: Any,
    ) -> float:
        return float(
            super().rate(
                coords,
                types_before,
                types_after,
                rate_constant,
                process_number,
                global_coordinate,
            )
        )

    def cutoff(self) -> float | None:  # pyright: ignore[reportIncompatibleMethodOverride]
        return super().cutoff()

    def cacheRates(self) -> bool:  # pyright: ignore[reportIncompatibleMethodOverride]
        return bool(super().cacheRates())

    def excludeFromCaching(self) -> Sequence[int]:  # pyright: ignore[reportIncompatibleMethodOverride]
        return super().excludeFromCaching()


class KMCAnalysisPlugin(_CoreKMCAnalysisPlugin):
    """Base class for on-the-fly KMC analysis plugins.

    Subclasses
    :class:`pykmclib._core.PluginInterfaces.KMCAnalysisPlugin.KMCAnalysisPlugin`.
    """

    def setup(self, step: int, time: float, configuration: Any) -> None:
        super().setup(step, time, configuration)

    def registerStep(self, step: int, time: float, configuration: Any) -> None:
        super().registerStep(step, time, configuration)

    def finalize(self) -> None:
        super().finalize()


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


class TimeAveragedComposition(KMCAnalysisPlugin):
    """Residence-time-weighted block-averaged species counts and coverages.

    Unlike upstream :class:`Composition`, which averages equally over KMC steps
    (introducing a bias whenever the total escape rate depends on the state),
    this plugin weights every configuration by its exact residence time
    ``dt = time - prev_time`` (exact when ``analysis_interval=1``).
    """

    def __init__(self, time_interval: float = 1.0) -> None:
        super().__init__()
        if isinstance(time_interval, bool) or not isinstance(
            time_interval, (int, float, np.integer, np.floating)
        ):
            raise Error("The 'time_interval' parameter must be a number.")
        interval = float(time_interval)
        if interval <= 0.0:
            raise Error("The 'time_interval' parameter must be positive.")
        self._time_interval = interval
        self._type_names: list[str] = []
        self._n_sites = 0
        self._prev_time = 0.0
        self._prev_counts: np.ndarray | None = None
        self._block_start = 0.0
        self._block_time = 0.0
        self._block_weighted: np.ndarray | None = None
        self._total_time = 0.0
        self._total_weighted: np.ndarray | None = None
        self._blocks: list[np.ndarray] = []
        self._block_durations: list[float] = []
        self._block_mid_times: list[float] = []

    def setup(self, step: int, time: float, configuration: Any) -> None:
        self._type_names = [
            str(name) for name in configuration._backend().typeNames()
        ]
        self._n_sites = len(configuration.sites())
        self._prev_time = float(time)
        self._prev_counts = np.asarray(
            configuration.particlesPerType(), dtype=float
        )
        self._block_start = self._prev_time
        self._block_time = 0.0
        self._block_weighted = np.zeros_like(self._prev_counts)
        self._total_time = 0.0
        self._total_weighted = np.zeros_like(self._prev_counts)
        self._blocks = []
        self._block_durations = []
        self._block_mid_times = []

    def registerStep(self, step: int, time: float, configuration: Any) -> None:
        assert self._prev_counts is not None
        assert self._block_weighted is not None
        assert self._total_weighted is not None

        now = float(time)
        dt = now - self._prev_time
        if dt > 0.0:
            self._block_weighted += self._prev_counts * dt
            self._block_time += dt
            self._total_weighted += self._prev_counts * dt
            self._total_time += dt

        if self._block_time >= self._time_interval:
            self._blocks.append(self._block_weighted / self._block_time)
            self._block_durations.append(self._block_time)
            self._block_mid_times.append(0.5 * (self._block_start + now))
            self._block_start = now
            self._block_time = 0.0
            self._block_weighted = np.zeros_like(self._prev_counts)

        self._prev_time = now
        self._prev_counts = np.asarray(
            configuration.particlesPerType(), dtype=float
        )

    def finalize(self) -> None:
        pass

    @property
    def species(self) -> tuple[str, ...]:
        """Non-wildcard species names observed on the configuration."""
        return tuple(name for name in self._type_names if name != "*")

    @property
    def n_blocks(self) -> int:
        """Number of completed averaging blocks."""
        return len(self._blocks)

    def times(self) -> np.ndarray:
        """Midpoint times of all completed blocks."""
        return np.asarray(self._block_mid_times, dtype=float)

    def _species_index(self, species: str) -> int:
        if species not in self._type_names or species == "*":
            raise KeyError(f"Unknown species {species!r}")
        return self._type_names.index(species)

    def block_counts(self, species: str) -> np.ndarray:
        """Time-averaged particle count of ``species`` in each completed block."""
        idx = self._species_index(species)
        if not self._blocks:
            return np.empty(0, dtype=float)
        return np.asarray([block[idx] for block in self._blocks], dtype=float)

    def block_coverages(self, species: str) -> np.ndarray:
        """Time-averaged fractional coverage of ``species`` in each completed block."""
        if self._n_sites <= 0:
            return np.empty(0, dtype=float)
        return self.block_counts(species) / float(self._n_sites)

    def mean_counts(self, *, skip_blocks: int = 0) -> dict[str, float]:
        """Time-weighted mean particle count per species after ``skip_blocks``."""
        if skip_blocks < 0:
            raise ValueError("skip_blocks must be non-negative")
        if self._blocks and skip_blocks < len(self._blocks):
            blocks = np.asarray(self._blocks[skip_blocks:], dtype=float)
            weights = np.asarray(
                self._block_durations[skip_blocks:], dtype=float
            )
            means = np.average(blocks, axis=0, weights=weights)
        elif skip_blocks == 0 and self._total_time > 0.0:
            assert self._total_weighted is not None
            means = self._total_weighted / self._total_time
        elif self._prev_counts is not None:
            means = self._prev_counts
        else:
            return {}
        return {
            name: float(means[idx])
            for idx, name in enumerate(self._type_names)
            if name != "*"
        }

    def mean_coverages(self, *, skip_blocks: int = 0) -> dict[str, float]:
        """Time-weighted mean coverage per species after ``skip_blocks``."""
        if self._n_sites <= 0:
            return {}
        return {
            name: count / float(self._n_sites)
            for name, count in self.mean_counts(skip_blocks=skip_blocks).items()
        }

    def std_errors(self, *, skip_blocks: int = 0) -> dict[str, float]:
        """Standard error of the mean coverage across blocks after ``skip_blocks``."""
        if skip_blocks < 0:
            raise ValueError("skip_blocks must be non-negative")
        selected = self._blocks[skip_blocks:]
        if len(selected) < 2 or self._n_sites <= 0:
            return {name: 0.0 for name in self.species}
        coverages = np.asarray(selected, dtype=float) / float(self._n_sites)
        sems = np.std(coverages, axis=0, ddof=1) / np.sqrt(len(selected))
        return {
            name: float(sems[idx])
            for idx, name in enumerate(self._type_names)
            if name != "*"
        }

    def printResults(self, stream: IO[str] = sys.stdout) -> None:
        """Write block-averaged time-weighted counts in tabular form."""
        if not MPICommons.isMaster():
            return
        names = [name for name in self._type_names if name != "*"]
        header = " ".join(f"{col:>15s}" for col in ["time", *names])
        stream.write(header + "\n")
        indices = [self._type_names.index(name) for name in names]
        for mid_time, block in zip(
            self._block_mid_times, self._blocks, strict=True
        ):
            values = [mid_time, *(float(block[i]) for i in indices)]
            stream.write(" ".join(f"{val:15.6e}" for val in values) + "\n")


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
        self._start_time = 0.0
        self._end_time = 0.0
        self._count = 0
        self._per_process: dict[int, int] = dict.fromkeys(self._processes, 0)

    def setup(self, step: int, time: float, configuration: Any) -> None:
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
        proc = int(configuration.latestEventProcess())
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


class TimeLimitBreaker(KMCBreakerPlugin):
    """Stop a KMC simulation once simulation time reaches ``max_time``."""

    def __init__(self, max_time: float, *, interval: int = 1) -> None:
        super().__init__()
        if isinstance(max_time, bool) or not isinstance(
            max_time, (int, float, np.integer, np.floating)
        ):
            raise Error("The 'max_time' parameter must be a positive number.")
        limit = float(max_time)
        if limit <= 0.0:
            raise Error("The 'max_time' parameter must be positive.")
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
