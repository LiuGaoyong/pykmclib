"""Composition and residence-time-weighted coverage analysis plugins."""

from __future__ import annotations

import math
import sys
from typing import IO, Any

import numpy as np

from pykmclib._core.Analysis.Composition import (
    Composition as _CoreComposition,
)
from pykmclib._core.Exceptions.Error import Error
from pykmclib.core._coercion import coerce_float
from pykmclib.core.backend._backend import Configuration as _ExtConfiguration
from pykmclib.core.backend.Backend import MPICommons

from .base import KMCAnalysisPlugin

__all__ = ["Composition", "TimeAveragedComposition"]


class Composition(_CoreComposition):
    """Step-averaged composition analysis plugin (upstream compatible).

    Subclasses :class:`pykmclib._core.Analysis.Composition.Composition`,
    accepting integer or float ``time_interval``.  For exact residence-time
    weighting, prefer :class:`TimeAveragedComposition`.
    """

    def __init__(self, time_interval: float | None = None) -> None:
        resolved = coerce_float(time_interval)
        if isinstance(resolved, float) and not math.isfinite(resolved):
            raise Error(
                "The 'time_interval' parameter must be a finite positive number."
            )
        super().__init__(time_interval=resolved)
        self._time_interval = 1.0 if resolved is None else float(resolved)

    def __repr__(self) -> str:
        return f"{type(self).__name__}(time_interval={self._time_interval:.6g})"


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
        if not math.isfinite(interval) or interval <= 0.0:
            raise Error(
                "The 'time_interval' parameter must be a finite positive number."
            )
        self._time_interval = interval
        self._type_names: list[str] = []
        self._n_types = 0
        self._n_sites = 0
        self._cpp_config: _ExtConfiguration | None = None
        self._prev_time = 0.0
        self._prev_counts: list[int] | None = None
        self._block_start = 0.0
        self._block_time = 0.0
        self._block_weighted: list[float] | None = None
        self._total_time = 0.0
        self._total_weighted: list[float] | None = None
        self._blocks: list[list[float]] = []
        self._block_durations: list[float] = []
        self._block_mid_times: list[float] = []

    def setup(self, step: int, time: float, configuration: Any) -> None:
        cpp_config = configuration._backend()
        self._cpp_config = (
            cpp_config if isinstance(cpp_config, _ExtConfiguration) else None
        )
        self._type_names = [str(name) for name in cpp_config.typeNames()]
        self._n_types = len(self._type_names)
        self._n_sites = len(configuration.sites())
        self._prev_time = float(time)
        counts = (
            _ExtConfiguration.particlesPerType(self._cpp_config)
            if self._cpp_config is not None
            else list(configuration.particlesPerType())
        )
        self._prev_counts = counts
        self._block_start = self._prev_time
        self._block_time = 0.0
        self._block_weighted = [0.0] * self._n_types
        self._total_time = 0.0
        self._total_weighted = [0.0] * self._n_types
        self._blocks = []
        self._block_durations = []
        self._block_mid_times = []

    def registerStep(self, step: int, time: float, configuration: Any) -> None:
        prev_counts = self._prev_counts
        block_weighted = self._block_weighted
        total_weighted = self._total_weighted
        if (
            prev_counts is None
            or block_weighted is None
            or total_weighted is None
        ):
            raise Error(
                "TimeAveragedComposition.setup() must be called before registerStep()."
            )

        now = float(time)
        dt = now - self._prev_time
        if dt > 0.0:
            for idx in range(self._n_types):
                delta = prev_counts[idx] * dt
                block_weighted[idx] += delta
                total_weighted[idx] += delta
            self._block_time += dt
            self._total_time += dt

        if self._block_time >= self._time_interval:
            inv_bt = 1.0 / self._block_time
            self._blocks.append([val * inv_bt for val in block_weighted])
            self._block_durations.append(self._block_time)
            self._block_mid_times.append(0.5 * (self._block_start + now))
            self._block_start = now
            self._block_time = 0.0
            for idx in range(self._n_types):
                block_weighted[idx] = 0.0

        self._prev_time = now
        if self._cpp_config is not None:
            self._prev_counts = _ExtConfiguration.particlesPerType(
                self._cpp_config
            )
        else:
            self._prev_counts = list(configuration.particlesPerType())

    def _export_cpp_state(
        self,
    ) -> tuple[
        float,
        float,
        list[int],
        float,
        float,
        list[float],
        float,
        list[float],
    ]:
        if (
            self._prev_counts is None
            or self._block_weighted is None
            or self._total_weighted is None
        ):
            raise Error(
                "TimeAveragedComposition.setup() must be called before stepping."
            )
        return (
            self._time_interval,
            self._prev_time,
            self._prev_counts,
            self._block_start,
            self._block_time,
            self._block_weighted,
            self._total_time,
            self._total_weighted,
        )

    def _import_cpp_state(self, state: tuple[Any, ...]) -> None:
        (
            prev_time,
            prev_counts,
            block_start,
            block_time,
            block_weighted,
            total_time,
            total_weighted,
            new_blocks,
            new_durations,
            new_mid_times,
        ) = state
        self._prev_time = float(prev_time)
        self._prev_counts = list(prev_counts)
        self._block_start = float(block_start)
        self._block_time = float(block_time)
        self._block_weighted = list(block_weighted)
        self._total_time = float(total_time)
        self._total_weighted = list(total_weighted)
        if new_blocks:
            self._blocks.extend(new_blocks)
            self._block_durations.extend(new_durations)
            self._block_mid_times.extend(new_mid_times)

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
        """Time-weighted mean particle count per species after ``skip_blocks``.

        Includes the trailing partial block (if any) so no simulated time after
        the skipped warm-up blocks is discarded.
        """
        if isinstance(skip_blocks, bool) or not isinstance(
            skip_blocks, (int, np.integer)
        ):
            raise TypeError("skip_blocks must be a non-negative integer")
        skip_blocks = int(skip_blocks)
        if skip_blocks < 0:
            raise ValueError("skip_blocks must be non-negative")
        if skip_blocks > 0 and skip_blocks >= len(self._blocks):
            raise ValueError(
                f"skip_blocks ({skip_blocks}) must be less than "
                f"n_blocks ({len(self._blocks)})"
            )
        if (
            skip_blocks == 0
            and self._total_time > 0.0
            and self._total_weighted is not None
        ):
            means = np.asarray(self._total_weighted, dtype=float) / float(
                self._total_time
            )
        elif self._blocks and skip_blocks < len(self._blocks):
            blocks = np.asarray(self._blocks[skip_blocks:], dtype=float)
            weights = np.asarray(
                self._block_durations[skip_blocks:], dtype=float
            )
            integral = np.sum(blocks * weights[:, None], axis=0)
            total_dur = float(np.sum(weights))
            if self._block_time > 0.0 and self._block_weighted is not None:
                integral = integral + np.asarray(
                    self._block_weighted, dtype=float
                )
                total_dur += self._block_time
            means = integral / total_dur
        elif self._prev_counts is not None:
            means = np.asarray(self._prev_counts, dtype=float)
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
        """Ratio-estimator block standard error of mean coverage after ``skip_blocks``.

        Uses the exact duration-weighted delta-method formula across completed
        blocks, which reduces identically to ``std(ddof=1) / sqrt(n_blocks)``
        when all blocks have equal duration and remains unbiased when block
        durations vary in stiff kMC simulations.
        """
        if isinstance(skip_blocks, bool) or not isinstance(
            skip_blocks, (int, np.integer)
        ):
            raise TypeError("skip_blocks must be a non-negative integer")
        skip_blocks = int(skip_blocks)
        if skip_blocks < 0:
            raise ValueError("skip_blocks must be non-negative")
        selected = self._blocks[skip_blocks:]
        if len(selected) < 2 or self._n_sites <= 0:
            return {name: 0.0 for name in self.species}
        coverages = np.asarray(selected, dtype=float) / float(self._n_sites)
        durations = np.asarray(self._block_durations[skip_blocks:], dtype=float)
        total_dur = float(np.sum(durations))
        if total_dur <= 0.0:
            return {name: 0.0 for name in self.species}
        n_blk = len(selected)
        weighted_mean = np.sum(coverages * durations[:, None], axis=0) / (
            total_dur
        )
        residuals = durations[:, None] * (coverages - weighted_mean[None, :])
        sems = (
            np.sqrt((n_blk / (n_blk - 1.0)) * np.sum(residuals**2, axis=0))
            / total_dur
        )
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
        if (
            not self._blocks
            and self._block_time > 0.0
            and self._block_weighted is not None
        ):
            inv_bt = 1.0 / self._block_time
            mid_time = self._block_start + 0.5 * self._block_time
            values = [
                mid_time,
                *(float(self._block_weighted[i] * inv_bt) for i in indices),
            ]
            stream.write(" ".join(f"{val:15.6e}" for val in values) + "\n")

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(time_interval={self._time_interval:.6g}, "
            f"n_blocks={self.n_blocks})"
        )
