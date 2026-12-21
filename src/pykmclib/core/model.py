"""Lattice KMC model class and output/clock utilities subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import contextlib
import io
import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

from pykmclib._core.CoreComponents.KMCConfiguration import (
    KMCConfiguration as _CoreKMCConfiguration,
)
from pykmclib._core.CoreComponents.KMCControlParameters import (
    KMCControlParameters as _CoreKMCControlParameters,
)
from pykmclib._core.CoreComponents.KMCInteractions import (
    KMCInteractions as _CoreKMCInteractions,
)
from pykmclib._core.CoreComponents.KMCLatticeModel import (
    KMCLatticeModel as _CoreKMCLatticeModel,
)
from pykmclib._core.PluginInterfaces.KMCAnalysisPlugin import (
    KMCAnalysisPlugin as _CoreKMCAnalysisPlugin,
)
from pykmclib._core.PluginInterfaces.KMCBreakerPlugin import (
    KMCBreakerPlugin as _CoreKMCBreakerPlugin,
)

__all__ = ["KMCLatticeModel", "simulation_time", "suppress_output"]


@contextlib.contextmanager
def suppress_output() -> Iterator[None]:
    """Silence ``KMCLib:`` progress banners written to ``sys.stdout``."""
    with contextlib.redirect_stdout(io.StringIO()):
        yield


def simulation_time(model: _CoreKMCLatticeModel) -> float:
    """Return the current simulation clock of ``model`` (``0.0`` before running).

    Works on both :class:`pykmclib.core.KMCLatticeModel` and raw
    :class:`pykmclib._core.CoreComponents.KMCLatticeModel.KMCLatticeModel`
    instances without requiring callers to touch private name-mangled attributes.
    """
    timer = getattr(model, "_KMCLatticeModel__cpp_timer", None)
    if timer is None:
        return 0.0
    return float(timer.simulationTime())


class KMCLatticeModel(_CoreKMCLatticeModel):
    """Central lattice kinetic Monte Carlo simulation driver.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCLatticeModel.KMCLatticeModel`,
    adding :attr:`simulation_time`, :attr:`configuration`,
    :attr:`interactions`, ``quiet=True`` execution, :class:`pathlib.Path`
    trajectory support, and empty-list tolerance for ``analysis`` / ``breakers``.
    """

    def __init__(
        self,
        configuration: _CoreKMCConfiguration | None = None,
        interactions: _CoreKMCInteractions | None = None,
    ) -> None:
        super().__init__(
            configuration=configuration,
            interactions=interactions,
        )
        self._configuration = configuration
        self._interactions = interactions

    @property
    def simulation_time(self) -> float:
        """Current simulation time of the C++ timer (``0.0`` before running)."""
        return simulation_time(self)

    @property
    def configuration(self) -> Any:
        """The :class:`KMCConfiguration` bound to this model."""
        return self._configuration

    @property
    def interactions(self) -> Any:
        """The :class:`KMCInteractions` bound to this model."""
        return self._interactions

    def run(
        self,
        control_parameters: _CoreKMCControlParameters | None = None,
        trajectory_filename: str | os.PathLike[str] | None = None,
        trajectory_type: str | None = None,
        analysis: Sequence[_CoreKMCAnalysisPlugin] | None = None,
        breakers: Sequence[_CoreKMCBreakerPlugin] | None = None,
        *,
        quiet: bool = False,
    ) -> None:
        """Run the KMC simulation loop.

        :param control_parameters: Simulation step and RNG control parameters.
        :param trajectory_filename: Output trajectory path (``str`` or
            :class:`pathlib.Path`), or ``None`` to skip trajectory output.
        :param trajectory_type: ``"lattice"`` (default) or ``"xyz"``.
        :param analysis: Sequence of analysis plugins (empty sequence is
            treated as ``None``).
        :param breakers: Sequence of breaker plugins (empty sequence is
            treated as ``None``).
        :param quiet: When ``True``, suppress ``KMCLib:`` progress banners
            printed to ``stdout``.
        """
        resolved_trajectory: str | None
        if isinstance(trajectory_filename, os.PathLike):
            path = Path(trajectory_filename)
            path.parent.mkdir(parents=True, exist_ok=True)
            resolved_trajectory = os.fspath(path)
        else:
            resolved_trajectory = trajectory_filename

        resolved_analysis = (
            None
            if analysis is not None
            and isinstance(analysis, (list, tuple))
            and len(analysis) == 0
            else analysis
        )
        resolved_breakers = (
            None
            if breakers is not None
            and isinstance(breakers, (list, tuple))
            and len(breakers) == 0
            else breakers
        )

        context = suppress_output() if quiet else contextlib.nullcontext()
        with context:
            super().run(
                control_parameters=control_parameters,
                trajectory_filename=resolved_trajectory,
                trajectory_type=trajectory_type,
                analysis=resolved_analysis,
                breakers=resolved_breakers,
            )

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(n_sites={len(self.configuration.sites())}, "
            f"simulation_time={self.simulation_time:.6g})"
        )
