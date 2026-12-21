"""Analysis plugin base class subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from typing import Any

from pykmclib._core.PluginInterfaces.KMCAnalysisPlugin import (
    KMCAnalysisPlugin as _CoreKMCAnalysisPlugin,
)

__all__ = ["KMCAnalysisPlugin"]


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
