"""Interactions class subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from pykmclib._core.CoreComponents.KMCBaseProcess import (
    KMCBaseProcess as _CoreKMCBaseProcess,
)
from pykmclib._core.CoreComponents.KMCInteractions import (
    KMCInteractions as _CoreKMCInteractions,
)
from pykmclib._core.PluginInterfaces.KMCRateCalculatorPlugin import (
    KMCRateCalculatorPlugin as _CoreKMCRateCalculatorPlugin,
)
from pykmclib.plugins.rate_calculator import (
    KMCRateCalculatorPlugin,
    configure_rate_calculator,
)

from .exceptions import Error

__all__ = ["KMCInteractions"]


class KMCInteractions(_CoreKMCInteractions):
    """Collection of elementary KMC processes and optional rate calculator.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCInteractions.KMCInteractions`,
    accepting an optional ``rate_calculator`` directly in ``__init__`` and
    optional keyword parameters in :meth:`setRateCalculator`.
    """

    def __init__(
        self,
        processes: Sequence[_CoreKMCBaseProcess] | None = None,
        implicit_wildcards: bool | None = None,
        rate_calculator: str | type[_CoreKMCRateCalculatorPlugin] | None = None,
    ) -> None:
        super().__init__(
            processes=processes,
            implicit_wildcards=implicit_wildcards,
        )
        self._n_processes = len(processes) if processes is not None else 0
        if rate_calculator is not None:
            self.setRateCalculator(rate_calculator=rate_calculator)

    def setRateCalculator(
        self,
        rate_calculator: str | type[_CoreKMCRateCalculatorPlugin] | None = None,
        **params: Any,
    ) -> None:
        """Attach a custom Python or built-in C++ rate calculator.

        :param rate_calculator: A :class:`KMCRateCalculatorPlugin` subclass,
            the name of a built-in C++ calculator (e.g. ``"IsingTestCalculator"``),
            or ``None`` to clear.
        :param params: Optional class attributes to bind on a Python
            :class:`KMCRateCalculatorPlugin` subclass via
            :func:`configure_rate_calculator`.
        """
        if params:
            if rate_calculator is None or isinstance(rate_calculator, str):
                raise Error(
                    "Rate calculator parameters can only be passed with a KMCRateCalculatorPlugin subclass."
                )
            rate_calculator = configure_rate_calculator(
                rate_calculator, **params
            )
        if rate_calculator in (
            _CoreKMCRateCalculatorPlugin,
            KMCRateCalculatorPlugin,
        ):
            raise Error(
                "The 'rate_calculator' given to the KMCInteractions class must "
                "inherit from the KMCRateCalculatorPlugin class. It may not be "
                "the KMCRateCalculatorPlugin class itself."
            )
        super().setRateCalculator(rate_calculator=rate_calculator)

    def __len__(self) -> int:
        return self._n_processes

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(n_processes={len(self)}, "
            f"implicit_wildcards={self.implicitWildcards()!r})"
        )
