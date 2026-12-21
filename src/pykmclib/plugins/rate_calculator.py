"""Custom rate calculator plugin interface subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import inspect
from collections.abc import Sequence
from typing import Any, TypeVar, cast

import numpy as np

from pykmclib._core.Exceptions.Error import Error
from pykmclib._core.PluginInterfaces.KMCRateCalculatorPlugin import (
    KMCRateCalculatorPlugin as _CoreKMCRateCalculatorPlugin,
)

__all__ = ["KMCRateCalculatorPlugin", "configure_rate_calculator"]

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
    :class:`pykmclib._core.PluginInterfaces.KMCRateCalculatorPlugin.KMCRateCalculatorPlugin`,
    adds :meth:`configured` for binding parameters without manual wrapper
    classes, and passes pre-built ``(N, 3)`` NumPy coordinate arrays from the
    C++ trampoline directly to :meth:`rate` without re-boxing.
    """

    @classmethod
    def configured(cls: type[_RateCalcT], **params: Any) -> type[_RateCalcT]:
        """Return a subclass of ``cls`` with the given class attributes bound."""
        return configure_rate_calculator(cls, **params)

    def backendRateCallback(
        self,
        cpp_coords: Any,
        coords_len: int,
        types_before: Any,
        types_after: Any,
        rate_constant: float,
        process_number: int,
        global_x: float,
        global_y: float,
        global_z: float,
    ) -> float:
        """Forward a C++ rate evaluation to :meth:`rate` without redundant copying."""
        if isinstance(cpp_coords, np.ndarray) and cpp_coords.shape == (
            coords_len,
            3,
        ):
            coords = cpp_coords
        else:
            coords = np.asarray(cpp_coords, dtype=float).reshape(coords_len, 3)
        return self.rate(
            coords,
            types_before,
            types_after,
            rate_constant,
            process_number,
            (global_x, global_y, global_z),
        )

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
