"""Internal numeric coercion helpers shared by :mod:`pykmclib.core` subclasses."""

from __future__ import annotations

from typing import Any

import numpy as np


def coerce_float(value: Any) -> Any:
    """Coerce non-boolean integer/numpy real scalars to ``float``.

    Non-numeric inputs (including ``bool`` and ``None``) are returned unchanged
    so the upstream ``_core`` validators report their standard :class:`Error`.
    """
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, np.integer, np.floating)):
        return float(value)
    return value


def coerce_float_matrix(value: Any, *, width: int = 3) -> Any:
    """Coerce a valid ``N x width`` real-number sequence or array to floats.

    Malformed shapes, booleans, strings, or empty sequences are returned
    unchanged so upstream ``_core`` validation raises :class:`Error`.
    """
    if isinstance(value, np.ndarray):
        if (
            value.ndim == 2
            and value.shape[0] >= 1
            and value.shape[1] == width
            and np.issubdtype(value.dtype, np.number)
            and not np.issubdtype(value.dtype, np.bool_)
        ):
            return value.astype(float, copy=False)
        return value

    if isinstance(value, (list, tuple)) and len(value) > 0:
        rows: list[list[float]] = []
        for row in value:
            if (
                not isinstance(row, (list, tuple, np.ndarray))
                or len(row) != width
            ):
                return value
            converted: list[float] = []
            for entry in row:
                if isinstance(entry, bool) or not isinstance(
                    entry, (int, float, np.integer, np.floating)
                ):
                    return value
                converted.append(float(entry))
            rows.append(converted)
        return rows

    return value
