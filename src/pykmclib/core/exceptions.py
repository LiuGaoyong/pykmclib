"""Exception types exposed by :mod:`pykmclib.core`.

``Error`` is intentionally re-exported as the exact same class object as
``pykmclib._core.Exceptions.Error.Error`` so ``except pykmclib.Error:`` catches
exceptions raised inside both ``_core`` and ``core``.
"""

from __future__ import annotations

from pykmclib._core.Exceptions.Error import Error

__all__ = ["Error"]
