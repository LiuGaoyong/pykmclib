"""Script loading helpers wrapping :mod:`pykmclib._core.Utilities.SaveAndReadUtilities`."""

from __future__ import annotations

import os
from typing import Any

from pykmclib._core.Utilities.SaveAndReadUtilities import (
    KMCConfigurationFromScript as _core_config_from_script,
)
from pykmclib._core.Utilities.SaveAndReadUtilities import (
    KMCInteractionsFromScript as _core_interactions_from_script,
)
from pykmclib._core.Utilities.SaveAndReadUtilities import (
    KMCLatticeModelFromScript as _core_model_from_script,
)

__all__ = [
    "KMCConfigurationFromScript",
    "KMCInteractionsFromScript",
    "KMCLatticeModelFromScript",
]


def KMCConfigurationFromScript(
    script_file_path: str | os.PathLike[str],
) -> Any:
    """Load a :class:`KMCConfiguration` from a KMCLib-style Python script."""
    return _core_config_from_script(os.fspath(script_file_path))


def KMCInteractionsFromScript(
    script_file_path: str | os.PathLike[str],
) -> Any:
    """Load a :class:`KMCInteractions` from a KMCLib-style Python script."""
    return _core_interactions_from_script(os.fspath(script_file_path))


def KMCLatticeModelFromScript(
    script_file_path: str | os.PathLike[str],
) -> Any:
    """Load a :class:`KMCLatticeModel` from a KMCLib-style Python script."""
    return _core_model_from_script(os.fspath(script_file_path))
