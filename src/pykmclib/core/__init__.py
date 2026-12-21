"""Hand-written, typed simulation kernel of pykmclib.

Every simulation class here subclasses its corresponding upstream mirror in
:mod:`pykmclib._core`, preserving full Liskov compatibility while adding modern
Python ergonomics, type annotations, and C++-backed fast paths.

Exports are resolved lazily via PEP 562 ``__getattr__`` so importing
:mod:`pykmclib.core.backend` from :mod:`pykmclib._core` never triggers circular
imports.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .configuration import KMCConfiguration, KMCLocalConfiguration
    from .control import KMCControlParameters
    from .exceptions import Error
    from .interactions import KMCInteractions
    from .lattice import KMCLattice, KMCUnitCell
    from .model import KMCLatticeModel, simulation_time, suppress_output
    from .mpi import MPIInfo, disable_mpi, enable_mpi, mpi_info, use_mpi
    from .process import KMCBaseProcess, KMCBucketProcess, KMCProcess

_EXPORTS: dict[str, tuple[str, str]] = {
    "Error": (".exceptions", "Error"),
    "KMCBaseProcess": (".process", "KMCBaseProcess"),
    "KMCBucketProcess": (".process", "KMCBucketProcess"),
    "KMCConfiguration": (".configuration", "KMCConfiguration"),
    "KMCControlParameters": (".control", "KMCControlParameters"),
    "KMCInteractions": (".interactions", "KMCInteractions"),
    "KMCLattice": (".lattice", "KMCLattice"),
    "KMCLatticeModel": (".model", "KMCLatticeModel"),
    "KMCLocalConfiguration": (".configuration", "KMCLocalConfiguration"),
    "KMCProcess": (".process", "KMCProcess"),
    "KMCUnitCell": (".lattice", "KMCUnitCell"),
    "MPIInfo": (".mpi", "MPIInfo"),
    "disable_mpi": (".mpi", "disable_mpi"),
    "enable_mpi": (".mpi", "enable_mpi"),
    "mpi_info": (".mpi", "mpi_info"),
    "simulation_time": (".model", "simulation_time"),
    "suppress_output": (".model", "suppress_output"),
    "use_mpi": (".mpi", "use_mpi"),
}

__all__ = [
    "Error",
    "KMCBaseProcess",
    "KMCBucketProcess",
    "KMCConfiguration",
    "KMCControlParameters",
    "KMCInteractions",
    "KMCLattice",
    "KMCLatticeModel",
    "KMCLocalConfiguration",
    "KMCProcess",
    "KMCUnitCell",
    "MPIInfo",
    "disable_mpi",
    "enable_mpi",
    "mpi_info",
    "simulation_time",
    "suppress_output",
    "use_mpi",
]


def __getattr__(name: str) -> Any:
    target = _EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module_name, attr_name = target
    module = importlib.import_module(module_name, __name__)
    value = getattr(module, attr_name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))
