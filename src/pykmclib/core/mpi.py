"""Runtime MPI control, launcher auto-detection, and mpi4py bridge helpers."""

from __future__ import annotations

import atexit
import contextlib
import importlib
import os
import sys
import warnings
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from typing import Any

from .backend import _backend as _ExtBackend
from .exceptions import Error

__all__ = [
    "MPIInfo",
    "detect_mpi_launcher",
    "disable_mpi",
    "enable_mpi",
    "mpi_info",
    "use_mpi",
]

_TRUTHY_ENV = frozenset({"1", "true", "on", "yes"})
_FALSY_ENV = frozenset({"0", "false", "off", "no"})
_AUTO_ENV = frozenset({"", "auto"})

_REQUIRED_COMM_METHODS = (
    "Get_rank",
    "Get_size",
    "Barrier",
    "Bcast",
    "Allreduce",
)

_INSTALL_HINT = (
    "Install optional MPI support with:\n"
    "  pip install 'pykmclib[mpi]' mpich      # Linux / macOS (or openmpi)\n"
    "  pip install 'pykmclib[mpi]' impi-rt    # Windows (or install Microsoft MPI)\n"
    "  conda install -c conda-forge mpi4py mpich  # conda-forge (or openmpi/msmpi)\n"
    "To force serial execution under an MPI launcher, set PYKMCLIB_MPI=0."
)

# Keep Python references to the active bridge communicator and mpi4py handles
# so nested `use_mpi()` blocks can restore prior state cleanly.
_active_comm: Any = None
_active_handles: tuple[Any, Any, Any] = (None, None, None)


@dataclass(frozen=True)
class MPIInfo:
    """Snapshot of the active MPI backend and process topology."""

    backend: str
    active: bool
    rank: int
    size: int
    launcher: str | None = None
    mpi4py_version: str | None = None
    mpi_library_version: str | None = None


def _parse_positive_int(raw: str | None) -> int:
    if raw is None:
        return 0
    text = raw.strip()
    if not text:
        return 0
    try:
        value = int(text)
    except ValueError:
        return 0
    return value if value > 0 else 0


def detect_mpi_launcher(
    env: Mapping[str, str] | None = None,
) -> tuple[str | None, int]:
    """Detect whether the current process runs under a multi-rank MPI launcher.

    Inspects environment variables exported by Open MPI, MPICH/Hydra, Intel MPI,
    Microsoft MPI (Windows), PMIx/PRRTE, MVAPICH2, and Slurm ``srun``.

    :param env: Optional environment mapping (defaults to :data:`os.environ`).
    :returns: ``(launcher_name, detected_size)`` when a multi-rank launcher
        (``size > 1``) is detected, or ``(None, 1)`` otherwise.
    """
    environ = os.environ if env is None else env

    direct_vars = (
        ("OMPI_COMM_WORLD_SIZE", "openmpi"),
        ("PMI_SIZE", "pmi"),
        ("PMIX_SIZE", "pmix"),
        ("MV2_COMM_WORLD_SIZE", "mvapich"),
    )
    for var_name, launcher in direct_vars:
        size = _parse_positive_int(environ.get(var_name))
        if size > 1:
            return launcher, size

    # Slurm: require an active step/proc indicator (srun) so single-process
    # sbatch wrapper shells with inherited SLURM_NTASKS do not false-trigger.
    if "SLURM_PROCID" in environ or "SLURM_STEP_ID" in environ:
        for var_name in ("SLURM_STEP_NUM_TASKS", "SLURM_NTASKS"):
            size = _parse_positive_int(environ.get(var_name))
            if size > 1:
                return "slurm", size

    local_ranks = _parse_positive_int(environ.get("MPI_LOCALNRANKS"))
    if local_ranks > 1:
        return "mpi_local", local_ranks

    return None, 1


def _loaded_mpi4py_metadata() -> tuple[str | None, str | None]:
    mpi4py_mod = sys.modules.get("mpi4py")
    mpi4py_version = (
        str(getattr(mpi4py_mod, "__version__", "")) or None
        if mpi4py_mod is not None
        else None
    )
    mpi_mod = sys.modules.get("mpi4py.MPI")
    lib_version: str | None = None
    if mpi_mod is not None:
        get_lib = getattr(mpi_mod, "Get_library_version", None)
        if callable(get_lib):
            try:
                raw_ver = str(get_lib()).replace("\x00", "")
                lib_version = raw_ver.splitlines()[0].strip() or None
            except Exception:  # noqa: BLE001
                lib_version = None
    return mpi4py_version, lib_version


def mpi_info() -> MPIInfo:
    """Return the current MPI backend status without importing ``mpi4py``."""
    backend = str(_ExtBackend._mpi_backend_kind())
    active = bool(_ExtBackend._mpi_bridge_active())
    rank = int(_ExtBackend.MPICommons.myRank())
    size = int(_ExtBackend.MPICommons.size())
    launcher, _ = detect_mpi_launcher()
    mpi4py_version, lib_version = _loaded_mpi4py_metadata()
    return MPIInfo(
        backend=backend,
        active=active,
        rank=rank,
        size=size,
        launcher=launcher,
        mpi4py_version=mpi4py_version,
        mpi_library_version=lib_version,
    )


def _import_mpi4py() -> Any:
    try:
        return importlib.import_module("mpi4py.MPI")
    except (ImportError, OSError) as exc:
        raise Error(
            f"Failed to import mpi4py.MPI ({exc}).\n{_INSTALL_HINT}"
        ) from exc


def _validate_communicator(comm: Any) -> None:
    missing = [
        name
        for name in _REQUIRED_COMM_METHODS
        if not callable(getattr(comm, name, None))
    ]
    if missing:
        raise TypeError(
            "MPI communicator must implement "
            f"{', '.join(_REQUIRED_COMM_METHODS)}; missing {', '.join(missing)}"
        )


def _resolve_handles_for_comm(comm: Any) -> tuple[Any, Any, Any]:
    mpi_mod = sys.modules.get("mpi4py.MPI")
    if mpi_mod is not None:
        comm_base = getattr(mpi_mod, "Comm", None)
        if isinstance(comm_base, type) and isinstance(comm, comm_base):
            return (mpi_mod.INT, mpi_mod.DOUBLE, mpi_mod.SUM)
    return (None, None, None)


def enable_mpi(comm: Any | None = None) -> MPIInfo:
    """Activate MPI parallelism for the C++ backend and Python I/O plugins.

    :param comm: Optional ``mpi4py.MPI.Intracomm`` (for example a sub-communicator
        created with ``MPI.COMM_WORLD.Split(...)``) or compatible communicator
        object.  When ``None``, binds ``mpi4py.MPI.COMM_WORLD``.
    :returns: Updated :class:`MPIInfo`.
    """
    global _active_comm, _active_handles

    backend = str(_ExtBackend._mpi_backend_kind())
    if backend == "off":
        raise Error(
            "pykmclib was built without MPI support (KMC_MPI_BACKEND=off). "
            "Rebuild with KMC_MPI_BACKEND=bridge (default) or -DKMC_ENABLE_MPI=ON."
        )

    if backend == "native":
        if comm is not None:
            raise Error(
                "Custom communicators are only supported by the runtime mpi4py "
                "bridge build (KMC_MPI_BACKEND=bridge); native C MPI builds "
                "always use MPI_COMM_WORLD."
            )
        _ExtBackend.MPICommons.init()
        return mpi_info()

    if comm is None:
        mpi_mod = _import_mpi4py()
        target_comm = mpi_mod.COMM_WORLD
        handles = (mpi_mod.INT, mpi_mod.DOUBLE, mpi_mod.SUM)
    else:
        _validate_communicator(comm)
        target_comm = comm
        handles = _resolve_handles_for_comm(comm)

    _ExtBackend._set_mpi_bridge(target_comm, handles[0], handles[1], handles[2])
    _active_comm = target_comm
    _active_handles = handles
    # Ensure bridge references are released before mpi4py's atexit MPI_Finalize
    # (atexit runs in LIFO order, and mpi4py may have just been imported lazily).
    atexit.unregister(_cleanup_mpi)
    atexit.register(_cleanup_mpi)
    return mpi_info()


def disable_mpi() -> MPIInfo:
    """Deactivate the runtime MPI bridge and revert to serial execution."""
    global _active_comm, _active_handles

    backend = str(_ExtBackend._mpi_backend_kind())
    if backend == "native" and int(_ExtBackend.MPICommons.size()) > 1:
        raise Error(
            "Cannot detach from MPI_COMM_WORLD mid-process in a native C MPI "
            "build (KMC_MPI_BACKEND=native)."
        )

    if backend == "bridge":
        _ExtBackend._clear_mpi_bridge()
        _active_comm = None
        _active_handles = (None, None, None)
    return mpi_info()


@contextlib.contextmanager
def use_mpi(comm: Any | None = None) -> Iterator[MPIInfo]:
    """Temporarily activate MPI with ``comm`` and restore prior state on exit."""
    global _active_comm, _active_handles

    prev_active = bool(_ExtBackend._mpi_bridge_active())
    prev_comm = _active_comm
    prev_handles = _active_handles
    info = enable_mpi(comm)
    try:
        yield info
    finally:
        if str(_ExtBackend._mpi_backend_kind()) == "bridge":
            if prev_active and prev_comm is not None:
                _ExtBackend._set_mpi_bridge(
                    prev_comm,
                    prev_handles[0],
                    prev_handles[1],
                    prev_handles[2],
                )
                _active_comm = prev_comm
                _active_handles = prev_handles
            else:
                disable_mpi()


@contextlib.contextmanager
def _scoped_mpi_mode(mode: str | bool | None) -> Iterator[MPIInfo]:
    """Internal helper used by the CLI for ``mpi=auto|true|false``."""
    global _active_comm, _active_handles

    if mode is None or (
        isinstance(mode, str) and mode.strip().lower() == "auto"
    ):
        yield mpi_info()
        return

    if isinstance(mode, bool):
        want_mpi = mode
    elif isinstance(mode, str):
        token = mode.strip().lower()
        if token in _TRUTHY_ENV:
            want_mpi = True
        elif token in _FALSY_ENV:
            want_mpi = False
        else:
            raise Error(
                f"Invalid mpi setting {mode!r}; expected 'auto', true, or false."
            )
    else:
        raise Error(
            f"Invalid mpi setting {mode!r}; expected 'auto', true, or false."
        )

    if want_mpi:
        with use_mpi() as info:
            yield info
        return

    prev_active = bool(_ExtBackend._mpi_bridge_active())
    prev_comm = _active_comm
    prev_handles = _active_handles
    info = disable_mpi()
    try:
        yield info
    finally:
        if (
            str(_ExtBackend._mpi_backend_kind()) == "bridge"
            and prev_active
            and prev_comm is not None
        ):
            _ExtBackend._set_mpi_bridge(
                prev_comm,
                prev_handles[0],
                prev_handles[1],
                prev_handles[2],
            )
            _active_comm = prev_comm
            _active_handles = prev_handles


def _auto_init_mpi(env: Mapping[str, str] | None = None) -> MPIInfo:
    """Apply default/env MPI initialization on package import."""
    environ = os.environ if env is None else env
    raw_mode = environ.get("PYKMCLIB_MPI")
    mode = "auto" if raw_mode is None else raw_mode.strip().lower()
    backend = str(_ExtBackend._mpi_backend_kind())

    if mode in _FALSY_ENV:
        if backend == "bridge":
            return disable_mpi()
        return mpi_info()

    if mode in _TRUTHY_ENV:
        return enable_mpi()

    if mode not in _AUTO_ENV:
        raise Error(
            f"Invalid PYKMCLIB_MPI value {raw_mode!r}; expected 'auto', "
            "'1'/'true', or '0'/'false'."
        )

    launcher, detected_size = detect_mpi_launcher(environ)
    if detected_size <= 1:
        return mpi_info()

    if backend == "native":
        _ExtBackend.MPICommons.init()
        return mpi_info()

    if backend == "bridge":
        try:
            info = enable_mpi()
        except Error as exc:
            warnings.warn(
                f"pykmclib detected MPI launcher '{launcher}' "
                f"(size={detected_size}), but could not activate mpi4py: {exc}\n"
                "Continuing in serial mode.",
                RuntimeWarning,
                stacklevel=2,
            )
            return mpi_info()
        if info.size <= 1:
            return disable_mpi()
        return info

    return mpi_info()


def _bcast_int(value: int) -> int:
    """Broadcast a single integer from the master rank to all active MPI ranks."""
    return int(_ExtBackend._bcast_int(int(value)))


def _cleanup_mpi() -> None:
    """Release bridge Python references or finalize native MPI on interpreter exit."""
    global _active_comm, _active_handles

    backend = str(_ExtBackend._mpi_backend_kind())
    if backend == "bridge":
        _ExtBackend._clear_mpi_bridge()
        _active_comm = None
        _active_handles = (None, None, None)
    elif backend == "native":
        _ExtBackend.MPICommons.finalize()
