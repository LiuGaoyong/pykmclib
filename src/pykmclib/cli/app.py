"""Command line interface: run a lattice KMC simulation from a Hydra configuration.

Usage::

    pykmclib model=diffusion1d                       # the packaged example
    pykmclib model=diffusion1d control.seed=7        # override any value
    pykmclib -m model=diffusion1d control.seed=1,2,3 # one run per value
    pykmclib model=script configuration_script=config.py interactions_script=processes.py
    pykmclib --config-dir ./conf model=my_model      # models from your own directory

The configuration is composed by `Hydra <https://hydra.cc>`_ from the YAML files
in ``pykmclib/cli/conf``.  Every object of the simulation is described by its
constructor (``_target_``) and built with ``hydra.utils.instantiate``, so a
model is either declared entirely in YAML or loaded from KMCLib style Python
scripts through ``KMCConfigurationFromScript`` / ``KMCInteractionsFromScript``.

The trajectory and the results of the analysis plugins are written to the
Hydra output directory of the run (``outputs/<date>/<time>`` by default).

Hydra (``hydra-core``) is a dependency of pykmclib.  Python 3.14 needs
hydra-core 1.4 or newer; the requirements of pykmclib select a suitable version.
"""

from __future__ import annotations

import os
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any

__all__ = ["main", "run", "site_types"]

_MISSING_HYDRA = """\
The pykmclib command line interface needs hydra-core, a dependency of pykmclib
that is not installed.  Install it with:

    pip install hydra-core
"""

_OLD_HYDRA = """\
hydra-core {version} does not work on Python 3.14 or newer; version 1.4 is needed.
Upgrade it with:

    pip install --upgrade "hydra-core>=1.4.0rc3"
"""


def site_types(
    default: str,
    count: int,
    overrides: Mapping[int | str, str] | None = None,
) -> list[str]:
    """Build the ``types`` list of a configuration without spelling out every site.

    :param default: The type of every site that is not overridden.
    :param count: The total number of sites (must be non-negative).
    :param overrides: A mapping from site index to type.
    :returns: A list with ``count`` type names.
    """
    if isinstance(count, bool):
        raise ValueError("site count must be a non-negative integer")
    n_sites = int(count)
    if n_sites < 0:
        raise ValueError(f"site count must be non-negative, got {n_sites}")
    types = [default] * n_sites
    for raw_index, name in (overrides or {}).items():
        if isinstance(raw_index, bool):
            raise ValueError("site index must be an integer")
        index = int(raw_index)
        if not 0 <= index < n_sites:
            raise ValueError(
                f"site index {index} is outside the range 0..{n_sites - 1}"
            )
        types[index] = name
    return types


def _rate_calculator(spec: Any) -> Any:
    """Resolve ``model.rate_calculator`` from YAML.

    Supported forms:
    - Name of a built-in C++ calculator (e.g. ``"IsingTestCalculator"``).
    - Dotted Python class path (e.g. ``"ising.IsingRateCalculator"``).
    - Mapping with ``_target_`` (instantiated as a factory returning a
      ``KMCRateCalculatorPlugin`` subclass).
    - Mapping with ``_class_`` plus parameter keys (resolved via
      :func:`pykmclib.configure_rate_calculator`).
    """
    if isinstance(spec, str):
        if "." in spec:
            from hydra.utils import get_class

            return get_class(spec)
        return spec

    if isinstance(spec, Mapping):
        if "_target_" in spec:
            from hydra.utils import instantiate

            return instantiate(spec, _convert_="all")
        if "_class_" in spec:
            from hydra.utils import get_class
            from omegaconf import OmegaConf

            from pykmclib.plugins.rate_calculator import (
                configure_rate_calculator,
            )

            plain = (
                OmegaConf.to_container(spec, resolve=True)
                if OmegaConf.is_config(spec)
                else dict(spec)
            )
            if not isinstance(plain, dict):
                raise TypeError(
                    "rate_calculator mapping with '_class_' must resolve to a dict"
                )
            target = plain.pop("_class_")
            cls = get_class(str(target))
            params = {str(key): value for key, value in plain.items()}
            return configure_rate_calculator(cls, **params)

    return spec


def run(cfg: Any, output_dir: str | os.PathLike[str]) -> Any:
    """Build the model described by ``cfg``, run it, and write the results to ``output_dir``.

    :param cfg: The composed configuration (see ``pykmclib/cli/conf/config.yaml``).
    :param output_dir: The directory for the trajectory and the analysis results.
    :returns: The ``KMCLatticeModel`` after the run.
    """
    from hydra.utils import instantiate

    from pykmclib import KMCLatticeModel, MPICommons
    from pykmclib.core.mpi import _scoped_mpi_mode

    mpi_setting = cfg.get("mpi", "auto")
    with _scoped_mpi_mode(mpi_setting):
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)

        # The upstream front end checks its arguments against builtin containers,
        # so OmegaConf nodes are converted to plain lists and dicts.
        configuration = instantiate(cfg.model.configuration, _convert_="all")
        interactions = instantiate(cfg.model.interactions, _convert_="all")
        rate_spec = cfg.model.get("rate_calculator")
        if rate_spec is not None:
            interactions.setRateCalculator(
                rate_calculator=_rate_calculator(rate_spec)
            )
        model = KMCLatticeModel(
            configuration=configuration, interactions=interactions
        )

        control_parameters = instantiate(cfg.control, _convert_="all")
        analysis = [
            instantiate(plugin, _convert_="all")
            for plugin in (cfg.get("analysis") or ())
        ]
        breakers = [
            instantiate(plugin, _convert_="all")
            for plugin in (cfg.get("breakers") or ())
        ]

        trajectory_filename = cfg.trajectory.filename
        if trajectory_filename is not None:
            trajectory_path = out_path / str(trajectory_filename)
            if MPICommons.isMaster():
                trajectory_path.parent.mkdir(parents=True, exist_ok=True)
            MPICommons.barrier()
            trajectory_filename = str(trajectory_path)

        quiet = bool(cfg.get("quiet", False))
        model.run(
            control_parameters=control_parameters,
            trajectory_filename=trajectory_filename,
            trajectory_type=cfg.trajectory.type,
            analysis=analysis or None,
            breakers=breakers or None,
            quiet=quiet,
        )

        if MPICommons.isMaster():
            for index, plugin in enumerate(analysis):
                if hasattr(plugin, "printResults"):
                    result_path = (
                        out_path
                        / f"analysis_{index}_{type(plugin).__name__}.txt"
                    )
                    with result_path.open("w", encoding="utf-8") as stream:
                        plugin.printResults(stream)
        MPICommons.barrier()
        return model


def _version_tuple(version: str) -> tuple[int, ...]:
    """The leading ``(major, minor)`` of a version string."""
    parts: list[int] = []
    for part in version.split(".")[:2]:
        digits = "".join(character for character in part if character.isdigit())
        parts.append(int(digits or 0))
    return tuple(parts)


def _hydra_problem(
    hydra_version: str, python_version: tuple[int, ...]
) -> str | None:
    """Why this hydra-core cannot be used on this Python, or ``None`` if it can."""
    # The argument parser of hydra-core < 1.4 raises on Python 3.14.
    if tuple(python_version[:2]) >= (3, 14) and _version_tuple(
        hydra_version
    ) < (1, 4):
        return _OLD_HYDRA.format(version=hydra_version)
    return None


def _task(cfg: Any) -> None:
    from hydra.core.hydra_config import HydraConfig

    run(cfg, HydraConfig.get().runtime.output_dir)


def main() -> int:
    """Entry point of the ``pykmclib`` command."""
    try:
        import hydra
    except ImportError:
        sys.stderr.write(_MISSING_HYDRA)
        return 1

    problem = _hydra_problem(hydra.__version__, tuple(sys.version_info[:2]))
    if problem is not None:
        sys.stderr.write(problem)
        return 1

    # Console-script entry points omit the working directory from sys.path,
    # whereas local model modules referenced in YAML live there.
    if "" not in sys.path:
        sys.path.insert(0, "")

    hydra.main(version_base="1.3", config_path="conf", config_name="config")(
        _task
    )()
    return 0
