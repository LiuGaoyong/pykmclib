"""Command line interface: run a lattice KMC simulation from YAML, TOML, or JSON.

Usage::

    pykmclib model=diffusion1d                       # the packaged example
    pykmclib model=diffusion1d control.seed=7        # override any value
    pykmclib -m model=diffusion1d control.seed=1,2,3 # one run per value
    pykmclib -c simulation.toml -o ./run_out         # direct TOML / JSON / YAML file
    pykmclib model=script configuration_script=config.py interactions_script=processes.py
    pykmclib --config-dir ./conf model=my_model      # models from your own directory

Every object of the simulation is described by its constructor (``_target_``)
and instantiated recursively, so a model can be declared entirely in YAML,
TOML, or JSON, delegate to local Python helper functions, or load KMCLib-style
Python scripts through ``KMCConfigurationFromScript`` /
``KMCInteractionsFromScript``.

The trajectory, analysis plugin outputs, and resolved configuration snapshot
(``.pykmclib/config.yaml``) are written to the run output directory
(``outputs/<date>/<time>`` by default, or ``--output-dir`` / ``-o``).
"""

from __future__ import annotations

import argparse
import datetime as _dt
import os
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from pykmclib.core.exceptions import Error

from .config import (
    dump_yaml,
    expand_sweep,
    instantiate,
    load_config,
    resolve_dotted,
)

__all__ = ["load_config", "main", "run", "site_types"]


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
    """Resolve ``model.rate_calculator`` from a configuration mapping or string.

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
            return resolve_dotted(spec)
        return spec

    if isinstance(spec, Mapping):
        if "_target_" in spec:
            return instantiate(spec)
        if "_class_" in spec:
            from pykmclib.plugins.rate_calculator import (
                configure_rate_calculator,
            )

            plain = {
                str(key): instantiate(value) for key, value in spec.items()
            }
            target = plain.pop("_class_")
            cls = resolve_dotted(str(target))
            return configure_rate_calculator(cls, **plain)

    return spec


def _normalize_optional_str(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value)
    return text if text != "" else None


def run(
    cfg: Mapping[str, Any],
    output_dir: str | os.PathLike[str],
    *,
    save_config: bool = False,
) -> Any:
    """Build the model described by ``cfg``, run it, and write the results to ``output_dir``.

    :param cfg: The composed configuration mapping (see
        ``pykmclib/cli/conf/config.yaml``).
    :param output_dir: The directory for the trajectory and the analysis results.
    :param save_config: When ``True``, save the resolved configuration snapshot
        to ``<output_dir>/.pykmclib/config.yaml`` on the master MPI rank.
    :returns: The ``KMCLatticeModel`` after the run.
    """
    from pykmclib import KMCLatticeModel, MPICommons
    from pykmclib.core.mpi import _scoped_mpi_mode

    if not isinstance(cfg, Mapping):
        raise TypeError(f"cfg must be a mapping, got {type(cfg).__name__}.")
    model_cfg = cfg.get("model")
    if not isinstance(model_cfg, Mapping):
        raise Error("Configuration is missing a valid 'model' mapping.")
    control_cfg = cfg.get("control")
    if not isinstance(control_cfg, Mapping):
        raise Error("Configuration is missing a valid 'control' mapping.")
    traj_cfg = cfg.get("trajectory") or {}
    if not isinstance(traj_cfg, Mapping):
        raise Error("Configuration 'trajectory' section must be a mapping.")

    mpi_setting = cfg.get("mpi", "auto")
    with _scoped_mpi_mode(mpi_setting):
        out_path = Path(output_dir)
        if MPICommons.isMaster():
            out_path.mkdir(parents=True, exist_ok=True)
            if save_config:
                meta_dir = out_path / ".pykmclib"
                meta_dir.mkdir(parents=True, exist_ok=True)
                (meta_dir / "config.yaml").write_text(
                    dump_yaml(cfg), encoding="utf-8"
                )
        MPICommons.barrier()

        if "configuration" not in model_cfg:
            raise Error(
                "Configuration 'model' section is missing 'configuration'."
            )
        if "interactions" not in model_cfg:
            raise Error(
                "Configuration 'model' section is missing 'interactions'."
            )

        configuration = instantiate(model_cfg["configuration"])
        interactions = instantiate(model_cfg["interactions"])
        rate_spec = model_cfg.get("rate_calculator")
        if isinstance(rate_spec, str) and rate_spec == "":
            rate_spec = None
        if rate_spec is not None:
            interactions.setRateCalculator(
                rate_calculator=_rate_calculator(rate_spec)
            )
        raw_redistribution = model_cfg.get("redistribution")
        redistribution = (
            instantiate(raw_redistribution)
            if raw_redistribution is not None
            else None
        )
        model = KMCLatticeModel(
            configuration=configuration,
            interactions=interactions,
            redistribution=redistribution,
        )

        control_parameters = instantiate(control_cfg)
        raw_analysis = cfg.get("analysis")
        if raw_analysis is not None and not isinstance(
            raw_analysis, (list, tuple)
        ):
            raise Error(
                "Configuration 'analysis' section must be a list or null."
            )
        raw_breakers = cfg.get("breakers")
        if raw_breakers is not None and not isinstance(
            raw_breakers, (list, tuple)
        ):
            raise Error(
                "Configuration 'breakers' section must be a list or null."
            )
        analysis = [instantiate(plugin) for plugin in (raw_analysis or ())]
        breakers = [instantiate(plugin) for plugin in (raw_breakers or ())]

        trajectory_filename = _normalize_optional_str(traj_cfg.get("filename"))
        if trajectory_filename is not None:
            trajectory_path = out_path / trajectory_filename
            if MPICommons.isMaster():
                trajectory_path.parent.mkdir(parents=True, exist_ok=True)
            MPICommons.barrier()
            trajectory_filename = str(trajectory_path)

        trajectory_type = (
            _normalize_optional_str(traj_cfg.get("type")) or "lattice"
        )
        quiet = bool(cfg.get("quiet", False))
        model.run(
            control_parameters=control_parameters,
            trajectory_filename=trajectory_filename,
            trajectory_type=trajectory_type,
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


def _build_parser() -> argparse.ArgumentParser:
    from pykmclib import __version__

    parser = argparse.ArgumentParser(
        prog="pykmclib",
        description=(
            "Run lattice kinetic Monte Carlo simulations from YAML, TOML, or "
            "JSON configuration files."
        ),
        epilog=(
            "Examples:\n"
            "  pykmclib model=diffusion1d control.seed=7\n"
            "  pykmclib -c simulation.toml -o ./run_out\n"
            "  pykmclib -m --config-dir ./conf model=ising "
            "model.rate_calculator.kbt_over_j=0.9,1.0,1.1\n"
            "  pykmclib --print-config model=diffusion1d"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-V",
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    parser.add_argument(
        "-c",
        "--config",
        dest="config_file",
        default=None,
        help="Path to a standalone YAML, TOML, or JSON configuration file.",
    )
    parser.add_argument(
        "-cd",
        "--config-dir",
        dest="config_dir",
        default=None,
        help=(
            "Directory searched for model/<name>.{yaml,yml,toml,json} "
            "(and optional config.*) before the packaged defaults."
        ),
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        dest="output_dir",
        default=None,
        help=(
            "Output directory for trajectories, analysis tables, and "
            ".pykmclib/config.yaml (defaults to outputs/<date>/<time>)."
        ),
    )
    parser.add_argument(
        "-m",
        "--multirun",
        action="store_true",
        help=(
            "Expand comma-separated override values into a Cartesian product "
            "of runs under multirun/<date>/<time>/<index>."
        ),
    )
    parser.add_argument(
        "--print-config",
        action="store_true",
        help="Print the composed, interpolated configuration as YAML and exit.",
    )
    parser.add_argument(
        "items",
        nargs="*",
        metavar="[CONFIG_FILE] [KEY=VALUE ...]",
        help=(
            "Optional standalone config file path followed by key.subkey=value "
            "overrides (for example model=diffusion1d control.seed=7)."
        ),
    )
    return parser


def _split_positional_items(
    config_file: str | None, items: Sequence[str]
) -> tuple[str | None, list[str]]:
    if not items:
        return config_file, []
    first = items[0]
    if config_file is None and "=" not in first:
        return first, list(items[1:])
    return config_file, list(items)


def _extract_output_dir(
    cfg: dict[str, Any],
    cli_output_dir: str | None,
    *,
    multirun: bool,
    job_index: int,
    timestamp: tuple[str, str],
) -> Path:
    cfg_output = _normalize_optional_str(cfg.pop("output_dir", None))

    hydra_dir: str | None = None
    hydra_cfg = cfg.pop("hydra", None)
    if isinstance(hydra_cfg, Mapping):
        section_name = "sweep" if multirun else "run"
        section = hydra_cfg.get(section_name)
        if isinstance(section, Mapping):
            hydra_dir = _normalize_optional_str(section.get("dir"))
        if hydra_dir is None and multirun:
            run_sec = hydra_cfg.get("run")
            if isinstance(run_sec, Mapping):
                hydra_dir = _normalize_optional_str(run_sec.get("dir"))

    date_str, time_str = timestamp
    if multirun:
        base = (
            Path(cli_output_dir)
            if cli_output_dir is not None
            else Path(cfg_output)
            if cfg_output is not None
            else Path(hydra_dir)
            if hydra_dir is not None
            else Path("multirun") / date_str / time_str
        )
        return base / str(job_index)

    if cli_output_dir is not None:
        return Path(cli_output_dir)
    if cfg_output is not None:
        return Path(cfg_output)
    if hydra_dir is not None:
        return Path(hydra_dir)
    return Path("outputs") / date_str / time_str


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``pykmclib`` command."""
    parser = _build_parser()
    args = parser.parse_intermixed_args(argv)

    # Console-script entry points omit the working directory from sys.path,
    # whereas local model modules referenced in configs live there.
    if "" not in sys.path:
        sys.path.insert(0, "")

    try:
        config_file, raw_overrides = _split_positional_items(
            args.config_file, args.items
        )
        override_sets = (
            expand_sweep(raw_overrides) if args.multirun else [raw_overrides]
        )

        from pykmclib import MPICommons
        from pykmclib.core.mpi import _bcast_int

        # Synchronize the wall-clock timestamp across MPI ranks so all ranks
        # agree on the same default outputs/<date>/<time> directory even across
        # a second boundary.
        epoch = int(_dt.datetime.now().timestamp())
        if MPICommons.size() > 1:
            epoch = _bcast_int(epoch)
        now = _dt.datetime.fromtimestamp(epoch)
        timestamp = (now.strftime("%Y-%m-%d"), now.strftime("%H-%M-%S"))

        if args.print_config:
            rendered: list[str] = []
            for overrides in override_sets:
                cfg = load_config(
                    config_file,
                    config_dir=args.config_dir,
                    overrides=overrides,
                )
                cfg.pop("hydra", None)
                rendered.append(dump_yaml(cfg).rstrip())
            if MPICommons.isMaster():
                sys.stdout.write("\n---\n".join(rendered) + "\n")
            return 0

        for job_index, overrides in enumerate(override_sets):
            cfg = load_config(
                config_file,
                config_dir=args.config_dir,
                overrides=overrides,
            )
            out_dir = _extract_output_dir(
                cfg,
                args.output_dir,
                multirun=args.multirun,
                job_index=job_index,
                timestamp=timestamp,
            )
            run(cfg, out_dir, save_config=True)
    except (Error, FileNotFoundError, ValueError, TypeError, KeyError) as exc:
        sys.stderr.write(f"pykmclib: error: {exc}\n")
        return 1

    return 0
