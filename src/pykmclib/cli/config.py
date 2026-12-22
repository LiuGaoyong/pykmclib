"""Lightweight multi-format configuration engine for ``pykmclib.cli``.

Supports YAML (via PyYAML with YAML 1.2 Core Schema scalar resolution),
TOML (via stdlib :mod:`tomllib` on Python >= 3.11 or ``tomli`` on Python 3.10),
and JSON (via stdlib :mod:`json`), along with:

- deep merging of packaged defaults, model files, and direct config files;
- ``key.subkey=value`` CLI overrides and Cartesian ``-m`` / ``--multirun`` sweeps;
- ``${key}`` / ``${a.b}`` variable interpolation and ``???`` missing-value checks;
- recursive ``_target_`` object instantiation and dotted class/callable lookup.
"""

from __future__ import annotations

import copy
import importlib
import itertools
import json
import os
import re
import sys
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

import yaml

from pykmclib.core.exceptions import Error

__all__ = [
    "MISSING",
    "SUPPORTED_EXTENSIONS",
    "apply_override",
    "check_missing",
    "deep_merge",
    "dump_yaml",
    "expand_sweep",
    "instantiate",
    "load_config",
    "load_file",
    "parse_override",
    "parse_override_value",
    "resolve_dotted",
    "resolve_interpolations",
    "split_sweep_values",
]

MISSING = "???"
SUPPORTED_EXTENSIONS: tuple[str, ...] = (".yaml", ".yml", ".toml", ".json")
PACKAGED_CONF_DIR: Path = Path(__file__).resolve().parent / "conf"

_INTERPOLATION_RE = re.compile(r"\$\{([A-Za-z0-9_.-]+)\}")
_FULL_INTERPOLATION_RE = re.compile(r"^\$\{([A-Za-z0-9_.-]+)\}$")


class _YAML12Loader(yaml.SafeLoader):
    """YAML 1.2 Core Schema scalar loader built on :class:`yaml.SafeLoader`.

    Avoids two YAML 1.1 hazards in scientific kMC configs:

    - chemical species such as ``NO`` or ``ON`` being parsed as booleans;
    - scientific notation such as ``1e5``, ``1e-5``, or ``1.0e5`` staying strings.
    """


_YAML12Loader.yaml_implicit_resolvers = {
    ch: [
        (tag, pattern)
        for tag, pattern in resolvers
        if tag
        not in {
            "tag:yaml.org,2002:bool",
            "tag:yaml.org,2002:int",
            "tag:yaml.org,2002:float",
            "tag:yaml.org,2002:timestamp",
        }
    ]
    for ch, resolvers in yaml.SafeLoader.yaml_implicit_resolvers.items()
}
_YAML12Loader.add_implicit_resolver(
    "tag:yaml.org,2002:bool",
    re.compile(r"^(?:true|True|TRUE|false|False|FALSE)$"),
    list("tTfF"),
)
_YAML12Loader.add_implicit_resolver(
    "tag:yaml.org,2002:int",
    re.compile(r"^(?:[-+]?[0-9][0-9_]*|0o[0-7_]+|0x[0-9a-fA-F_]+)$"),
    list("-+0123456789"),
)
_YAML12Loader.add_implicit_resolver(
    "tag:yaml.org,2002:float",
    re.compile(
        r"""^(?:
            [-+]?(?:[0-9][0-9_]*)\.[0-9_]*(?:[eE][-+]?[0-9]+)?
            |[-+]?\.[0-9][0-9_]*(?:[eE][-+]?[0-9]+)?
            |[-+]?(?:[0-9][0-9_]*)[eE][-+]?[0-9]+
            |[-+]?\.(?:inf|Inf|INF)
            |\.(?:nan|NaN|NAN)
        )$""",
        re.VERBOSE,
    ),
    list("-+0123456789."),
)


def _construct_yaml12_int(
    loader: yaml.SafeLoader, node: yaml.ScalarNode
) -> int:
    text = str(loader.construct_scalar(node)).replace("_", "")
    sign = 1
    if text.startswith("-"):
        sign = -1
        text = text[1:]
    elif text.startswith("+"):
        text = text[1:]
    if text.startswith(("0x", "0X")):
        return sign * int(text[2:], 16)
    if text.startswith(("0o", "0O")):
        return sign * int(text[2:], 8)
    return sign * int(text, 10)


_YAML12Loader.add_constructor("tag:yaml.org,2002:int", _construct_yaml12_int)


def _loads_toml(text: str) -> dict[str, Any]:
    if sys.version_info >= (3, 11):
        import tomllib

        return dict(tomllib.loads(text))
    tomli = importlib.import_module("tomli")
    return dict(tomli.loads(text))


def load_file(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Load a YAML, TOML, or JSON configuration file into a plain ``dict``.

    :param path: Path to a ``.yaml``, ``.yml``, ``.toml``, or ``.json`` file.
    :returns: Top-level configuration mapping.
    :raises FileNotFoundError: If ``path`` does not exist.
    :raises Error: If the file extension is unsupported, parsing fails, or the
        document root is not a mapping.
    """
    file_path = Path(path)
    if not file_path.is_file():
        raise FileNotFoundError(f"Configuration file not found: '{file_path}'")

    suffix = file_path.suffix.lower()
    if suffix not in SUPPORTED_EXTENSIONS:
        supported = ", ".join(SUPPORTED_EXTENSIONS)
        raise Error(
            f"Unsupported configuration format {suffix!r} for '{file_path}'. "
            f"Supported formats: {supported}."
        )

    text = file_path.read_text(encoding="utf-8")
    try:
        if suffix in {".yaml", ".yml"}:
            raw = yaml.load(text, Loader=_YAML12Loader)
            if raw is None:
                return {}
        elif suffix == ".toml":
            raw = _loads_toml(text)
        else:
            raw = json.loads(text)
    except Exception as exc:
        raise Error(
            f"Failed to parse configuration file '{file_path}': {exc}"
        ) from exc

    if not isinstance(raw, Mapping):
        raise Error(
            f"Configuration file '{file_path}' must define a top-level mapping, "
            f"got {type(raw).__name__}."
        )
    return _to_plain(raw)


def dump_yaml(data: Mapping[str, Any]) -> str:
    """Serialize a configuration mapping to clean human-readable YAML."""
    return yaml.safe_dump(
        _to_plain(data),
        sort_keys=False,
        allow_unicode=True,
        default_flow_style=False,
    )


def _to_plain(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {k: _to_plain(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_to_plain(item) for item in value]
    if isinstance(value, tuple):
        return [_to_plain(item) for item in value]
    return value


def deep_merge(
    base: Mapping[str, Any], overlay: Mapping[str, Any]
) -> dict[str, Any]:
    """Recursively merge ``overlay`` onto ``base`` without mutating either."""
    merged: dict[str, Any] = copy.deepcopy(dict(base))
    for key, value in overlay.items():
        existing = merged.get(key)
        if isinstance(existing, Mapping) and isinstance(value, Mapping):
            merged[key] = deep_merge(existing, value)
        else:
            merged[key] = copy.deepcopy(_to_plain(value))
    return merged


def parse_override(token: str) -> tuple[str, str]:
    """Split a ``key.subkey=value`` CLI override token into ``(key, raw_value)``.

    Optional leading Hydra-style ``+`` / ``++`` prefixes on the key are accepted
    and stripped.
    """
    if "=" not in token:
        raise Error(f"Invalid override {token!r}: expected 'key=value' syntax.")
    key, raw_value = token.split("=", 1)
    key = key.strip()
    while key.startswith("+"):
        key = key[1:]
    if not key or any(not part for part in key.split(".")):
        raise Error(f"Invalid override key in {token!r}.")
    return key, raw_value


def parse_override_value(raw: str) -> Any:
    """Parse a CLI override value string into a typed Python object."""
    text = raw.strip()
    if not text:
        return ""

    structured = text[0] in {"[", "{", '"', "'"}
    try:
        parsed = yaml.load(text, Loader=_YAML12Loader)
    except yaml.YAMLError as exc:
        if structured:
            raise Error(f"Invalid override value {raw!r}: {exc}") from exc
        return raw

    if not structured and isinstance(parsed, (dict, list)):
        # Do not let unquoted strings containing ': ' or '- ' silently turn
        # into mappings or sequences.
        return raw

    return _to_plain(parsed)


def split_sweep_values(raw: str) -> list[str]:
    """Split a comma-separated ``--multirun`` value list respecting nesting/quotes."""
    parts: list[str] = []
    current: list[str] = []
    bracket_depth = 0
    brace_depth = 0
    quote: str | None = None
    escaped = False

    for ch in raw:
        if escaped:
            current.append(ch)
            escaped = False
            continue
        if quote is not None:
            current.append(ch)
            if ch == "\\" and quote == '"':
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch in {'"', "'"}:
            quote = ch
            current.append(ch)
        elif ch == "[":
            bracket_depth += 1
            current.append(ch)
        elif ch == "]":
            bracket_depth = max(0, bracket_depth - 1)
            current.append(ch)
        elif ch == "{":
            brace_depth += 1
            current.append(ch)
        elif ch == "}":
            brace_depth = max(0, brace_depth - 1)
            current.append(ch)
        elif ch == "," and bracket_depth == 0 and brace_depth == 0:
            parts.append("".join(current))
            current = []
        else:
            current.append(ch)

    parts.append("".join(current))
    return parts


def expand_sweep(overrides: Sequence[str]) -> list[list[str]]:
    """Expand ``key=v1,v2`` overrides into the Cartesian product of single runs."""
    if not overrides:
        return [[]]

    choices_per_override: list[list[str]] = []
    for token in overrides:
        key, raw_value = parse_override(token)
        values = split_sweep_values(raw_value)
        choices_per_override.append([f"{key}={val}" for val in values])

    return [list(combo) for combo in itertools.product(*choices_per_override)]


def apply_override(cfg: dict[str, Any], key: str, value: Any) -> dict[str, Any]:
    """Set a dotted ``key`` in ``cfg`` (in-place) to ``value``."""
    parts = key.split(".")
    cursor: dict[str, Any] = cfg
    for idx, part in enumerate(parts[:-1]):
        nxt = cursor.get(part)
        if nxt is None:
            nxt = {}
            cursor[part] = nxt
        elif not isinstance(nxt, dict):
            prefix = ".".join(parts[: idx + 1])
            raise Error(
                f"Cannot set '{key}': '{prefix}' is a {type(nxt).__name__}, "
                "not a mapping."
            )
        cursor = nxt
    cursor[parts[-1]] = value
    return cfg


def _lookup_dotted(root: Mapping[str, Any], path: str) -> Any:
    cursor: Any = root
    for part in path.split("."):
        if not isinstance(cursor, Mapping) or part not in cursor:
            raise Error(f"Unresolved interpolation reference '${{{path}}}'.")
        cursor = cursor[part]
    return cursor


def resolve_interpolations(cfg: Mapping[str, Any]) -> dict[str, Any]:
    """Resolve all ``${key}`` and ``${a.b}`` interpolations in ``cfg``."""
    root = _to_plain(cfg)

    def _resolve_key(path: str, stack: frozenset[str]) -> Any:
        if path in stack:
            cycle = " -> ".join([*sorted(stack), path])
            raise Error(f"Circular configuration interpolation: {cycle}.")
        raw = _lookup_dotted(root, path)
        if raw == MISSING:
            raise Error(
                f"Missing required configuration value: '{path}' "
                f"(referenced by '${{{path}}}')."
            )
        return _resolve_node(raw, stack | {path})

    def _resolve_node(node: Any, stack: frozenset[str]) -> Any:
        if isinstance(node, dict):
            return {k: _resolve_node(v, stack) for k, v in node.items()}
        if isinstance(node, list):
            return [_resolve_node(item, stack) for item in node]
        if isinstance(node, str):
            exact = _FULL_INTERPOLATION_RE.match(node)
            if exact is not None:
                return copy.deepcopy(_resolve_key(exact.group(1), stack))
            if "${" in node:
                return _INTERPOLATION_RE.sub(
                    lambda match: str(_resolve_key(match.group(1), stack)),
                    node,
                )
        return node

    resolved = _resolve_node(root, frozenset())
    if not isinstance(resolved, dict):
        raise Error("Resolved configuration root must be a mapping.")
    return resolved


def check_missing(cfg: Mapping[str, Any], prefix: str = "") -> None:
    """Raise :class:`Error` if any required ``???`` sentinel remains unset."""
    for key, value in cfg.items():
        dotted = f"{prefix}.{key}" if prefix else str(key)
        if value == MISSING:
            raise Error(f"Missing required configuration value: '{dotted}'.")
        if isinstance(value, Mapping):
            check_missing(value, dotted)
        elif isinstance(value, list):
            for idx, item in enumerate(value):
                item_path = f"{dotted}[{idx}]"
                if item == MISSING:
                    raise Error(
                        f"Missing required configuration value: '{item_path}'."
                    )
                if isinstance(item, Mapping):
                    check_missing(item, item_path)


def _find_single_config_in_dir(directory: Path, stem: str) -> Path | None:
    matches = [
        directory / f"{stem}{ext}"
        for ext in SUPPORTED_EXTENSIONS
        if (directory / f"{stem}{ext}").is_file()
    ]
    if len(matches) > 1:
        names = ", ".join(p.name for p in matches)
        raise Error(
            f"Ambiguous configuration '{stem}' in '{directory}': "
            f"found multiple files ({names}). Specify the file path explicitly."
        )
    return matches[0] if matches else None


def _available_models(directories: Iterable[Path]) -> list[str]:
    names: set[str] = set()
    for directory in directories:
        if not directory.is_dir():
            continue
        for ext in SUPPORTED_EXTENSIONS:
            for path in directory.glob(f"*{ext}"):
                names.add(path.stem)
    return sorted(names)


def _resolve_model_file(model_name: str, config_dir: Path | None) -> Path:
    candidate = Path(model_name)
    if candidate.suffix.lower() in SUPPORTED_EXTENSIONS or candidate.is_file():
        if not candidate.is_file():
            raise FileNotFoundError(
                f"Model configuration file not found: '{candidate}'"
            )
        return candidate

    search_dirs: list[Path] = []
    if config_dir is not None:
        search_dirs.append(config_dir / "model")
    search_dirs.append(PACKAGED_CONF_DIR / "model")

    for directory in search_dirs:
        found = _find_single_config_in_dir(directory, model_name)
        if found is not None:
            return found

    searched = ", ".join(f"'{d}'" for d in search_dirs)
    available = ", ".join(_available_models(search_dirs)) or "(none)"
    raise FileNotFoundError(
        f"Model '{model_name}' not found in {searched}. "
        f"Available models: {available}."
    )


def load_config(
    config: str | os.PathLike[str] | None = None,
    *,
    model: str | None = None,
    config_dir: str | os.PathLike[str] | None = None,
    overrides: Sequence[str] = (),
) -> dict[str, Any]:
    """Compose, override, interpolate, and validate a ``pykmclib`` configuration.

    Supports YAML (``.yaml`` / ``.yml``), TOML (``.toml``), and JSON
    (``.json``) files.

    :param config: Optional direct path to a standalone configuration file.
    :param model: Optional model name (or file path) resolved under
        ``<config_dir>/model/`` and packaged ``pykmclib/cli/conf/model/``.
    :param config_dir: Optional directory searched before the packaged configs.
    :param overrides: Sequence of ``key.subkey=value`` CLI override strings.
    :returns: Plain Python ``dict`` ready for :func:`pykmclib.cli.run`.
    """
    base_path = _find_single_config_in_dir(PACKAGED_CONF_DIR, "config")
    if base_path is None:
        raise Error(
            f"Packaged base configuration missing under '{PACKAGED_CONF_DIR}'."
        )
    cfg = load_file(base_path)
    cfg.pop("defaults", None)

    resolved_config_dir: Path | None = None
    if config_dir is not None:
        resolved_config_dir = Path(config_dir)
        if not resolved_config_dir.is_dir():
            raise FileNotFoundError(
                f"Configuration directory not found: '{resolved_config_dir}'"
            )
        custom_base = _find_single_config_in_dir(resolved_config_dir, "config")
        if custom_base is not None:
            custom_data = load_file(custom_base)
            custom_data.pop("defaults", None)
            cfg = deep_merge(cfg, custom_data)

    # Extract any `model=<name>` override before applying remaining overrides.
    selected_model = model
    remaining_overrides: list[tuple[str, Any]] = []
    for token in overrides:
        key, raw_value = parse_override(token)
        if key == "model":
            if config is not None:
                raise Error(
                    "Cannot specify both a direct config file and 'model=...'."
                )
            selected_model = str(parse_override_value(raw_value))
            continue
        remaining_overrides.append((key, parse_override_value(raw_value)))

    if config is not None and selected_model is not None:
        raise Error("Cannot specify both a direct config file and 'model=...'.")

    overlay: dict[str, Any] | None = None
    if config is not None:
        overlay = load_file(config)
        overlay.pop("defaults", None)
    elif selected_model is not None:
        model_file = _resolve_model_file(selected_model, resolved_config_dir)
        overlay = load_file(model_file)
        overlay.pop("defaults", None)

    if overlay is not None:
        overlay_ctrl = overlay.get("control")
        if (
            isinstance(overlay_ctrl, Mapping)
            and overlay_ctrl.get("dump_time_interval") is not None
            and "dump_interval" not in overlay_ctrl
            and isinstance(cfg.get("control"), dict)
        ):
            # Clear the packaged default dump_interval so files (especially
            # TOML, which has no null literal) can opt into dump_time_interval.
            cfg["control"]["dump_interval"] = None
        cfg = deep_merge(cfg, overlay)

    override_keys = {key for key, _ in remaining_overrides}
    if isinstance(cfg.get("control"), dict):
        if (
            "control.dump_time_interval" in override_keys
            and "control.dump_interval" not in override_keys
        ):
            for k, v in remaining_overrides:
                if k == "control.dump_time_interval" and v is not None:
                    cfg["control"]["dump_interval"] = None
        elif (
            "control.dump_interval" in override_keys
            and "control.dump_time_interval" not in override_keys
        ):
            for k, v in remaining_overrides:
                if k == "control.dump_interval" and v is not None:
                    cfg["control"]["dump_time_interval"] = None

    for key, value in remaining_overrides:
        apply_override(cfg, key, value)

    cfg = resolve_interpolations(cfg)
    check_missing(cfg)
    return cfg


def resolve_dotted(path: str) -> Any:
    """Import and return the object referenced by a dotted Python path.

    Supports module attributes, classes, functions, and classmethods such as
    ``pykmclib.KMCProcess.site_reaction``.
    """
    if not isinstance(path, str) or not path.strip():
        raise Error(f"Target path must be a non-empty string, got {path!r}.")
    parts = path.strip().split(".")
    if len(parts) < 2 or any(not p for p in parts):
        raise Error(
            f"Invalid dotted target path {path!r}; expected 'module.attr'."
        )

    last_exc: ImportError | None = None
    for split in range(len(parts) - 1, 0, -1):
        mod_name = ".".join(parts[:split])
        try:
            obj: Any = importlib.import_module(mod_name)
        except ModuleNotFoundError as exc:
            # Only backtrack when the missing module is the prefix we just
            # tried to import (or a parent inside it), not a missing dependency
            # imported *by* the target module.
            missing = exc.name or ""
            if missing == mod_name or mod_name.startswith(f"{missing}."):
                last_exc = exc
                continue
            raise Error(f"Failed to import target '{path}': {exc}") from exc
        except Exception as exc:
            raise Error(f"Failed to import target '{path}': {exc}") from exc

        for attr in parts[split:]:
            if not hasattr(obj, attr):
                raise Error(
                    f"Target '{path}' could not be resolved: "
                    f"{obj!r} has no attribute {attr!r}."
                )
            obj = getattr(obj, attr)
        return obj

    raise Error(f"Could not import target '{path}': {last_exc}") from last_exc


def instantiate(node: Any) -> Any:
    """Recursively instantiate mappings containing a ``_target_`` key."""
    if isinstance(node, list):
        return [instantiate(item) for item in node]
    if isinstance(node, tuple):
        return tuple(instantiate(item) for item in node)
    if isinstance(node, Mapping):
        if "_target_" in node:
            target = resolve_dotted(str(node["_target_"]))
            raw_args = node.get("_args_", ())
            if not isinstance(raw_args, (list, tuple)):
                raise TypeError(
                    f"'_args_' for target '{node['_target_']}' must be a list "
                    f"or tuple, got {type(raw_args).__name__}."
                )
            pos_args = [instantiate(arg) for arg in raw_args]
            kwargs = {
                str(k): instantiate(v)
                for k, v in node.items()
                if k not in {"_target_", "_args_"}
            }
            return target(*pos_args, **kwargs)
        return {k: instantiate(v) for k, v in node.items()}
    return node
