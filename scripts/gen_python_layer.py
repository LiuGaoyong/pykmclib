#!/usr/bin/env python3
"""Regenerate ``src/pykmclib/_core`` from the vendored upstream tree.

The upstream KMCLib Python layer lives in ``third_party/KMCLib/python/src/KMCLib``
(a git subtree, so it is always present and always in sync with whatever commit
is vendored).  pykmclib mirrors it under :mod:`pykmclib._core`, rewriting only
the absolute imports::

    from KMCLib.Backend import Backend  ->  from pykmclib.core.backend import Backend
    from KMCLib.CoreComponents...       ->  from pykmclib._core.CoreComponents...

Everything else is byte-identical to upstream, so a refresh is a mechanical,
reviewable diff.  Custom pykmclib features live outside ``_core/`` as subclasses
in :mod:`pykmclib.core`.

Upstream's top-level ``__init__.py`` (which imports ``NanoLanguage`` and prints
a banner on import) and empty ``Backend/__init__.py`` (replaced by
``src/pykmclib/core/backend/``) are skipped; ``src/pykmclib/_core/__init__.py`` is
maintained by hand as a package marker.

Any other ``.py`` file in ``src/pykmclib/_core`` that has no upstream
counterpart (for example a module upstream deleted) is reported and fails
``--check``.

Usage
-----
    python scripts/gen_python_layer.py           # refresh src/pykmclib/_core
    python scripts/gen_python_layer.py --check   # verify no drift (CI)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
UPSTREAM_DIR = (
    REPO_ROOT / "third_party" / "KMCLib" / "python" / "src" / "KMCLib"
)
DEST_DIR = REPO_ROOT / "src" / "pykmclib" / "_core"

# Upstream files intentionally omitted from _core/.
SKIP = {
    Path("__init__.py"),
    Path("Backend/__init__.py"),
}

# Hand-written files allowed inside _core/.
OURS = {
    Path("__init__.py"),
}

BACKEND_IMPORT_RE = re.compile(
    r"^(?P<indent>\s*)(?P<kw>from|import)\s+KMCLib\.Backend\b",
    re.MULTILINE,
)
IMPORT_RE = re.compile(
    r"^(?P<indent>\s*)(?P<kw>from|import)\s+KMCLib\b",
    re.MULTILINE,
)


def rewrite(text: str) -> str:
    """Rewrite absolute ``KMCLib`` imports to ``pykmclib.core.backend`` / ``pykmclib._core``."""
    text = BACKEND_IMPORT_RE.sub(
        lambda m: f"{m.group('indent')}{m.group('kw')} pykmclib.core.backend",
        text,
    )
    return IMPORT_RE.sub(
        lambda m: f"{m.group('indent')}{m.group('kw')} pykmclib._core",
        text,
    )


def iter_upstream_files() -> list[Path]:
    """All Python files of the upstream front end mirrored into ``_core/``."""
    return sorted(
        rel
        for p in UPSTREAM_DIR.rglob("*.py")
        if (rel := p.relative_to(UPSTREAM_DIR)) not in SKIP
    )


def iter_extra_files(upstream: list[Path]) -> list[Path]:
    """Python files in ``_core/`` that neither come from upstream nor are ours."""
    known = set(upstream) | OURS
    if not DEST_DIR.is_dir():
        return []
    return sorted(
        p.relative_to(DEST_DIR)
        for p in DEST_DIR.rglob("*.py")
        if p.relative_to(DEST_DIR) not in known
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--check", action="store_true", help="report drift instead of writing"
    )
    args = parser.parse_args(argv)

    if not UPSTREAM_DIR.is_dir():
        print(
            f"error: {UPSTREAM_DIR} is missing (run 'git subtree pull' first)",
            file=sys.stderr,
        )
        return 2

    upstream = iter_upstream_files()
    extra = iter_extra_files(upstream)

    stale: list[Path] = []
    written: list[Path] = []
    for relative in upstream:
        source = UPSTREAM_DIR / relative
        target = DEST_DIR / relative
        content = rewrite(source.read_text(encoding="utf-8"))
        if target.is_file() and target.read_text(encoding="utf-8") == content:
            continue
        if args.check:
            stale.append(relative)
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8", newline="\n")
        written.append(relative)

    if args.check:
        if stale:
            print("stale files (run scripts/gen_python_layer.py):")
            for relative in stale:
                print(f"  {relative}")
        if extra:
            print(
                "files without an upstream counterpart (delete them, or list them in OURS):"
            )
            for relative in extra:
                print(f"  {relative}")
        if stale or extra:
            return 1
        print("python layer is up to date")
        return 0

    for relative in written:
        print(f"wrote {relative}")
    for relative in extra:
        print(
            f"warning: {relative} has no upstream counterpart and is not listed in OURS",
            file=sys.stderr,
        )
    print(
        f"{len(written)} file(s) regenerated from {UPSTREAM_DIR.relative_to(REPO_ROOT)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
