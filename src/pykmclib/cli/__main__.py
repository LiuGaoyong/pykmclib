"""Support running the CLI via ``python -m pykmclib.cli``."""

from __future__ import annotations

from .app import main

if __name__ == "__main__":
    raise SystemExit(main())
