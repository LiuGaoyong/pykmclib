"""The repository maintenance scripts (only testable from a source checkout)."""

from __future__ import annotations

import importlib.util
import shutil
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT = REPO_ROOT / "scripts" / "gen_python_layer.py"
UPSTREAM = REPO_ROOT / "third_party" / "KMCLib" / "python" / "src" / "KMCLib"

pytestmark = pytest.mark.skipif(
    not (SCRIPT.is_file() and UPSTREAM.is_dir()),
    reason="needs a source checkout with the vendored upstream tree",
)


@pytest.fixture
def gen_python_layer():
    spec = importlib.util.spec_from_file_location("gen_python_layer", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_python_layer_matches_the_vendored_snapshot(gen_python_layer):
    assert gen_python_layer.main(["--check"]) == 0


def test_check_reports_files_without_upstream_counterpart(
    gen_python_layer, tmp_path, monkeypatch, capsys
):
    package = tmp_path / "pykmclib"
    shutil.copytree(
        gen_python_layer.DEST_DIR,
        package,
        ignore=shutil.ignore_patterns("__pycache__", "*.so", "*.pyd"),
    )
    (package / "Utilities" / "Stray.py").write_text("# not part of upstream\n")
    monkeypatch.setattr(gen_python_layer, "DEST_DIR", package)

    assert gen_python_layer.main(["--check"]) == 1
    assert "Utilities/Stray.py" in capsys.readouterr().out.replace("\\", "/")


def test_upstream_runner_deterministic_time_seed():
    runner_path = REPO_ROOT / "scripts" / "run_upstream_tests.py"
    spec = importlib.util.spec_from_file_location(
        "run_upstream_tests", runner_path
    )
    assert spec is not None and spec.loader is not None
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)

    from pykmclib.core.backend import Backend

    original = Backend.seedRandom
    Backend.seedRandom(False, 2014)
    expected_2014 = [Backend.randomDouble01() for _ in range(5)]
    Backend.seedRandom(False, 77)
    expected_77 = [Backend.randomDouble01() for _ in range(5)]

    with runner._deterministic_time_seed(2014):
        # Wall-clock seeding (time_seed=True) is pinned to the fixed seed.
        Backend.seedRandom(True, 1)
        run1 = [Backend.randomDouble01() for _ in range(5)]
        Backend.seedRandom(True, 999)
        run2 = [Backend.randomDouble01() for _ in range(5)]
        assert run1 == expected_2014
        assert run2 == expected_2014

        # Explicit seeds (time_seed=False) remain untouched.
        Backend.seedRandom(False, 77)
        explicit = [Backend.randomDouble01() for _ in range(5)]
        assert explicit == expected_77

    assert Backend.seedRandom is original
