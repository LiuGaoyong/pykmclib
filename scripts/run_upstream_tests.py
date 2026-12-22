#!/usr/bin/env python3
"""Run the upstream KMCLib test suites against the installed pykmclib.

The upstream tests live in the vendored subtree and import ``KMCLib``; this
runner aliases ``KMCLib`` to ``pykmclib``, ``KMCLib.Backend`` to
``pykmclib.core.backend``, and every upstream front-end subpackage under
``pykmclib._core`` to the matching ``KMCLib.<subpackage>`` name, so the tests
exercise pykmclib unchanged.  Nothing is downloaded - the subtree always holds
the tests of the vendored commit.

Usage
-----
    python scripts/run_upstream_tests.py --units      # upstream unit tests (~2 s)
    python scripts/run_upstream_tests.py --functests  # end-to-end runs (a few minutes)
    python scripts/run_upstream_tests.py --units -k OnTheFlyMSD
"""

from __future__ import annotations

import argparse
import contextlib
import importlib
import importlib.util
import os
import pkgutil
import shutil
import sys
import tempfile
import unittest
from collections.abc import Iterator
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
UPSTREAM_PY = REPO_ROOT / "third_party" / "KMCLib" / "python"
UNITTEST_DIR = UPSTREAM_PY / "unittest"
FUNCTEST_DIR = UPSTREAM_PY / "functest"

# Failures that come from the platform / the installed numpy, not from pykmclib.
# ``--strict`` turns them into failures.
XFAIL = {
    # numpy >= 1.24 refuses to build an array from a ragged list of lists.
    "KMCLibTest.Utilities.CheckUtilitiesTest.CheckUtilitiesTest.testCheckCellVectors": "numpy>=1.24 rejects ragged arrays",
    # std::random_device has real entropy here, so the DEVICE rng is accepted.
    "KMCLibTest.CoreComponents.KMCLatticeModelTest.KMCLatticeModelTest.testRunRngTypeDevice": "std::random_device has entropy on this platform",
    # Two consecutive appends are expected to happen within the 0.1 s wall-clock
    # flush interval; the test flakes on a loaded machine (unrelated to pykmclib).
    "KMCLibTest.Utilities.Trajectory.TrajectoryTest.TrajectoryTest.testAppendAndFlushTime": "asserts on elapsed wall-clock time; flakes under load",
}

# Windows only: with a flush interval of zero these tests expect the next
# append to flush, i.e. two consecutive time.time() readings to differ.  Up to
# Python 3.12 the Windows clock only ticks every ~15.6 ms, so the readings are
# often equal and nothing is flushed.
_COARSE_CLOCK = "needs time.time() to advance between two calls; the Windows clock ticks every ~15.6 ms"
if sys.platform == "win32":
    XFAIL.update(
        {
            "KMCLibTest.Utilities.Trajectory.LatticeTrajectoryTest.LatticeTrajectoryTest.testAppend": _COARSE_CLOCK,
            "KMCLibTest.Utilities.Trajectory.TrajectoryTest.TrajectoryTest.testAppendTimeUpdate": _COARSE_CLOCK,
        }
    )


_DEFAULT_FUNCTEST_SEED = 2014


@contextlib.contextmanager
def _deterministic_time_seed(seed: int | None) -> Iterator[None]:
    """Replace wall-clock RNG seeding (``time_seed=True``) with a fixed seed.

    Upstream functional tests such as ``Diffusion1DTest`` and
    ``TimeStepDistributionTest`` omit ``seed`` (triggering wall-clock seeding)
    and then assert 3-sigma Monte Carlo bounds on a single run, which
    statistically fails ~1% of CI runs even when the KMC engine is exact.
    Overriding only ``time_seed=True`` calls leaves explicit seeds in all other
    functional tests untouched while keeping ``third_party/KMCLib/`` frozen.
    """
    if seed is None:
        yield
        return

    from typing import Any

    from pykmclib.core.backend import Backend

    backend_mod: Any = Backend
    original = backend_mod.seedRandom

    def _seeded(time_seed: bool, value: int) -> None:
        if time_seed:
            original(False, seed)
        else:
            original(False, value)

    backend_mod.seedRandom = _seeded
    try:
        yield
    finally:
        backend_mod.seedRandom = original


def alias_kmclib() -> None:
    """Make ``import KMCLib...`` resolve to pykmclib, without re-executing modules."""
    import pykmclib
    import pykmclib._core
    import pykmclib.core.backend

    for package, prefix in (
        (pykmclib._core, "pykmclib._core."),
        (pykmclib.core.backend, "pykmclib.core.backend."),
    ):
        for info in pkgutil.walk_packages(package.__path__, prefix=prefix):
            try:
                importlib.import_module(info.name)
            except Exception as exc:  # noqa: BLE001  # pragma: no cover - optional (ATK) modules
                print(
                    f"warning: could not import {info.name}: {exc}",
                    file=sys.stderr,
                )

    sys.modules["KMCLib"] = pykmclib
    sys.modules["KMCLib.Backend"] = pykmclib.core.backend
    for name, module in list(sys.modules.items()):
        if name.startswith("pykmclib._core."):
            sys.modules["KMCLib." + name[len("pykmclib._core.") :]] = module
        elif name.startswith("pykmclib.core.backend."):
            sys.modules[
                "KMCLib.Backend." + name[len("pykmclib.core.backend.") :]
            ] = module


def load_file(path: Path, name: str) -> unittest.TestSuite:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return unittest.defaultTestLoader.loadTestsFromModule(module)


def iter_cases(suite: unittest.TestSuite) -> Iterator[unittest.TestCase]:
    for test in suite:
        if isinstance(test, unittest.TestSuite):
            yield from iter_cases(test)
        else:
            yield test


def test_id(test: unittest.TestCase) -> str:
    cls = type(test)
    return f"{cls.__module__}.{cls.__name__}.{test._testMethodName}"


class Recorder(unittest.TextTestResult):
    """Collect ids of failures and errors."""

    def __init__(self, *args, **kwargs) -> None:
        super().__init__(*args, **kwargs)
        self.failed_ids: list[str] = []

    def addFailure(self, test, err) -> None:
        super().addFailure(test, err)
        self.failed_ids.append(test_id(test))

    def addError(self, test, err) -> None:
        super().addError(test, err)
        self.failed_ids.append(test_id(test))


def run_suite(
    suite: unittest.TestSuite,
    title: str,
    strict: bool,
    workdir: Path | None = None,
) -> list[str]:
    """Run one suite in a scratch directory, skipping known failures."""
    known = []
    selected = unittest.TestSuite()
    for test in iter_cases(suite):
        identifier = test_id(test)
        if identifier in XFAIL and not strict:
            known.append(identifier)
            continue
        selected.addTest(test)

    with contextlib.ExitStack() as stack:
        if workdir is None:
            workdir = Path(
                stack.enter_context(
                    tempfile.TemporaryDirectory(prefix="pykmclib-upstream-")
                )
            )
        previous = os.getcwd()
        os.chdir(workdir)
        try:
            print(f"\n=== {title} ===", flush=True)
            runner = unittest.TextTestRunner(
                verbosity=1, stream=sys.stdout, resultclass=Recorder
            )
            result = runner.run(selected)
        finally:
            os.chdir(previous)

    assert isinstance(result, Recorder)
    for identifier in known:
        print(f"known failure: {identifier} ({XFAIL[identifier]})")
    if result.skipped:
        print(f"{len(result.skipped)} skipped by the test framework")
    print(
        f"ran {result.testsRun} test(s): {len(result.failed_ids)} failed, {len(known)} known failure(s) skipped"
    )
    return result.failed_ids


def collect_units(filter_text: str | None) -> list[unittest.TestSuite]:
    sys.path.insert(0, str(UNITTEST_DIR))
    discovered = unittest.TestLoader().discover(
        str(UNITTEST_DIR), pattern="*Test.py", top_level_dir=str(UNITTEST_DIR)
    )
    seen: set[str] = set()
    suite = unittest.TestSuite()
    for test in iter_cases(discovered):
        identifier = test_id(test)
        if identifier in seen:
            continue
        seen.add(identifier)
        if filter_text and filter_text not in identifier:
            continue
        suite.addTest(test)
    return [suite]


def collect_functests(
    filter_text: str | None,
) -> list[tuple[str, Path, unittest.TestSuite]]:
    suites = []
    for path in sorted(FUNCTEST_DIR.rglob("*Test.py")):
        relative = path.relative_to(FUNCTEST_DIR).with_suffix("")
        name = "functest." + ".".join(relative.parts)
        suite = load_file(path, name)
        if filter_text:
            filtered = unittest.TestSuite()
            for test in iter_cases(suite):
                if filter_text in test_id(test):
                    filtered.addTest(test)
            suite = filtered
        if suite.countTestCases():
            # Upstream runs each functional test from its own directory (some of
            # them load config.py / process scripts by relative path).
            suites.append((name, path.parent, suite))
    return suites


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--units",
        action="store_true",
        help="run the upstream unit test suite (default)",
    )
    group.add_argument(
        "--functests",
        action="store_true",
        help="run the upstream end-to-end suites",
    )
    parser.add_argument(
        "-k",
        "--filter",
        default=None,
        help="only run tests whose id contains this substring",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="treat known-failing tests as failures",
    )
    parser.add_argument(
        "--functest-seed",
        type=int,
        default=_DEFAULT_FUNCTEST_SEED,
        help=(
            "deterministic RNG seed substituted for wall-clock seeding "
            f"(seed=None) during --functests (default: {_DEFAULT_FUNCTEST_SEED})"
        ),
    )
    parser.add_argument(
        "--random-seed",
        action="store_true",
        help="keep upstream wall-clock seeding (seed=None) during --functests",
    )
    args = parser.parse_args(argv)

    alias_kmclib()

    failures: list[str] = []
    if args.functests:
        functest_seed = None if args.random_seed else args.functest_seed
        with _deterministic_time_seed(functest_seed):
            for name, directory, suite in collect_functests(args.filter):
                # Upstream runs each functional test from its own directory
                # because some of them load config.py by relative path; copy
                # the directory to scratch space so the vendored tree stays
                # pristine.
                with tempfile.TemporaryDirectory(
                    prefix="pykmclib-functest-"
                ) as tmpdir:
                    scratch = Path(tmpdir)
                    shutil.copytree(directory, scratch, dirs_exist_ok=True)
                    failures.extend(
                        run_suite(suite, name, args.strict, workdir=scratch)
                    )
    else:
        for suite in collect_units(args.filter):
            failures.extend(
                run_suite(suite, "upstream unit tests", args.strict)
            )

    if failures:
        print("\nfailed:")
        for identifier in failures:
            print(f"  {identifier}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
