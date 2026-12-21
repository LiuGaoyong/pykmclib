"""Package level checks: the extension loads and the public API is exported."""

from __future__ import annotations

import importlib
import re

import pytest


def test_version_is_pep440():
    import pykmclib

    assert re.fullmatch(
        r"\d+\.\d+\.\d+([abc]\d+|\.dev\d+|\.post\d+)?", pykmclib.__version__
    )


def test_version_matches_the_installed_metadata():
    from importlib.metadata import version

    import pykmclib

    assert pykmclib.__version__ == version("pykmclib")


def test_backend_extension_is_importable():
    from pykmclib.core.backend import Backend

    assert callable(Backend.MPICommons.isMaster)
    assert Backend.MPICommons.isMaster() is True
    assert callable(Backend.MPICommons.barrier)


def test_functional_subpackages_are_importable_without_cycles():
    for module_name in (
        "pykmclib.core",
        "pykmclib.core.backend",
        "pykmclib.analysis",
        "pykmclib.plugins",
        "pykmclib.io",
        "pykmclib.cli",
    ):
        module = importlib.import_module(module_name)
        assert module is not None

    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("pykmclib.Backend")


def test_builtin_cpp_rate_calculators_are_registered():
    from pykmclib.core.backend import Custom

    names = {name for name in dir(Custom) if name.endswith("Calculator")}
    assert {"BucketsTestCalculator", "IsingTestCalculator"} <= names


def test_public_api_is_exported():
    import pykmclib

    for name in (
        "KMCLatticeModel",
        "KMCConfiguration",
        "KMCInteractions",
        "KMCProcess",
        "KMCLattice",
        "KMCUnitCell",
        "KMCControlParameters",
        "OnTheFlyMSD",
        "KMCRateCalculatorPlugin",
        "MPICommons",
        "MPIInfo",
        "Error",
        "TimeAveragedComposition",
        "EventCounter",
        "TimeLimitBreaker",
        "configure_rate_calculator",
        "disable_mpi",
        "enable_mpi",
        "mpi_info",
        "simulation_time",
        "suppress_output",
        "use_mpi",
    ):
        assert name in pykmclib.__all__
        assert getattr(pykmclib, name) is not None


def test_license_metadata_is_gpl_3_0_only():
    from importlib.metadata import metadata

    from pykmclib.core.backend import _backend

    meta = metadata("pykmclib")
    license_expr = meta.get("License-Expression") or meta.get("License") or ""
    assert "GPL-3.0-only" in license_expr
    assert "GPL-3.0-or-later" not in license_expr
    assert "GPL-3.0-only" in (_backend.__doc__ or "")
    assert "GPL-3.0-or-later" not in (_backend.__doc__ or "")


@pytest.mark.parametrize("rng_name", ["MT", "MINSTD", "RANLUX24", "RANLUX48"])
def test_rng_types_are_exposed_and_accepted(rng_name):
    from pykmclib.core.backend import Backend

    assert isinstance(getattr(Backend, rng_name), int)
    assert Backend.setRngType(getattr(Backend, rng_name))


def test_device_rng_is_available():
    """std::random_device is backed by a real entropy source on every supported platform."""
    from pykmclib.core.backend import Backend

    try:
        assert Backend.setRngType(Backend.DEVICE) is True
    finally:
        Backend.setRngType(Backend.MT)


def test_type_information_is_shipped():
    from importlib.resources import files

    package = files("pykmclib")
    assert package.joinpath("py.typed").is_file()
    assert package.joinpath("core", "backend", "_backend.pyi").is_file()
