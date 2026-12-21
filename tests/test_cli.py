"""The ``pykmclib`` command (Hydra based)."""

from __future__ import annotations

import subprocess
import sys

import pytest

from pykmclib.cli import _hydra_problem, site_types

ENTRY_POINT = "import sys; from pykmclib.cli import main; sys.exit(main())"

CONFIGURATION_SCRIPT = """\
from pykmclib import *

unit_cell = KMCUnitCell(cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                        basis_points=[[0.0, 0.0, 0.0]])
lattice = KMCLattice(unit_cell=unit_cell, repetitions=(4, 4, 1), periodic=(True, True, False))
configuration = KMCConfiguration(lattice=lattice, types=["B"] * 16, possible_types=["A", "B"])
"""

INTERACTIONS_SCRIPT = """\
from pykmclib import *

processes = [
    KMCProcess([[0.0, 0.0, 0.0]], ["A"], ["B"], basis_sites=[0], rate_constant=4.0),
    KMCProcess([[0.0, 0.0, 0.0]], ["B"], ["A"], basis_sites=[0], rate_constant=1.0),
]
interactions = KMCInteractions(processes=processes, implicit_wildcards=True)
"""


def pykmclib(*args, cwd, prelude=""):
    """Run the console script entry point in a fresh interpreter."""
    return subprocess.run(
        [sys.executable, "-c", prelude + ENTRY_POINT, *args],
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=300,
    )


def run_directories(root):
    """The Hydra output directories below ``root`` (one per run)."""
    return sorted(path.parent for path in root.rglob(".hydra"))


def test_site_types_fills_and_overrides():
    assert site_types("A", 4) == ["A", "A", "A", "A"]
    assert site_types("A", 4, {1: "B", "3": "C"}) == ["A", "B", "A", "C"]
    with pytest.raises(ValueError):
        site_types("A", 4, {4: "B"})
    with pytest.raises(ValueError):
        site_types("A", -1)
    with pytest.raises(ValueError):
        site_types("A", True)  # type: ignore[arg-type]


def test_missing_hydra_is_reported(tmp_path):
    result = pykmclib(
        "model=diffusion1d",
        cwd=tmp_path,
        prelude="import sys; sys.modules['hydra'] = None; ",
    )
    assert result.returncode == 1
    assert "pip install hydra-core" in result.stderr


def test_old_hydra_is_rejected_on_python_3_14():
    problem = _hydra_problem("1.3.8", (3, 14, 0))
    assert problem is not None
    assert "1.3.8" in problem
    assert _hydra_problem("1.3.8", (3, 13, 9)) is None
    assert _hydra_problem("1.4.0rc3", (3, 14, 0)) is None
    assert _hydra_problem("2.0", (3, 15, 0)) is None


def test_packaged_example_runs(tmp_path):
    result = pykmclib(
        "model=diffusion1d",
        "control.number_of_steps=5000",
        "control.dump_interval=5000",
        "control.seed=3",
        "quiet=true",
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert "KMCLib:" not in result.stdout

    (output,) = run_directories(tmp_path)
    assert (output / "traj.xyz").read_text(encoding="utf-8").strip()
    msd_lines = (
        (output / "analysis_0_OnTheFlyMSD.txt")
        .read_text(encoding="utf-8")
        .strip()
        .splitlines()
    )
    assert "MSD_x" in msd_lines[0]
    # Regression test: t_max=50.0 populates dozens of valid MSD bins (the old
    # t_max=2500.0 default left 98/100 bins empty).
    assert len(msd_lines) > 50


def test_null_analysis_and_parameterized_rate_calculator_from_cwd(tmp_path):
    (tmp_path / "local_model.py").write_text(
        """\
import numpy as np
from pykmclib import (
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
)

def build_config():
    cell = KMCUnitCell(np.eye(3), [[0.0, 0.0, 0.0]])
    lat = KMCLattice(cell, (4, 1, 1), (True, False, False))
    return KMCConfiguration.from_uniform(lat, "A", possible_types=["A", "B"])

def build_inter():
    return KMCInteractions([
        KMCProcess([[0, 0, 0]], ["A"], ["B"], basis_sites=[0], rate_constant=1.0),
        KMCProcess([[0, 0, 0]], ["B"], ["A"], basis_sites=[0], rate_constant=1.0),
    ])

class ScaledRate(KMCRateCalculatorPlugin):
    scale = 1.0
    def rate(self, coords, before, after, rate_constant, number, where):
        return rate_constant * self.scale
""",
        encoding="utf-8",
    )
    conf_dir = tmp_path / "conf" / "model"
    conf_dir.mkdir(parents=True)
    (conf_dir / "local.yaml").write_text(
        """\
# @package _global_
model:
  configuration:
    _target_: local_model.build_config
  interactions:
    _target_: local_model.build_inter
  rate_calculator:
    _class_: local_model.ScaledRate
    scale: 2.5
control:
  number_of_steps: 20
  dump_interval: 20
  seed: 1
analysis: null
breakers: null
quiet: true
""",
        encoding="utf-8",
    )

    # Strip "" before invoking main() to mimic an installed console script.
    result = pykmclib(
        "--config-dir",
        "conf",
        "model=local",
        "model.rate_calculator.scale=5.0",
        cwd=tmp_path,
        prelude="import sys; sys.path[:] = [p for p in sys.path if p != '']; ",
    )
    assert result.returncode == 0, result.stderr
    assert "KMCLib:" not in result.stdout
    assert len(run_directories(tmp_path)) == 1


def test_model_from_scripts(tmp_path):
    (tmp_path / "config.py").write_text(CONFIGURATION_SCRIPT)
    (tmp_path / "processes.py").write_text(INTERACTIONS_SCRIPT)

    result = pykmclib(
        "model=script",
        "configuration_script=config.py",
        "interactions_script=processes.py",
        "control.number_of_steps=50",
        "control.dump_interval=10",
        "control.seed=5",
        "trajectory.filename=traj.py",
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    (output,) = run_directories(tmp_path)
    assert (output / "traj.py").read_text().strip()


def test_multirun_creates_one_directory_per_value(tmp_path):
    result = pykmclib(
        "--multirun",
        "model=diffusion1d",
        "control.number_of_steps=50",
        "control.dump_interval=50",
        "control.seed=1,2",
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert len(run_directories(tmp_path)) == 2


def test_a_model_is_required(tmp_path):
    result = pykmclib(cwd=tmp_path)
    assert result.returncode != 0
    assert "model" in result.stderr
