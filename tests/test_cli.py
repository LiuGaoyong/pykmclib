"""Tests for the multi-format (YAML, TOML, JSON) ``pykmclib`` CLI."""

from __future__ import annotations

import json
import subprocess
import sys

import pytest

from pykmclib import Error, KMCRateCalculatorPlugin
from pykmclib.cli import _rate_calculator, load_config, run, site_types
from pykmclib.cli.config import (
    expand_sweep,
    load_file,
    parse_override_value,
    split_sweep_values,
)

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


class _DummyScaleCalc(KMCRateCalculatorPlugin):
    scale = 1.0

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ):
        return rate_constant * self.scale


def _dummy_rate_factory(scale: float = 2.0):
    return _DummyScaleCalc.configured(scale=scale)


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
    """The CLI output directories below ``root`` (one per run)."""
    return sorted(path.parent for path in root.rglob(".pykmclib"))


def test_site_types_fills_and_overrides():
    assert site_types("A", 4) == ["A", "A", "A", "A"]
    assert site_types("A", 4, {1: "B", "3": "C"}) == ["A", "B", "A", "C"]
    with pytest.raises(ValueError):
        site_types("A", 4, {4: "B"})
    with pytest.raises(ValueError):
        site_types("A", -1)
    with pytest.raises(ValueError):
        site_types("A", True)  # type: ignore[arg-type]


def test_rate_calculator_resolution_modes():
    assert _rate_calculator("IsingTestCalculator") == "IsingTestCalculator"

    cls_path = f"{__name__}._DummyScaleCalc"
    assert _rate_calculator(cls_path) is _DummyScaleCalc

    configured = _rate_calculator({"_class_": cls_path, "scale": 4.5})
    assert issubclass(configured, _DummyScaleCalc)
    assert configured.scale == pytest.approx(4.5)

    via_factory = _rate_calculator(
        {"_target_": f"{__name__}._dummy_rate_factory", "scale": 3.0}
    )
    assert issubclass(via_factory, _DummyScaleCalc)
    assert via_factory.scale == pytest.approx(3.0)


def test_yaml12_scientific_notation_and_chemical_species(tmp_path):
    cfg_file = tmp_path / "catalysis.yaml"
    cfg_file.write_text(
        """\
species: [E, NO, ON, OFF, yes, no]
rates: [1e5, 1e-5, 1.0e5, 2.5e-3]
flags: [true, false, True, False]
empty: null
date_label: 2026-12-22
""",
        encoding="utf-8",
    )
    data = load_file(cfg_file)
    assert data["species"] == ["E", "NO", "ON", "OFF", "yes", "no"]
    assert data["rates"] == [1e5, 1e-5, 1.0e5, 2.5e-3]
    assert all(isinstance(v, float) for v in data["rates"])
    assert data["flags"] == [True, False, True, False]
    assert data["empty"] is None
    assert data["date_label"] == "2026-12-22"

    assert parse_override_value("NO") == "NO"
    assert parse_override_value("1e-5") == pytest.approx(1e-5)
    assert parse_override_value("1e5") == pytest.approx(1e5)
    assert parse_override_value("true") is True
    assert parse_override_value("null") is None
    assert parse_override_value("[1, 2, 3]") == [1, 2, 3]
    assert parse_override_value("C:/tmp/out") == "C:/tmp/out"
    assert parse_override_value("dir: with colon") == "dir: with colon"
    # True YAML 1.2 Core Schema integer rules: no sexagesimal 10:20, decimal 010.
    assert parse_override_value("10:20") == "10:20"
    assert parse_override_value("010") == 10
    assert parse_override_value("0o10") == 8
    assert parse_override_value("0x10") == 16
    assert parse_override_value("1_000") == 1000


def test_in_process_cli_run_writes_analysis_and_trajectory(tmp_path):
    cfg = {
        "model": {
            "configuration": {
                "_target_": "pykmclib.KMCConfiguration",
                "lattice": {
                    "_target_": "pykmclib.KMCLattice",
                    "unit_cell": {
                        "_target_": "pykmclib.KMCUnitCell",
                        "cell_vectors": [
                            [1.0, 0.0, 0.0],
                            [0.0, 1.0, 0.0],
                            [0.0, 0.0, 1.0],
                        ],
                        "basis_points": [[0.0, 0.0, 0.0]],
                    },
                    "repetitions": [4, 1, 1],
                    "periodic": [True, False, False],
                },
                "types": {
                    "_target_": "pykmclib.cli.site_types",
                    "default": "A",
                    "count": 4,
                    "overrides": {0: "B"},
                },
                "possible_types": ["A", "B"],
            },
            "interactions": {
                "_target_": "pykmclib.KMCInteractions",
                "implicit_wildcards": True,
                "processes": [
                    {
                        "_target_": "pykmclib.KMCProcess",
                        "coordinates": [[0.0, 0.0, 0.0]],
                        "elements_before": ["A"],
                        "elements_after": ["B"],
                        "basis_sites": [0],
                        "rate_constant": 1.0,
                    },
                    {
                        "_target_": "pykmclib.KMCProcess",
                        "coordinates": [[0.0, 0.0, 0.0]],
                        "elements_before": ["B"],
                        "elements_after": ["A"],
                        "basis_sites": [0],
                        "rate_constant": 1.0,
                    },
                ],
            },
            "rate_calculator": {
                "_class_": f"{__name__}._DummyScaleCalc",
                "scale": 2.0,
            },
        },
        "control": {
            "_target_": "pykmclib.KMCControlParameters",
            "number_of_steps": 40,
            "dump_interval": 20,
            "analysis_interval": 1,
            "seed": 9,
        },
        "trajectory": {"filename": "sub/traj.xyz", "type": "xyz"},
        "analysis": [
            {
                "_target_": "pykmclib.TimeAveragedComposition",
                "time_interval": 0.5,
            }
        ],
        "breakers": [],
        "quiet": True,
    }

    model = run(cfg, tmp_path / "out")
    assert model.steps_executed == 40
    assert (
        (tmp_path / "out" / "sub" / "traj.xyz")
        .read_text(encoding="utf-8")
        .strip()
    )
    assert (
        tmp_path / "out" / "analysis_0_TimeAveragedComposition.txt"
    ).is_file()


def test_toml_direct_and_config_dir_runs(tmp_path):
    toml_content = """\
adsorption_rate = 2.0
desorption_rate = 1.0
quiet = true

[model.configuration]
_target_ = "pykmclib.KMCConfiguration"
possible_types = ["E", "NO"]

[model.configuration.lattice]
_target_ = "pykmclib.KMCLattice"
repetitions = [4, 1, 1]
periodic = [true, false, false]

[model.configuration.lattice.unit_cell]
_target_ = "pykmclib.KMCUnitCell"
cell_vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
basis_points = [[0.0, 0.0, 0.0]]

[model.configuration.types]
_target_ = "pykmclib.cli.site_types"
default = "E"
count = 4
overrides = { "1" = "NO" }

[model.interactions]
_target_ = "pykmclib.KMCInteractions"
implicit_wildcards = true

[[model.interactions.processes]]
_target_ = "pykmclib.KMCProcess"
coordinates = [[0.0, 0.0, 0.0]]
elements_before = ["E"]
elements_after = ["NO"]
basis_sites = [0]
rate_constant = "${adsorption_rate}"

[[model.interactions.processes]]
_target_ = "pykmclib.KMCProcess"
coordinates = [[0.0, 0.0, 0.0]]
elements_before = ["NO"]
elements_after = ["E"]
basis_sites = [0]
rate_constant = "${desorption_rate}"

[control]
number_of_steps = 40
dump_interval = 40
analysis_interval = 1
seed = 5

[trajectory]
filename = ""

[[analysis]]
_target_ = "pykmclib.TimeAveragedComposition"
time_interval = 0.5
"""
    # 1. Direct -c file invocation
    direct_file = tmp_path / "sim.toml"
    direct_file.write_text(toml_content, encoding="utf-8")
    out_direct = tmp_path / "out_direct"
    res = pykmclib(
        "-c",
        str(direct_file),
        "-o",
        str(out_direct),
        "adsorption_rate=3.0",
        cwd=tmp_path,
    )
    assert res.returncode == 0, res.stderr
    assert (out_direct / ".pykmclib" / "config.yaml").is_file()
    assert (
        (out_direct / "analysis_0_TimeAveragedComposition.txt")
        .read_text(encoding="utf-8")
        .strip()
    )

    # 2. Positional file path + trajectory override
    out_pos = tmp_path / "out_pos"
    res_pos = pykmclib(
        str(direct_file),
        "-o",
        str(out_pos),
        "trajectory.filename=traj.xyz",
        "trajectory.type=xyz",
        cwd=tmp_path,
    )
    assert res_pos.returncode == 0, res_pos.stderr
    assert (out_pos / "traj.xyz").read_text(encoding="utf-8").strip()

    # 3. --config-dir with model=<stem> resolving .toml
    conf_model = tmp_path / "conf" / "model"
    conf_model.mkdir(parents=True)
    (conf_model / "langmuir_toml.toml").write_text(
        toml_content, encoding="utf-8"
    )
    out_dir = tmp_path / "out_dir"
    res_dir = pykmclib(
        "--config-dir",
        "conf",
        "model=langmuir_toml",
        f"output_dir={out_dir.as_posix()}",
        cwd=tmp_path,
    )
    assert res_dir.returncode == 0, res_dir.stderr
    assert (out_dir / "analysis_0_TimeAveragedComposition.txt").is_file()


def test_json_direct_and_config_dir_runs(tmp_path):
    payload = {
        "hop_rate": 1.5,
        "model": {
            "configuration": {
                "_target_": "pykmclib.KMCConfiguration",
                "lattice": {
                    "_target_": "pykmclib.KMCLattice",
                    "unit_cell": {
                        "_target_": "pykmclib.KMCUnitCell",
                        "cell_vectors": [
                            [1.0, 0.0, 0.0],
                            [0.0, 1.0, 0.0],
                            [0.0, 0.0, 1.0],
                        ],
                        "basis_points": [[0.0, 0.0, 0.0]],
                    },
                    "repetitions": [6, 1, 1],
                    "periodic": [True, False, False],
                },
                "types": {
                    "_target_": "pykmclib.cli.site_types",
                    "default": "A",
                    "count": 6,
                    "overrides": {"2": "B"},
                },
                "possible_types": ["A", "B"],
            },
            "interactions": {
                "_target_": "pykmclib.KMCInteractions",
                "implicit_wildcards": True,
                "processes": [
                    {
                        "_target_": "pykmclib.KMCProcess.hop",
                        "displacement": [1, 0, 0],
                        "species": "B",
                        "vacancy": "A",
                        "rate_constant": "${hop_rate}",
                    },
                    {
                        "_target_": "pykmclib.KMCProcess.hop",
                        "displacement": [-1, 0, 0],
                        "species": "B",
                        "vacancy": "A",
                        "rate_constant": "${hop_rate}",
                    },
                ],
            },
            "rate_calculator": None,
        },
        "control": {
            "number_of_steps": 50,
            "dump_interval": 50,
            "analysis_interval": 1,
            "seed": 11,
        },
        "trajectory": {
            "filename": "traj_${control.seed}.xyz",
            "type": "xyz",
        },
        "analysis": [
            {
                "_target_": "pykmclib.OnTheFlyMSD",
                "history_steps": 10,
                "n_bins": 10,
                "t_max": 5.0,
                "track_type": "B",
            }
        ],
        "quiet": True,
    }

    json_file = tmp_path / "diffusion.json"
    json_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_direct = tmp_path / "json_direct"
    res = pykmclib("-c", str(json_file), "-o", str(out_direct), cwd=tmp_path)
    assert res.returncode == 0, res.stderr
    assert (out_direct / "traj_11.xyz").read_text(encoding="utf-8").strip()
    assert (out_direct / "analysis_0_OnTheFlyMSD.txt").is_file()

    # Also resolve JSON inside --config-dir/model/
    conf_model = tmp_path / "conf" / "model"
    conf_model.mkdir(parents=True)
    (conf_model / "diff_json.json").write_text(
        json.dumps(payload), encoding="utf-8"
    )
    out_dir = tmp_path / "json_dir"
    res_dir = pykmclib(
        "--config-dir",
        str(tmp_path / "conf"),
        "model=diff_json",
        "control.seed=22",
        "-o",
        str(out_dir),
        cwd=tmp_path,
    )
    assert res_dir.returncode == 0, res_dir.stderr
    assert (out_dir / "traj_22.xyz").is_file()


def test_interpolation_validation_and_format_errors(tmp_path):
    # Circular interpolation
    circ = tmp_path / "circ.yaml"
    circ.write_text("a: ${b}\nb: ${a}\nmodel: {}\n", encoding="utf-8")
    with pytest.raises(Error, match="Circular"):
        load_config(circ)

    # Unresolved reference
    unresolved = tmp_path / "unresolved.yaml"
    unresolved.write_text("x: ${does_not_exist}\nmodel: {}\n", encoding="utf-8")
    with pytest.raises(Error, match="does_not_exist"):
        load_config(unresolved)

    # Ambiguous stem across formats in the same directory
    conf_model = tmp_path / "conf" / "model"
    conf_model.mkdir(parents=True)
    (conf_model / "dup.yaml").write_text("model: {}\n", encoding="utf-8")
    (conf_model / "dup.toml").write_text("[model]\n", encoding="utf-8")
    with pytest.raises(Error, match="Ambiguous"):
        load_config(model="dup", config_dir=tmp_path / "conf")

    # Unsupported extension
    bad = tmp_path / "bad.ini"
    bad.write_text("[model]\n", encoding="utf-8")
    with pytest.raises(Error, match="Unsupported configuration format"):
        load_file(bad)


def test_sweep_splitting_respects_lists_and_quotes():
    assert split_sweep_values("1,2,3") == ["1", "2", "3"]
    assert split_sweep_values("[1,0,0],[0,1,0]") == ["[1,0,0]", "[0,1,0]"]
    assert split_sweep_values('"a,b","c,d"') == ['"a,b"', '"c,d"']
    expanded = expand_sweep(["a=1,2", "b=[1,2],[3,4]"])
    assert expanded == [
        ["a=1", "b=[1,2]"],
        ["a=1", "b=[3,4]"],
        ["a=2", "b=[1,2]"],
        ["a=2", "b=[3,4]"],
    ]


def test_print_config_outputs_resolved_yaml_without_running(tmp_path):
    result = pykmclib(
        "--print-config",
        "model=diffusion1d",
        "control.seed=77",
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert "seed: 77" in result.stdout
    assert "pykmclib.OnTheFlyMSD" in result.stdout
    assert run_directories(tmp_path) == []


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
    assert len(msd_lines) > 50


def test_module_entrypoint_python_m_pykmclib_cli(tmp_path):
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "pykmclib.cli",
            "model=diffusion1d",
            "control.number_of_steps=20",
            "control.dump_interval=20",
            "control.seed=1",
            "quiet=true",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
    assert len(run_directories(tmp_path)) == 1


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
        "quiet=true",
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert len(run_directories(tmp_path)) == 2

    # Verify hydra.sweep.dir backward-compatible alias
    sweep_dir = tmp_path / "custom_sweep"
    res_alias = pykmclib(
        "-m",
        "model=diffusion1d",
        "control.number_of_steps=20",
        "control.dump_interval=20",
        "control.seed=3,4",
        "quiet=true",
        f"hydra.sweep.dir={sweep_dir.as_posix()}",
        cwd=tmp_path,
    )
    assert res_alias.returncode == 0, res_alias.stderr
    assert (sweep_dir / "0" / ".pykmclib" / "config.yaml").is_file()
    assert (sweep_dir / "1" / ".pykmclib" / "config.yaml").is_file()


def test_a_model_is_required(tmp_path):
    result = pykmclib(cwd=tmp_path)
    assert result.returncode != 0
    assert "model" in result.stderr


@pytest.mark.parametrize("flag", ["-V", "--version"])
def test_version_flag(flag, tmp_path):
    from pykmclib import __version__

    result = pykmclib(flag, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == f"pykmclib {__version__}"
    assert run_directories(tmp_path) == []


def test_toml_and_cli_dump_time_interval_clears_default_dump_interval(tmp_path):
    """TOML configs and CLI overrides using dump_time_interval work cleanly."""
    toml_file = tmp_path / "equidistant.toml"
    toml_file.write_text(
        """\
quiet = true

[model.configuration]
_target_ = "pykmclib.KMCConfiguration"
possible_types = ["A", "B"]

[model.configuration.lattice]
_target_ = "pykmclib.KMCLattice"
repetitions = [4, 1, 1]
periodic = [true, false, false]

[model.configuration.lattice.unit_cell]
_target_ = "pykmclib.KMCUnitCell"
cell_vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
basis_points = [[0.0, 0.0, 0.0]]

[model.configuration.types]
_target_ = "pykmclib.cli.site_types"
default = "A"
count = 4

[model.interactions]
_target_ = "pykmclib.KMCInteractions"
implicit_wildcards = true

[[model.interactions.processes]]
_target_ = "pykmclib.KMCProcess.site_reaction"
before = "A"
after = "B"
rate_constant = 1.0

[[model.interactions.processes]]
_target_ = "pykmclib.KMCProcess.site_reaction"
before = "B"
after = "A"
rate_constant = 1.0

[control]
number_of_steps = 30
dump_time_interval = 1.0
seed = 7

[trajectory]
filename = "eq.xyz"
type = "xyz"
""",
        encoding="utf-8",
    )
    out_toml = tmp_path / "out_toml"
    res = pykmclib("-c", str(toml_file), "-o", str(out_toml), cwd=tmp_path)
    assert res.returncode == 0, res.stderr
    assert (out_toml / "eq.xyz").read_text(encoding="utf-8").strip()

    # Overriding packaged diffusion1d with control.dump_time_interval clears
    # the model's dump_interval automatically.
    out_cli = tmp_path / "out_cli"
    res_cli = pykmclib(
        "model=diffusion1d",
        "control.number_of_steps=50",
        "control.dump_time_interval=1.0",
        "control.seed=5",
        "quiet=true",
        "-o",
        str(out_cli),
        cwd=tmp_path,
    )
    assert res_cli.returncode == 0, res_cli.stderr
    assert (out_cli / "traj.xyz").read_text(encoding="utf-8").strip()

    # Explicitly specifying BOTH dump_interval and dump_time_interval still fails.
    res_conflict = pykmclib(
        "model=diffusion1d",
        "control.number_of_steps=20",
        "control.dump_interval=10",
        "control.dump_time_interval=1.0",
        "quiet=true",
        "-o",
        str(tmp_path / "out_conflict"),
        cwd=tmp_path,
    )
    assert res_conflict.returncode != 0
    assert "can not both be used" in res_conflict.stderr


def test_cli_validates_malformed_sections(tmp_path):
    base = load_config(model="diffusion1d")
    bad_analysis = dict(base, analysis={"_target_": "pykmclib.OnTheFlyMSD"})
    with pytest.raises(Error, match="analysis"):
        run(bad_analysis, tmp_path / "bad_a")
    bad_breakers = dict(
        base, breakers={"_target_": "pykmclib.TimeLimitBreaker"}
    )
    with pytest.raises(Error, match="breakers"):
        run(bad_breakers, tmp_path / "bad_b")
    bad_model = dict(
        base, model={"interactions": base["model"]["interactions"]}
    )
    with pytest.raises(Error, match="configuration"):
        run(bad_model, tmp_path / "bad_m")
