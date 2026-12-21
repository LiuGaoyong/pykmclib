"""Tests for the typed subclass layers in ``core``, ``analysis``, ``plugins``, and ``io``."""

from __future__ import annotations

import contextlib
import io
import math

import numpy as np
import pytest

import pykmclib.core
from pykmclib import (
    Composition,
    Error,
    EventCounter,
    KMCAnalysisPlugin,
    KMCBaseProcess,
    KMCBreakerPlugin,
    KMCBucketProcess,
    KMCConfiguration,
    KMCConfigurationFromScript,
    KMCControlParameters,
    KMCInteractions,
    KMCInteractionsFromScript,
    KMCLattice,
    KMCLatticeModel,
    KMCLatticeModelFromScript,
    KMCLocalConfiguration,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    OnTheFlyMSD,
    ProcessStatistics,
    TimeAveragedComposition,
    TimeLimitBreaker,
    TimeStepDistribution,
    configure_rate_calculator,
    simulation_time,
    suppress_output,
)
from pykmclib._core.Analysis.Composition import (
    Composition as _CoreComposition,
)
from pykmclib._core.Analysis.OnTheFlyMSD import (
    OnTheFlyMSD as _CoreOnTheFlyMSD,
)
from pykmclib._core.Analysis.ProcessStatistics import (
    ProcessStatistics as _CoreProcessStatistics,
)
from pykmclib._core.Analysis.TimeStepDistribution import (
    TimeStepDistribution as _CoreTimeStepDistribution,
)
from pykmclib._core.CoreComponents.KMCBaseProcess import (
    KMCBaseProcess as _CoreKMCBaseProcess,
)
from pykmclib._core.CoreComponents.KMCBucketProcess import (
    KMCBucketProcess as _CoreKMCBucketProcess,
)
from pykmclib._core.CoreComponents.KMCConfiguration import (
    KMCConfiguration as _CoreKMCConfiguration,
)
from pykmclib._core.CoreComponents.KMCControlParameters import (
    KMCControlParameters as _CoreKMCControlParameters,
)
from pykmclib._core.CoreComponents.KMCInteractions import (
    KMCInteractions as _CoreKMCInteractions,
)
from pykmclib._core.CoreComponents.KMCLattice import (
    KMCLattice as _CoreKMCLattice,
)
from pykmclib._core.CoreComponents.KMCLatticeModel import (
    KMCLatticeModel as _CoreKMCLatticeModel,
)
from pykmclib._core.CoreComponents.KMCLocalConfiguration import (
    KMCLocalConfiguration as _CoreKMCLocalConfiguration,
)
from pykmclib._core.CoreComponents.KMCProcess import (
    KMCProcess as _CoreKMCProcess,
)
from pykmclib._core.CoreComponents.KMCUnitCell import (
    KMCUnitCell as _CoreKMCUnitCell,
)
from pykmclib._core.Exceptions.Error import Error as _CoreError
from pykmclib._core.PluginInterfaces.KMCAnalysisPlugin import (
    KMCAnalysisPlugin as _CoreKMCAnalysisPlugin,
)
from pykmclib._core.PluginInterfaces.KMCBreakerPlugin import (
    KMCBreakerPlugin as _CoreKMCBreakerPlugin,
)
from pykmclib._core.PluginInterfaces.KMCRateCalculatorPlugin import (
    KMCRateCalculatorPlugin as _CoreKMCRateCalculatorPlugin,
)

SUBCLASS_PAIRS = [
    (KMCUnitCell, _CoreKMCUnitCell),
    (KMCLattice, _CoreKMCLattice),
    (KMCLocalConfiguration, _CoreKMCLocalConfiguration),
    (KMCConfiguration, _CoreKMCConfiguration),
    (KMCBaseProcess, _CoreKMCBaseProcess),
    (KMCProcess, _CoreKMCProcess),
    (KMCBucketProcess, _CoreKMCBucketProcess),
    (KMCInteractions, _CoreKMCInteractions),
    (KMCControlParameters, _CoreKMCControlParameters),
    (KMCLatticeModel, _CoreKMCLatticeModel),
    (KMCRateCalculatorPlugin, _CoreKMCRateCalculatorPlugin),
    (KMCAnalysisPlugin, _CoreKMCAnalysisPlugin),
    (KMCBreakerPlugin, _CoreKMCBreakerPlugin),
    (OnTheFlyMSD, _CoreOnTheFlyMSD),
    (Composition, _CoreComposition),
    (ProcessStatistics, _CoreProcessStatistics),
    (TimeStepDistribution, _CoreTimeStepDistribution),
]


@pytest.mark.parametrize(("core_cls", "upstream_cls"), SUBCLASS_PAIRS)
def test_every_core_class_subclasses_upstream(core_cls, upstream_cls):
    assert issubclass(core_cls, upstream_cls)
    assert core_cls is not upstream_cls


def test_error_identity_matches_upstream():
    assert Error is _CoreError
    assert pykmclib.core.Error is _CoreError


def test_unit_cell_and_lattice_ergonomics():
    cell = KMCUnitCell(
        cell_vectors=[[2, 0, 0], [0, 3, 0], [0, 0, 4]],
        basis_points=[[0, 0, 0]],
    )
    assert cell.n_basis == 1
    assert cell.volume == pytest.approx(24.0)
    assert cell.cell_vectors.shape == (3, 3)
    assert cell.basis_points.shape == (1, 3)
    assert "KMCUnitCell" in repr(cell)

    lattice = KMCLattice(
        unit_cell=cell, repetitions=(3, 4, 1), periodic=(True, True, False)
    )
    assert len(lattice) == lattice.n_sites == 12
    assert lattice.shape == (3, 4, 1, 1)
    assert lattice.unit_cell is cell
    assert lattice.global_index(1, 2, 0, 0) == 6
    assert "KMCLattice" in repr(lattice)

    with pytest.raises(Error):
        KMCUnitCell(
            cell_vectors=[[True, 0, 0], [0, 1, 0], [0, 0, 1]],
            basis_points=[[0, 0, 0]],
        )


def test_configuration_from_uniform_ndarray_and_type_indices():
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(2, 2, 1), periodic=(True, True, False)
    )
    cfg = KMCConfiguration.from_uniform(
        lattice=lattice,
        default_type="A",
        overrides={1: "B"},
        possible_types=["A", "B"],
    )
    assert len(cfg) == cfg.n_sites == 4
    assert cfg.species == ("A", "B")
    assert cfg.type_counts() == {"A": 3, "B": 1}
    assert cfg.coverages() == {
        "A": pytest.approx(0.75),
        "B": pytest.approx(0.25),
    }
    assert cfg.types() == ["A", "B", "A", "A"]
    assert cfg.type_names()[cfg.species_index("A")] == "A"
    assert cfg.type_names()[cfg.species_index("B")] == "B"

    idx = cfg.type_indices()
    assert idx.dtype == np.int32
    assert idx.tolist() == [
        cfg.species_index("A"),
        cfg.species_index("B"),
        cfg.species_index("A"),
        cfg.species_index("A"),
    ]
    assert cfg.type_indices(reshape=True).shape == (2, 2, 1, 1)
    assert cfg.types_grid().shape == (2, 2, 1, 1)
    assert cfg.types_grid()[0, 1, 0, 0] == "B"
    assert "KMCConfiguration" in repr(cfg)

    # Accepts 2D NumPy string arrays directly (both Unicode 'U' and bytes 'S').
    grid_input = np.array([["A", "B"], ["A", "A"]])
    cfg_np = KMCConfiguration(
        lattice=lattice, types=grid_input, possible_types=("A", "B")
    )
    assert cfg_np.types() == ["A", "B", "A", "A"]

    bytes_input = np.array([[b"A", b"B"], [b"A", b"A"]], dtype="S1")
    cfg_bytes = KMCConfiguration(
        lattice=lattice, types=bytes_input, possible_types=("A", "B")
    )
    assert cfg_bytes.types() == ["A", "B", "A", "A"]

    with pytest.raises(KeyError):
        cfg.species_index("UNKNOWN")
    with pytest.raises(KeyError):
        cfg.species_index("*")
    with pytest.raises(ValueError, match="outside the range"):
        KMCConfiguration.from_uniform(lattice, "A", overrides={9: "B"})

    local = KMCLocalConfiguration(
        coordinates=[[0, 0, 0], [1, 0, 0]], types=["A", "B"], center=0
    )
    assert len(local) == 2
    assert "KMCLocalConfiguration" in repr(local)

    # Bucket configurations reject single-occupancy array queries cleanly.
    bucket_cfg = KMCConfiguration(
        lattice=lattice,
        types=[[(2, "A")], [(1, "A")], [(1, "B")], [(2, "B")]],
        possible_types=["A", "B"],
    )
    assert len(bucket_cfg.types()) == 4
    with pytest.raises(ValueError, match="single-occupancy"):
        bucket_cfg.type_indices()
    with pytest.raises(ValueError, match="single-occupancy"):
        bucket_cfg.types_grid()

    # Guard against upstream C++ segfault on empty bucket entries.
    empty_bucket_cfg = KMCConfiguration(
        lattice=lattice,
        types=[[(2, "A")], [(1, "A")], [(0, "A")], [(1, "B")]],
        possible_types=["A", "B"],
    )
    with pytest.raises(ValueError, match="at least one species"):
        empty_bucket_cfg.types()


def test_process_factories_and_bucket_process():
    hop = KMCProcess.hop([1, 0, 0], "A", "V", rate_constant=2)
    assert hop.elementsBefore() == ["A", "V"]
    assert hop.elementsAfter() == ["V", "A"]
    assert hop.rateConstant() == pytest.approx(2.0)
    assert hop.moveVectors() == [(0, [1.0, 0.0, 0.0]), (1, [-1.0, 0.0, 0.0])]

    hop_untracked = KMCProcess.hop([0, 1, 0], "A", "V", track_move=False)
    assert hop_untracked.elementsBefore() == ["A", "V"]

    site_rxn = KMCProcess.site_reaction("E", "CO", rate_constant=3)
    assert site_rxn.elementsBefore() == ["E"]
    assert site_rxn.elementsAfter() == ["CO"]
    assert site_rxn.rateConstant() == pytest.approx(3.0)

    pair_rxn = KMCProcess.pair_reaction(
        [1, 0, 0], ("CO", "O"), ("E", "E"), rate_constant=5
    )
    assert pair_rxn.elementsBefore() == ["CO", "O"]
    assert pair_rxn.elementsAfter() == ["E", "E"]

    with pytest.raises(ValueError, match="non-zero"):
        KMCProcess.hop([0, 0, 0], "A", "V")
    with pytest.raises(ValueError, match="3-element"):
        KMCProcess.hop([1, 0], "A", "V")
    with pytest.raises(TypeError, match="real numbers"):
        KMCProcess.hop([True, 0, 0], "A", "V")  # type: ignore[list-item]
    with pytest.raises(ValueError, match="2-element"):
        KMCProcess.pair_reaction([1, 0, 0], ["A"], ["B"])

    bproc = KMCBucketProcess(
        coordinates=[[0, 0, 0], [1, 0, 0]],
        minimum_match=[[(1, "A")], [(0, "A")]],
        update=[[(-1, "A")], [(1, "A")]],
        basis_sites=[0],
        rate_constant=2,
    )
    assert "KMCBucketProcess" in repr(bproc)
    assert bproc.rateConstant() == pytest.approx(2.0)


def test_process_interactions_control_and_model(tmp_path, capsys):
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(4, 4, 1), periodic=(True, True, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "E", possible_types=["E", "A"])
    processes = [
        KMCProcess.site_reaction("E", "A", rate_constant=1),
        KMCProcess.site_reaction("A", "E", rate_constant=4),
    ]
    assert "KMCProcess" in repr(processes[0])

    seen_ndarray: list[bool] = []

    class ScaleCalc(KMCRateCalculatorPlugin):
        factor = 1.0

        def rate(
            self,
            coords,
            types_before,
            types_after,
            rate_constant,
            process_number,
            global_coordinate,
        ):
            seen_ndarray.append(
                isinstance(coords, np.ndarray) and coords.ndim == 2
            )
            return rate_constant * self.factor

    configured = ScaleCalc.configured(factor=2.0)
    interactions = KMCInteractions(
        processes=processes, implicit_wildcards=True, rate_calculator=configured
    )
    assert len(interactions) == 2
    assert "KMCInteractions" in repr(interactions)

    interactions2 = KMCInteractions(processes=processes)
    interactions2.setRateCalculator(ScaleCalc, factor=3.0)

    with pytest.raises(Error):
        interactions2.setRateCalculator(KMCRateCalculatorPlugin)
    with pytest.raises(Error):
        interactions2.setRateCalculator("IsingTestCalculator", factor=2.0)
    with pytest.raises(TypeError):
        configure_rate_calculator(object, factor=1.0)  # type: ignore[arg-type]

    params = KMCControlParameters(
        number_of_steps=50,
        dump_time_interval=1,
        analysis_interval=1,
        seed=42,
    )
    assert params.number_of_steps == 50
    assert params.dump_time_interval == 1.0
    assert params.analysis_interval == 1
    assert params.seed() == 42
    assert params.rng_seed == 42
    assert params.time_seed is False

    model = KMCLatticeModel(configuration=cfg, interactions=interactions)
    assert model.simulation_time == 0.0
    assert model.steps_executed == 0
    assert simulation_time(model) == 0.0
    assert model.available_sites == 16
    assert model.total_rate == pytest.approx(32.0)
    assert model.configuration is cfg
    assert model.interactions is interactions

    # Interactive step() advances simulation_time and steps_executed.
    t_after_step = model.step(5)
    assert t_after_step > 0.0
    assert model.steps_executed == 5
    assert model.step(0) == t_after_step
    with pytest.raises(TypeError):
        model.step(True)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        model.step(-1)

    # Shorthand run(steps=..., seed=...) works without KMCControlParameters.
    traj = tmp_path / "nested" / "traj.xyz"
    model.run(
        steps=100,
        dump_interval=50,
        seed=7,
        trajectory_filename=traj,
        trajectory_type="xyz",
        analysis=[],
        breakers=[],
        quiet=True,
    )
    assert capsys.readouterr().out == ""
    assert model.steps_executed == 105
    assert model.simulation_time > t_after_step
    assert simulation_time(model) == model.simulation_time
    assert traj.read_text(encoding="utf-8").strip()
    assert seen_ndarray and all(seen_ndarray)

    # Passing both control_parameters and shorthand kwargs raises Error.
    with pytest.raises(Error):
        model.run(params, steps=10, quiet=True)

    # Equidistant dump_time_interval path works and tracks steps_executed.
    traj_eq = tmp_path / "equidistant.py"
    model.run(params, trajectory_filename=traj_eq, quiet=True)
    assert model.steps_executed == 155
    assert traj_eq.read_text(encoding="utf-8").strip()


def test_cpp_batched_run_matches_upstream_core_bit_for_bit():
    def build_diffusion(core_only: bool):
        u = _CoreKMCUnitCell if core_only else KMCUnitCell
        la = _CoreKMCLattice if core_only else KMCLattice
        cf = _CoreKMCConfiguration if core_only else KMCConfiguration
        pr = _CoreKMCProcess if core_only else KMCProcess
        it = _CoreKMCInteractions if core_only else KMCInteractions
        mo = _CoreKMCLatticeModel if core_only else KMCLatticeModel

        cell = u(
            cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            basis_points=[[0.0, 0.0, 0.0]],
        )
        lat = la(
            unit_cell=cell,
            repetitions=(20, 1, 1),
            periodic=(True, False, False),
        )
        types = ["V"] * 20
        types[10] = "A"
        cfg = cf(lattice=lat, types=types, possible_types=["A", "V"])
        procs = [
            pr(
                coordinates=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                elements_before=["A", "V"],
                elements_after=["V", "A"],
                move_vectors=[(0, [1.0, 0.0, 0.0]), (1, [-1.0, 0.0, 0.0])],
                basis_sites=[0],
                rate_constant=1.2,
            ),
            pr(
                coordinates=[[0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
                elements_before=["A", "V"],
                elements_after=["V", "A"],
                move_vectors=[(0, [-1.0, 0.0, 0.0]), (1, [1.0, 0.0, 0.0])],
                basis_sites=[0],
                rate_constant=0.8,
            ),
        ]
        inter = it(processes=procs, implicit_wildcards=True)
        return mo(configuration=cfg, interactions=inter), cfg

    m_ref, c_ref = build_diffusion(core_only=True)
    msd_ref = _CoreOnTheFlyMSD(
        history_steps=30, n_bins=25, t_max=15.0, track_type="A"
    )
    ctrl_ref = _CoreKMCControlParameters(
        number_of_steps=2_000,
        dump_interval=500,
        analysis_interval=1,
        seed=31415,
    )
    with contextlib.redirect_stdout(io.StringIO()):
        m_ref.run(ctrl_ref, analysis=[msd_ref])

    m_new, c_new = build_diffusion(core_only=False)
    assert isinstance(m_new, KMCLatticeModel)
    assert isinstance(c_new, KMCConfiguration)
    msd_new = OnTheFlyMSD(
        history_steps=30, n_bins=25, t_max=15.0, track_type="A"
    )
    ctrl_new = KMCControlParameters(
        number_of_steps=2_000,
        dump_interval=500,
        analysis_interval=1,
        seed=31415,
    )
    m_new.run(ctrl_new, analysis=[msd_new], quiet=True)

    assert m_new.simulation_time == simulation_time(m_ref)
    assert c_new.types() == c_ref.types()
    assert np.array_equal(msd_new.results(), msd_ref.results())
    assert np.array_equal(msd_new.stdDev(), msd_ref.stdDev())
    assert m_new.steps_executed == 2_000


def test_time_averaged_composition_event_counter_and_time_limit_breaker():
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(10, 10, 1), periodic=(True, True, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "E", possible_types=["E", "A"])
    interactions = KMCInteractions(
        processes=[
            KMCProcess.site_reaction("E", "A", rate_constant=0.25),
            KMCProcess.site_reaction("A", "E", rate_constant=1.0),
        ]
    )
    model = KMCLatticeModel(configuration=cfg, interactions=interactions)

    comp = TimeAveragedComposition(time_interval=5.0)
    counter = EventCounter([0], skip_steps=2000)
    breaker = TimeLimitBreaker(max_time=120.0, interval=10)

    model.run(
        steps=200_000,
        dump_interval=200_000,
        analysis_interval=1,
        seed=11,
        analysis=[comp, counter],
        breakers=[breaker],
        quiet=True,
    )

    assert breaker.triggered is True
    assert breaker.stop_time is not None
    assert breaker.stop_time >= 120.0
    assert breaker.stop_step == model.steps_executed
    assert comp.n_blocks >= 20
    mean_cov = comp.mean_coverages(skip_blocks=1)
    sems = comp.std_errors(skip_blocks=1)
    assert mean_cov["A"] == pytest.approx(0.20, abs=0.015)
    assert mean_cov["E"] + mean_cov["A"] == pytest.approx(1.0)
    assert sems["A"] > 0.0
    assert len(comp.block_coverages("A")) == comp.n_blocks
    assert len(comp.times()) == comp.n_blocks

    # Skipping all or more blocks than recorded must raise rather than falling
    # back to the single last instantaneous snapshot.
    with pytest.raises(ValueError, match="skip_blocks"):
        comp.mean_counts(skip_blocks=comp.n_blocks)
    with pytest.raises(ValueError, match="skip_blocks"):
        comp.mean_coverages(skip_blocks=comp.n_blocks + 5)

    assert counter.count > 0
    assert counter.per_process == {0: counter.count}
    assert counter.tof() == pytest.approx(0.20, abs=0.02)

    buf_comp = io.StringIO()
    comp.printResults(buf_comp)
    assert "time" in buf_comp.getvalue()

    buf_cnt = io.StringIO()
    counter.printResults(buf_cnt)
    assert "tof" in buf_cnt.getvalue()


def test_io_script_loaders_accept_path_objects(tmp_path):
    cfg_file = tmp_path / "cfg.py"
    cfg_file.write_text(
        """\
from pykmclib import KMCConfiguration, KMCLattice, KMCUnitCell
cell = KMCUnitCell([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [[0.0, 0.0, 0.0]])
lat = KMCLattice(cell, (2, 1, 1), (True, False, False))
configuration = KMCConfiguration(lat, ["A", "B"], ["A", "B"])
""",
        encoding="utf-8",
    )
    inter_file = tmp_path / "inter.py"
    inter_file.write_text(
        """\
from pykmclib import KMCInteractions, KMCProcess
interactions = KMCInteractions([
    KMCProcess.site_reaction("A", "B", rate_constant=1.0),
])
""",
        encoding="utf-8",
    )
    model_file = tmp_path / "model.py"
    model_file.write_text(
        cfg_file.read_text(encoding="utf-8")
        + inter_file.read_text(encoding="utf-8")
        + "from pykmclib import KMCLatticeModel\n"
        + "model = KMCLatticeModel(configuration, interactions)\n",
        encoding="utf-8",
    )

    loaded_cfg = KMCConfigurationFromScript(cfg_file)
    loaded_inter = KMCInteractionsFromScript(inter_file)
    loaded_model = KMCLatticeModelFromScript(model_file)
    assert len(loaded_cfg.sites()) == 2
    assert len(loaded_inter) == 1
    assert loaded_model.simulation_time == 0.0


def test_plugin_input_validation_and_suppress_output(capsys):
    with pytest.raises(Error):
        TimeAveragedComposition(time_interval=0.0)
    with pytest.raises(Error):
        TimeAveragedComposition(time_interval=True)  # type: ignore[arg-type]
    with pytest.raises(Error, match="setup"):
        TimeAveragedComposition().registerStep(1, 0.1, None)
    with pytest.raises(Error):
        EventCounter([])
    with pytest.raises(Error):
        EventCounter([-1])
    with pytest.raises(Error):
        TimeLimitBreaker(0.0)
    with pytest.raises(Error):
        TimeLimitBreaker(1.0, interval=0)

    with suppress_output():
        print("hidden")
    assert capsys.readouterr().out == ""

    msd = OnTheFlyMSD(history_steps=10, n_bins=5, t_max=10, track_type="A")
    assert "OnTheFlyMSD" in repr(msd)
    assert math.isfinite(float(len(Composition(time_interval=2).data())))
    assert "ProcessStatistics" in repr(ProcessStatistics([0], time_interval=2))
    assert "TimeStepDistribution" in repr(TimeStepDistribution(binsize=1))


def test_invalid_breaker_interval_and_cpp_binding_guards():
    from pykmclib.core.backend import Backend

    class ZeroIntervalBreaker(KMCBreakerPlugin):
        def interval(self) -> int:
            return 0

        def evaluate(self, step, time, configuration) -> bool:
            return False

    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(2, 1, 1), periodic=(True, False, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "A", possible_types=["A", "B"])
    inter = KMCInteractions([KMCProcess.site_reaction("A", "B")])
    model = KMCLatticeModel(cfg, inter)
    with pytest.raises(Error, match="positive integer"):
        model.run(
            steps=5,
            dump_interval=5,
            breakers=[ZeroIntervalBreaker()],
            quiet=True,
        )

    # C++ binding validation guards prevent segfaults/OOM on invalid inputs.
    with pytest.raises(ValueError, match="non-negative"):
        Backend.TypeBucket(-1)
    with pytest.raises(ValueError, match="invalid RNG"):
        Backend.setRngType(999)
    with pytest.raises(ValueError, match="n_basis"):
        Backend.LatticeMap(0, [2, 2, 1], [True, True, False])
    with pytest.raises(ValueError, match="repetitions"):
        Backend.LatticeMap(1, [2, 2], [True, True, False])
    with pytest.raises(ValueError, match="repetitions"):
        Backend.LatticeMap(1, [2, 0, 1], [True, True, False])
    with pytest.raises(ValueError, match="periodic"):
        Backend.LatticeMap(1, [2, 2, 1], [True, True])
    with pytest.raises(ValueError, match="exactly 3"):
        Backend.Configuration([[0.0, 0.0]], [["A"]], {"A": 0})
    with pytest.raises(ValueError, match="non-negative"):
        Backend.Configuration([[0.0, 0.0, 0.0]], [["A"]], {"A": -1})
    with pytest.raises(ValueError, match="not present in possible_types"):
        Backend.Configuration([[0.0, 0.0, 0.0]], [["MISSING"]], {"A": 0})
    with pytest.raises(ValueError, match="not present in possible_types"):
        Backend.Configuration(
            np.zeros((1, 3), dtype=np.float64), ["MISSING"], {"A": 0}
        )
