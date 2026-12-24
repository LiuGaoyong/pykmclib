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
    with pytest.raises(Error, match="integers"):
        KMCConfiguration.from_uniform(lattice, "A", overrides={1.5: "B"})  # type: ignore[dict-item]
    with pytest.raises(Error, match="integers"):
        KMCConfiguration.from_uniform(lattice, "A", overrides={True: "B"})

    # Coordinate tuple overrides (i, j, k) and (i, j, k, b) work cleanly.
    cfg_coord = KMCConfiguration.from_uniform(
        lattice, "A", overrides={(1, 0, 0): "B"}, possible_types=["A", "B"]
    )
    assert cfg_coord.types_grid()[1, 0, 0, 0] == "B"
    assert cfg_coord.type_counts() == {"A": 3, "B": 1}
    with pytest.raises(ValueError, match="outside lattice shape"):
        KMCConfiguration.from_uniform(lattice, "A", overrides={(5, 0, 0): "B"})
    with pytest.raises(ValueError, match="3-tuples"):
        KMCConfiguration.from_uniform(lattice, "A", overrides={(0, 0): "B"})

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

    # List-of-lists and NumPy move_vectors (e.g. from YAML/TOML/JSON) coerce cleanly.
    hop_list_mv = KMCProcess(
        coordinates=[[0, 0, 0], [1, 0, 0]],
        elements_before=["A", "V"],
        elements_after=["V", "A"],
        move_vectors=[[0, [1, 0, 0]], [1, np.array([-1, 0, 0])]],
        basis_sites=[0],
        rate_constant=2,
    )
    assert hop_list_mv.moveVectors() == [
        (0, [1.0, 0.0, 0.0]),
        (1, [-1.0, 0.0, 0.0]),
    ]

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
        TimeAveragedComposition(time_interval=float("nan"))
    with pytest.raises(Error):
        TimeAveragedComposition(time_interval=float("inf"))
    with pytest.raises(Error):
        TimeAveragedComposition(time_interval=True)  # type: ignore[arg-type]
    with pytest.raises(Error, match="setup"):
        TimeAveragedComposition().registerStep(1, 0.1, None)
    with pytest.raises(Error):
        EventCounter([])
    with pytest.raises(Error):
        EventCounter("0")  # type: ignore[arg-type]
    with pytest.raises(Error):
        EventCounter([-1])
    with pytest.raises(Error):
        EventCounter([0], block_steps=0)
    with pytest.raises(ValueError, match="positive"):
        EventCounter([0]).tof(n_sites=-1)
    with pytest.raises(Error):
        TimeLimitBreaker(0.0)
    with pytest.raises(Error):
        TimeLimitBreaker(float("nan"))
    with pytest.raises(Error):
        TimeLimitBreaker(float("inf"))
    with pytest.raises(Error):
        TimeLimitBreaker(1.0, interval=0)

    with suppress_output():
        print("hidden")
    assert capsys.readouterr().out == ""

    msd = OnTheFlyMSD(history_steps=10, n_bins=5, t_max=10, track_type="A")
    assert "OnTheFlyMSD" in repr(msd)
    assert "TimeAveragedComposition" in repr(TimeAveragedComposition(2.0))
    assert "EventCounter" in repr(EventCounter([0]))
    assert "TimeLimitBreaker" in repr(TimeLimitBreaker(5.0))
    assert math.isfinite(float(len(Composition(time_interval=2).data())))
    assert "ProcessStatistics" in repr(ProcessStatistics([0], time_interval=2))
    assert "TimeStepDistribution" in repr(TimeStepDistribution(binsize=1))


def test_fused_composition_and_event_counter_match_python_reference_bit_for_bit():
    """C++-fused TimeAveragedComposition + EventCounter match Python registerStep exactly."""

    class _PyComp(TimeAveragedComposition):
        def registerStep(self, step, time, configuration):
            super().registerStep(step, time, configuration)

    class _PyEvents(EventCounter):
        def registerStep(self, step, time, configuration):
            super().registerStep(step, time, configuration)

    def make_model():
        cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
        lattice = KMCLattice(
            unit_cell=cell, repetitions=(6, 6, 1), periodic=(True, True, False)
        )
        cfg = KMCConfiguration.from_uniform(
            lattice, "E", possible_types=["E", "A"]
        )
        inter = KMCInteractions(
            [
                KMCProcess.site_reaction("E", "A", rate_constant=1.5),
                KMCProcess.site_reaction("A", "E", rate_constant=1.0),
            ]
        )
        return KMCLatticeModel(cfg, inter)

    comp_fused = TimeAveragedComposition(time_interval=2.0)
    ev_fused = EventCounter([0], skip_steps=500, block_steps=500)
    m_fused = make_model()
    m_fused.run(
        steps=5_000,
        dump_interval=5_000,
        analysis_interval=1,
        seed=99,
        analysis=[comp_fused, ev_fused],
        quiet=True,
    )

    comp_py = _PyComp(time_interval=2.0)
    ev_py = _PyEvents([0], skip_steps=500, block_steps=500)
    m_py = make_model()
    m_py.run(
        steps=5_000,
        dump_interval=5_000,
        analysis_interval=1,
        seed=99,
        analysis=[comp_py, ev_py],
        quiet=True,
    )

    assert m_fused.simulation_time == m_py.simulation_time
    assert comp_fused.n_blocks == comp_py.n_blocks >= 5
    assert np.allclose(
        comp_fused.block_coverages("A"),
        comp_py.block_coverages("A"),
        rtol=1e-13,
        atol=1e-15,
    )
    assert comp_fused.mean_coverages() == pytest.approx(
        comp_py.mean_coverages(), rel=1e-13, abs=1e-15
    )
    assert comp_fused.mean_coverages(skip_blocks=1) == pytest.approx(
        comp_py.mean_coverages(skip_blocks=1), rel=1e-13, abs=1e-15
    )
    assert comp_fused.std_errors(skip_blocks=1) == pytest.approx(
        comp_py.std_errors(skip_blocks=1), rel=1e-13, abs=1e-15
    )
    assert ev_fused.count == ev_py.count
    assert ev_fused.per_process == ev_py.per_process
    assert ev_fused.tof() == pytest.approx(ev_py.tof(), rel=1e-14)
    assert ev_fused.tof_error() == pytest.approx(ev_py.tof_error(), rel=1e-14)
    assert ev_fused.tof_error() > 0.0


def test_breaker_setup_reuse_and_event_counter_interval_guard():
    """Breaker setup() runs before loop, TimeLimitBreaker resets, EventCounter rejects interval>1."""
    setup_calls: list[tuple[int, float]] = []

    class RecordingBreaker(KMCBreakerPlugin):
        def setup(self, step, time, configuration):
            setup_calls.append((int(step), float(time)))

        def evaluate(self, step, time, configuration):
            return False

        def interval(self):
            return 5

    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(4, 1, 1), periodic=(True, False, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "A", possible_types=["A", "B"])
    inter = KMCInteractions(
        [
            KMCProcess.site_reaction("A", "B", rate_constant=1.0),
            KMCProcess.site_reaction("B", "A", rate_constant=1.0),
        ]
    )
    model = KMCLatticeModel(cfg, inter)

    tlb = TimeLimitBreaker(max_time=1.0, interval=1)
    model.run(
        steps=1_000,
        dump_interval=1_000,
        seed=5,
        breakers=[RecordingBreaker(), tlb],
        quiet=True,
    )
    assert setup_calls == [(0, 0.0)]
    assert tlb.triggered is True

    # Reusing TimeLimitBreaker on a fresh model resets triggered state via setup().
    cfg2 = KMCConfiguration.from_uniform(
        lattice, "A", possible_types=["A", "B"]
    )
    model2 = KMCLatticeModel(cfg2, inter)
    model2.run(steps=1, dump_interval=1, seed=5, breakers=[tlb], quiet=True)
    # After 1 step with total_rate=4.0, t ~ 0.25 < 1.0 unless very unlucky;
    # at minimum verify setup() ran and state matches the second run's clock.
    assert tlb.triggered is (model2.simulation_time >= 1.0)

    # EventCounter rejects analysis_interval > 1 rather than silently undercounting.
    with pytest.raises(Error, match="analysis_interval=1"):
        model.run(
            steps=10,
            dump_interval=10,
            analysis_interval=2,
            seed=5,
            analysis=[EventCounter([0])],
            quiet=True,
        )


def test_zero_total_rate_raises_instead_of_hanging():
    """All-zero custom rates must raise Error instead of looping forever in propagateTime."""

    class ZeroRate(KMCRateCalculatorPlugin):
        def rate(
            self,
            coords,
            types_before,
            types_after,
            rate_constant,
            process_number,
            global_coordinate,
        ):
            return 0.0

    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(3, 1, 1), periodic=(True, False, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "A", possible_types=["A", "B"])
    inter = KMCInteractions(
        [KMCProcess.site_reaction("A", "B", rate_constant=1.0)],
        rate_calculator=ZeroRate,
    )
    model = KMCLatticeModel(cfg, inter)
    assert model.available_sites == 3
    assert model.total_rate == 0.0
    with pytest.raises(Error, match="Total transition rate is zero"):
        model.run(steps=5, dump_interval=5, seed=1, quiet=True)
    with pytest.raises(Error, match="Total transition rate is zero"):
        model.step(1)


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

    # runStepsFused validates every argument and spec tuple defensively.
    cpp_model = model._backend()
    timer = Backend.SimulationTimer()
    with pytest.raises(ValueError, match="must not be None"):
        cpp_model.runStepsFused(
            1,
            timer,
            0,
            [None],  # type: ignore[arg-type]
            [],
            [],
        )
    with pytest.raises(ValueError, match="8-tuple"):
        cpp_model.runStepsFused(1, timer, 0, [], [(1.0,)], [])
    with pytest.raises(ValueError, match="finite and positive"):
        cpp_model.runStepsFused(
            1,
            timer,
            0,
            [],
            [
                (
                    0.0,
                    0.0,
                    [0, 0, 0],
                    0.0,
                    0.0,
                    [0.0, 0.0, 0.0],
                    0.0,
                    [0.0, 0.0, 0.0],
                )
            ],
            [],
        )
    with pytest.raises(ValueError, match="typeNames"):
        cpp_model.runStepsFused(
            1,
            timer,
            0,
            [],
            [(1.0, 0.0, [0], 0.0, 0.0, [0.0], 0.0, [0.0])],
            [],
        )
    with pytest.raises(ValueError, match="10-tuple"):
        cpp_model.runStepsFused(1, timer, 0, [], [], [(0,)])
    with pytest.raises(ValueError, match="equal length"):
        cpp_model.runStepsFused(
            1,
            timer,
            0,
            [],
            [],
            [(0, 0, 0.0, 0.0, 0, [0, 1], [0], 0.0, 0, 0)],
        )

    # Non-finite numeric parameters are rejected cleanly with Error.
    with pytest.raises(Error, match="finite"):
        KMCControlParameters(dump_time_interval=float("nan"))
    with pytest.raises(Error, match="finite"):
        KMCControlParameters(dump_time_interval=float("inf"))
    with pytest.raises(Error, match="finite"):
        KMCProcess.site_reaction("A", "B", rate_constant=float("nan"))
    with pytest.raises(Error, match="finite"):
        KMCProcess.site_reaction("A", "B", rate_constant=float("inf"))
    with pytest.raises(Error, match="finite"):
        OnTheFlyMSD(
            history_steps=5, n_bins=5, t_max=float("inf"), track_type="A"
        )
    with pytest.raises(Error, match="finite"):
        Composition(time_interval=float("inf"))
    with pytest.raises(Error, match="finite"):
        ProcessStatistics([0], time_interval=float("nan"))
    with pytest.raises(Error, match="finite"):
        TimeStepDistribution(binsize=float("inf"))
    with pytest.raises(Error, match="finite"):
        KMCUnitCell(
            cell_vectors=[
                [float("nan"), 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            basis_points=[[0.0, 0.0, 0.0]],
        )
    with pytest.raises(ValueError, match="start_step"):
        cpp_model.runStepsFused(1, timer, -1, [], [], [])
    with pytest.raises(Error, match="setup"):
        EventCounter([0]).registerStep(1, 0.1, cfg)

    # KMCLattice.global_index validates types and bounds.
    with pytest.raises(ValueError, match="outside lattice shape"):
        lattice.global_index(-1, 0, 0)
    with pytest.raises(ValueError, match="outside lattice shape"):
        lattice.global_index(2, 0, 0)
    with pytest.raises(ValueError, match="outside lattice shape"):
        lattice.global_index(0, 0, 0, b=1)
    with pytest.raises(TypeError, match="integers"):
        lattice.global_index(True, 0, 0)  # type: ignore[arg-type]

    # KMCConfiguration accepts object-dtype NumPy arrays of strings.
    obj_grid = np.full((2, 1, 1), "A", dtype=object)
    obj_cfg = KMCConfiguration(
        lattice=lattice, types=obj_grid, possible_types=["A", "B"]
    )
    assert obj_cfg.types() == ["A", "A"]

    # TimeAveragedComposition prints partial block on short runs and rejects bool skip_blocks.
    short_comp = TimeAveragedComposition(time_interval=1e6)
    short_model = KMCLatticeModel(
        KMCConfiguration.from_uniform(lattice, "A", possible_types=["A", "B"]),
        KMCInteractions(
            [
                KMCProcess.site_reaction("A", "B", rate_constant=1.0),
                KMCProcess.site_reaction("B", "A", rate_constant=1.0),
            ]
        ),
    )
    short_model.run(
        steps=5, dump_interval=5, seed=1, analysis=[short_comp], quiet=True
    )
    assert short_comp.n_blocks == 0
    buf = io.StringIO()
    short_comp.printResults(buf)
    assert len(buf.getvalue().strip().splitlines()) == 2
    with pytest.raises(TypeError, match="skip_blocks"):
        short_comp.mean_counts(skip_blocks=True)  # type: ignore[arg-type]

    # Instance-level monkey-patched registerStep disables C++ fusion cleanly.
    seen_steps: list[int] = []
    patched_comp = TimeAveragedComposition(time_interval=1.0)
    orig_reg = patched_comp.registerStep

    def _wrapped(step, t, configuration):
        seen_steps.append(int(step))
        orig_reg(step, t, configuration)

    patched_comp.registerStep = _wrapped  # type: ignore[method-assign]
    short_model.run(
        steps=4, dump_interval=4, seed=2, analysis=[patched_comp], quiet=True
    )
    assert seen_steps == [1, 2, 3, 4]


def test_continued_run_dump_time_interval_advances_from_t0(tmp_path):
    """Continued runs with dump_time_interval sample at t0 + k * dt, not 0 + k * dt."""
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(4, 1, 1), periodic=(True, False, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "A", possible_types=["A", "B"])
    inter = KMCInteractions(
        [
            KMCProcess.site_reaction("A", "B", rate_constant=1.0),
            KMCProcess.site_reaction("B", "A", rate_constant=1.0),
        ]
    )
    model = KMCLatticeModel(cfg, inter)
    model.run(steps=40, dump_interval=40, seed=11, quiet=True)
    t0 = model.simulation_time
    assert t0 > 1.0

    traj = tmp_path / "cont.xyz"
    model.run(
        steps=40,
        dump_time_interval=1.0,
        seed=12,
        trajectory_filename=traj,
        trajectory_type="xyz",
        quiet=True,
    )
    lines = traj.read_text(encoding="utf-8").splitlines()
    times = [
        float(line.strip().split()[1])
        for line in lines
        if line.strip().startswith("TIME ")
    ]
    assert len(times) >= 3
    # Before the t0-offset fix, last_time reset to 1.0 on the first dump so
    # every remaining step dumped immediately (~40 frames instead of ~10).
    assert len(times) <= 15
    assert times[0] == pytest.approx(t0, rel=1e-9)
    assert t0 < times[1] <= t0 + 1.0
    assert all(times[i + 1] > times[i] for i in range(len(times) - 1))


def test_reusing_interactions_across_models_isolates_matching_and_rates():
    """Sharing one KMCInteractions across models must isolate C++ process state."""
    from pykmclib._core.CoreComponents.KMCInteractions import (
        KMCInteractions as CoreKMCInteractions,
    )

    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(6, 1, 1), periodic=(True, False, False)
    )

    # Multi-site hops with implicit wildcards mutate match lists on init;
    # sharing one KMCInteractions across two models and a redistribution upgrade
    # must never corrupt either model's process site tables.
    processes = [
        KMCProcess.hop([1, 0, 0], "A", "V", rate_constant=2.0),
        KMCProcess.hop([-1, 0, 0], "A", "V", rate_constant=2.0),
    ]
    shared_inter = KMCInteractions(processes, implicit_wildcards=True)

    cfg1 = KMCConfiguration.from_uniform(
        lattice, "V", overrides={0: "A", 2: "A"}, possible_types=["A", "V"]
    )
    cfg2 = KMCConfiguration.from_uniform(
        lattice, "V", overrides={4: "A"}, possible_types=["A", "V"]
    )
    m1 = KMCLatticeModel(cfg1, shared_inter)
    m2 = KMCLatticeModel(cfg2, shared_inter)

    # Interleaved stepping across both models must match fresh independent runs.
    ref_cfg1 = KMCConfiguration.from_uniform(
        lattice, "V", overrides={0: "A", 2: "A"}, possible_types=["A", "V"]
    )
    ref_cfg2 = KMCConfiguration.from_uniform(
        lattice, "V", overrides={4: "A"}, possible_types=["A", "V"]
    )
    ref1 = KMCLatticeModel(
        ref_cfg1, KMCInteractions(processes, implicit_wildcards=True)
    )
    ref2 = KMCLatticeModel(
        ref_cfg2, KMCInteractions(processes, implicit_wildcards=True)
    )

    m1.run(steps=20, dump_interval=20, seed=101, quiet=True)
    m2.run(steps=15, dump_interval=15, seed=202, quiet=True)
    m1.run(steps=20, dump_interval=20, seed=303, quiet=True)
    m2.run(steps=15, dump_interval=15, seed=404, quiet=True)

    ref1.run(steps=20, dump_interval=20, seed=101, quiet=True)
    ref1.run(steps=20, dump_interval=20, seed=303, quiet=True)
    ref2.run(steps=15, dump_interval=15, seed=202, quiet=True)
    ref2.run(steps=15, dump_interval=15, seed=404, quiet=True)

    assert m1.configuration.types() == ref1.configuration.types()
    assert m2.configuration.types() == ref2.configuration.types()
    assert m1.available_sites == ref1.available_sites
    assert m2.available_sites == ref2.available_sites
    assert m1.total_rate == pytest.approx(ref1.total_rate)
    assert m2.total_rate == pytest.approx(ref2.total_rate)

    # Upgrading m1 to RedistributingLatticeModel must not corrupt m2 or m1's
    # wildcard-expanded match lists.
    m1.redistribute(fraction=0.5, mode="adsorbates", empty_species="V", seed=7)
    m1.step(10)
    m2.step(10)
    assert m1.configuration.type_counts()["A"] == 2
    assert m2.configuration.type_counts()["A"] == 1

    # Custom rate calculator instances must also stay bound to each model's
    # own configuration when reusing one KMCInteractions instance.
    seen_configs: list[int] = []

    class ConfigTrackingRate(KMCRateCalculatorPlugin):
        def __init__(self, configuration):
            super().__init__(configuration)
            seen_configs.append(id(configuration))

        def rate(
            self,
            coords,
            types_before,
            types_after,
            rate_constant,
            process_number,
            global_coordinate,
        ):
            return rate_constant

    rc_inter = KMCInteractions(
        [
            KMCProcess.site_reaction("A", "B", rate_constant=1.0),
            KMCProcess.site_reaction("B", "A", rate_constant=1.0),
        ],
        rate_calculator=ConfigTrackingRate,
    )
    rc_cfg1 = KMCConfiguration.from_uniform(
        lattice, "A", possible_types=["A", "B"]
    )
    rc_cfg2 = KMCConfiguration.from_uniform(
        lattice, "B", possible_types=["A", "B"]
    )
    rc_m1 = KMCLatticeModel(rc_cfg1, rc_inter)
    rc_m2 = KMCLatticeModel(rc_cfg2, rc_inter)
    rc_m1.step(5)
    rc_m2.step(5)
    rc_m1.step(5)
    assert seen_configs == [id(rc_cfg1), id(rc_cfg2)]

    # Raw upstream _core KMCInteractions passed to KMCLatticeModel is isolated too.
    core_inter = CoreKMCInteractions(
        [
            KMCProcess.site_reaction("A", "B", rate_constant=1.0),
            KMCProcess.site_reaction("B", "A", rate_constant=1.0),
        ]
    )
    c_cfg1 = KMCConfiguration.from_uniform(
        lattice, "A", possible_types=["A", "B"]
    )
    c_cfg2 = KMCConfiguration.from_uniform(
        lattice, "B", possible_types=["A", "B"]
    )
    cm1 = KMCLatticeModel(c_cfg1, core_inter)
    cm2 = KMCLatticeModel(c_cfg2, core_inter)
    cm1.step(5)
    cm2.step(5)
    cm1.step(5)
    assert cm1.available_sites == 6
    assert cm2.available_sites == 6
