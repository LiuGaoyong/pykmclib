"""Tests for the typed subclass layer in ``pykmclib.core``."""

from __future__ import annotations

import io
import math

import numpy as np
import pytest

import pykmclib
from pykmclib import (
    Composition,
    Error,
    EventCounter,
    KMCAnalysisPlugin,
    KMCBaseProcess,
    KMCBreakerPlugin,
    KMCBucketProcess,
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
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
    # Integer inputs are coerced safely to float.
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


def test_configuration_from_uniform_and_counts():
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(4, 1, 1), periodic=(True, False, False)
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
    assert "KMCConfiguration" in repr(cfg)

    with pytest.raises(ValueError, match="outside the range"):
        KMCConfiguration.from_uniform(lattice, "A", overrides={9: "B"})


def test_process_interactions_control_and_model(tmp_path, capsys):
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(4, 4, 1), periodic=(True, True, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "E", possible_types=["E", "A"])
    processes = [
        KMCProcess([[0, 0, 0]], ["E"], ["A"], basis_sites=[0], rate_constant=1),
        KMCProcess([[0, 0, 0]], ["A"], ["E"], basis_sites=[0], rate_constant=4),
    ]
    assert "KMCProcess" in repr(processes[0])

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
            return rate_constant * self.factor

    configured = ScaleCalc.configured(factor=2.0)
    interactions = KMCInteractions(
        processes=processes, implicit_wildcards=True, rate_calculator=configured
    )
    assert len(interactions) == 2
    assert "KMCInteractions" in repr(interactions)

    # Also supports passing **params directly to setRateCalculator.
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
    assert simulation_time(model) == 0.0
    assert model.configuration is cfg
    assert model.interactions is interactions

    traj = tmp_path / "nested" / "traj.xyz"
    model.run(
        KMCControlParameters(number_of_steps=100, dump_interval=50, seed=7),
        trajectory_filename=traj,
        trajectory_type="xyz",
        analysis=[],
        breakers=[],
        quiet=True,
    )
    assert capsys.readouterr().out == ""
    assert model.simulation_time > 0.0
    assert simulation_time(model) == model.simulation_time
    assert traj.read_text(encoding="utf-8").strip()


def test_time_averaged_composition_event_counter_and_time_limit_breaker():
    # Langmuir adsorption/desorption with K = k_ads / k_des = 0.25 -> exact theta = 0.20.
    cell = KMCUnitCell(cell_vectors=np.eye(3), basis_points=[[0, 0, 0]])
    lattice = KMCLattice(
        unit_cell=cell, repetitions=(10, 10, 1), periodic=(True, True, False)
    )
    cfg = KMCConfiguration.from_uniform(lattice, "E", possible_types=["E", "A"])
    interactions = KMCInteractions(
        processes=[
            KMCProcess(
                [[0, 0, 0]], ["E"], ["A"], basis_sites=[0], rate_constant=0.25
            ),
            KMCProcess(
                [[0, 0, 0]], ["A"], ["E"], basis_sites=[0], rate_constant=1.0
            ),
        ]
    )
    model = KMCLatticeModel(configuration=cfg, interactions=interactions)

    comp = TimeAveragedComposition(time_interval=5.0)
    counter = EventCounter([0], skip_steps=2000)
    breaker = TimeLimitBreaker(max_time=120.0, interval=10)

    model.run(
        KMCControlParameters(
            number_of_steps=200_000,
            dump_interval=200_000,
            analysis_interval=1,
            seed=11,
        ),
        analysis=[comp, counter],
        breakers=[breaker],
        quiet=True,
    )

    assert breaker.triggered is True
    assert breaker.stop_time is not None
    assert breaker.stop_time >= 120.0
    assert comp.n_blocks >= 20
    mean_cov = comp.mean_coverages(skip_blocks=1)
    sems = comp.std_errors(skip_blocks=1)
    assert mean_cov["A"] == pytest.approx(0.20, abs=0.015)
    assert mean_cov["E"] + mean_cov["A"] == pytest.approx(1.0)
    assert sems["A"] > 0.0
    assert len(comp.block_coverages("A")) == comp.n_blocks
    assert len(comp.times()) == comp.n_blocks

    # Adsorption TOF in equilibrium = k_ads * theta_E = 0.25 * 0.80 = 0.20.
    assert counter.count > 0
    assert counter.per_process == {0: counter.count}
    assert counter.tof() == pytest.approx(0.20, abs=0.02)

    buf_comp = io.StringIO()
    comp.printResults(buf_comp)
    assert "time" in buf_comp.getvalue()

    buf_cnt = io.StringIO()
    counter.printResults(buf_cnt)
    assert "tof" in buf_cnt.getvalue()


def test_plugin_input_validation_and_suppress_output(capsys):
    with pytest.raises(Error):
        TimeAveragedComposition(time_interval=0.0)
    with pytest.raises(Error):
        TimeAveragedComposition(time_interval=True)  # type: ignore[arg-type]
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
