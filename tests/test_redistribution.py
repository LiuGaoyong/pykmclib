"""Unit and invariant tests for native C++ post-step RandomRedistribution."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from pykmclib import (
    Error,
    EventCounter,
    KMCAnalysisPlugin,
    KMCBucketProcess,
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    OnTheFlyMSD,
    RandomRedistribution,
    TimeAveragedComposition,
)
from pykmclib.cli import run as cli_run


def _square_lattice(
    size: int = 8,
    *,
    periodic: tuple[bool, bool, bool] = (True, True, False),
    n_basis: int = 1,
) -> KMCLattice:
    basis = [[0.0, 0.0, 0.0]]
    if n_basis == 2:
        basis.append([0.5, 0.5, 0.0])
    return KMCLattice(
        unit_cell=KMCUnitCell(
            cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            basis_points=basis,
        ),
        repetitions=(size, size, 1),
        periodic=periodic,
    )


def _pair_interactions(
    *,
    implicit_wildcards: bool = True,
    rate_calculator: type[KMCRateCalculatorPlugin] | None = None,
) -> KMCInteractions:
    disps = (
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
    )
    procs: list[KMCProcess] = [
        KMCProcess.site_reaction("E", "A", rate_constant=1.5),
        KMCProcess.site_reaction("A", "E", rate_constant=0.8),
        KMCProcess.site_reaction("E", "B", rate_constant=1.2),
        KMCProcess.site_reaction("B", "E", rate_constant=0.6),
    ]
    for d in disps:
        procs.append(
            KMCProcess.pair_reaction(
                d, ["A", "B"], ["E", "E"], rate_constant=2.5
            )
        )
        procs.append(
            KMCProcess.pair_reaction(
                d, ["A", "E"], ["E", "A"], rate_constant=0.4
            )
        )
    inter = KMCInteractions(
        processes=procs, implicit_wildcards=implicit_wildcards
    )
    if rate_calculator is not None:
        inter.setRateCalculator(rate_calculator=rate_calculator)
    return inter


def _assert_matches_fresh_model(
    model: KMCLatticeModel,
    config: KMCConfiguration,
    interactions_factory: Any,
) -> None:
    """Compare incremental C++ matching tables against a brand-new upstream model."""
    fresh_cfg = KMCConfiguration(
        lattice=config.lattice(),
        types=list(config.types()),
        possible_types=[sp for sp in config.possibleTypes() if sp != "*"],
    )
    fresh_model = KMCLatticeModel(fresh_cfg, interactions_factory())
    live_inter = model._backend().interactions()
    fresh_inter = fresh_model._backend().interactions()

    assert live_inter.totalAvailableSites() == fresh_inter.totalAvailableSites()
    assert live_inter.totalRate() == pytest.approx(
        fresh_inter.totalRate(), rel=1e-12, abs=1e-12
    )
    live_procs = live_inter.processes()
    fresh_procs = fresh_inter.processes()
    assert len(live_procs) == len(fresh_procs)
    for lp, fp in zip(live_procs, fresh_procs, strict=True):
        assert set(lp.sites()) == set(fp.sites())
        assert lp.totalRate() == pytest.approx(
            fp.totalRate(), rel=1e-12, abs=1e-12
        )


def test_random_redistribution_validation() -> None:
    r_auto_sites = RandomRedistribution(fraction=0.1, interval=5)
    assert r_auto_sites.resolved_mode == "sites"
    r_auto_ads = RandomRedistribution(
        fraction=0.05, interval=1, empty_species="E"
    )
    assert r_auto_ads.resolved_mode == "adsorbates"
    assert r_auto_ads.empty_species == ("E",)

    with pytest.raises(ValueError, match="fraction"):
        RandomRedistribution(fraction=0.0)
    with pytest.raises(ValueError, match="fraction"):
        RandomRedistribution(fraction=1.1)
    with pytest.raises(TypeError, match="fraction"):
        RandomRedistribution(fraction=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="interval"):
        RandomRedistribution(interval=0)
    with pytest.raises(TypeError, match="interval"):
        RandomRedistribution(interval=False)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="empty_species"):
        RandomRedistribution(mode="adsorbates")
    with pytest.raises(ValueError, match="empty_species"):
        RandomRedistribution(mode="adsorbates_to_vacancies")
    with pytest.raises(ValueError, match="wildcard"):
        RandomRedistribution(empty_species="*")
    with pytest.raises(ValueError, match="mode"):
        RandomRedistribution(mode="invalid")  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "mode", ["sites", "adsorbates", "adsorbates_to_vacancies"]
)
@pytest.mark.parametrize(
    "periodic", [(True, True, False), (False, False, False)]
)
def test_incremental_rematch_exact_equivalence(
    mode: str,
    periodic: tuple[bool, bool, bool],
) -> None:
    """After KMC steps and C++ redistribution, match lists match a fresh model."""
    lat = _square_lattice(size=8, periodic=periodic)
    rng = np.random.default_rng(123)
    types = rng.choice(["E", "A", "B"], size=64, p=[0.4, 0.35, 0.25]).tolist()
    cfg = KMCConfiguration(
        lattice=lat, types=types, possible_types=["E", "A", "B"]
    )
    redist = RandomRedistribution(
        fraction=0.25,
        interval=1,
        mode=mode,  # type: ignore[arg-type]
        empty_species="E" if mode != "sites" else None,
        seed=77,
    )
    model = KMCLatticeModel(cfg, _pair_interactions(), redistribution=redist)
    model.run(steps=40, seed=42, quiet=True)
    _assert_matches_fresh_model(model, cfg, _pair_interactions)


def test_custom_rate_calculator_rematch_equivalence() -> None:
    """Incremental redistribution works cleanly with KMCRateCalculatorPlugin."""

    class NeighborBoost(KMCRateCalculatorPlugin):
        def rate(
            self,
            coords: Any,
            types_before: Any,
            types_after: Any,
            rate_constant: float,
            process_number: int,
            global_coordinate: Any,
        ) -> float:
            n_a = sum(1 for t in types_before[1:] if t == "A")
            return rate_constant * (1.0 + 0.25 * n_a)

        def cutoff(self):
            return 1.2

    lat = _square_lattice(size=6)
    rng = np.random.default_rng(7)
    types = rng.choice(["E", "A", "B"], size=36, p=[0.5, 0.25, 0.25]).tolist()
    cfg = KMCConfiguration(
        lattice=lat, types=types, possible_types=["E", "A", "B"]
    )
    redist = RandomRedistribution(
        fraction=0.3,
        interval=2,
        mode="adsorbates",
        empty_species="E",
        seed=99,
    )
    factory = lambda: _pair_interactions(rate_calculator=NeighborBoost)
    model = KMCLatticeModel(cfg, factory(), redistribution=redist)
    model.run(steps=30, seed=11, quiet=True)
    _assert_matches_fresh_model(model, cfg, factory)


def test_multibasis_conservation_and_basis_filter() -> None:
    """Redistribution never mixes species across distinct basis sublattices."""
    lat = _square_lattice(size=6, n_basis=2)
    types: list[str] = []
    for i in range(36):
        types.append("A" if i % 3 == 0 else "E0")
        types.append("B" if i % 4 == 0 else "E1")
    cfg = KMCConfiguration(
        lattice=lat,
        types=types,
        possible_types=["E0", "E1", "A", "B"],
    )
    procs = [
        KMCProcess.site_reaction("E0", "A", basis_sites=[0], rate_constant=1.0),
        KMCProcess.site_reaction("A", "E0", basis_sites=[0], rate_constant=1.0),
        KMCProcess.site_reaction("E1", "B", basis_sites=[1], rate_constant=1.0),
        KMCProcess.site_reaction("B", "E1", basis_sites=[1], rate_constant=1.0),
    ]
    model = KMCLatticeModel(cfg, KMCInteractions(processes=procs))

    b0_before = Counter(cfg.types()[0::2])
    b1_before = Counter(cfg.types()[1::2])
    b1_snapshot = list(cfg.types()[1::2])

    # Only redistribute basis 0.
    moved = model.redistribute(
        fraction=1.0,
        mode="adsorbates",
        empty_species="E0",
        basis_sites=[0],
        seed=5,
    )
    assert moved > 0
    assert Counter(cfg.types()[0::2]) == b0_before
    assert Counter(cfg.types()[1::2]) == b1_before
    assert list(cfg.types()[1::2]) == b1_snapshot

    # Redistribute both basis sites independently.
    model.redistribute(fraction=1.0, mode="sites", seed=6)
    assert Counter(cfg.types()[0::2]) == b0_before
    assert Counter(cfg.types()[1::2]) == b1_before
    assert set(cfg.types()[0::2]).issubset({"E0", "A"})
    assert set(cfg.types()[1::2]).issubset({"E1", "B"})


def test_species_filter_pins_spectators() -> None:
    """Unlisted species stay pinned when `species` filter is provided."""
    lat = _square_lattice(size=6)
    types = ["C"] * 6 + ["A"] * 10 + ["E"] * 20
    cfg = KMCConfiguration(
        lattice=lat, types=types, possible_types=["E", "A", "C"]
    )
    procs = [
        KMCProcess.site_reaction("E", "A", rate_constant=1.0),
        KMCProcess.site_reaction("A", "E", rate_constant=1.0),
    ]
    model = KMCLatticeModel(cfg, KMCInteractions(processes=procs))
    c_positions = [i for i, sp in enumerate(cfg.types()) if sp == "C"]

    moved = model.redistribute(
        fraction=1.0,
        mode="adsorbates",
        empty_species="E",
        species=["A"],
        seed=12,
    )
    assert moved > 0
    assert [i for i, sp in enumerate(cfg.types()) if sp == "C"] == c_positions
    assert Counter(cfg.types()) == Counter(types)


def test_bucket_configuration_redistribution() -> None:
    """Multi-occupancy bucket configurations redistribute cleanly and rematch."""
    lat = _square_lattice(size=5)
    types: list[list[tuple[int, str]]] = [
        [(2, "A")] if i < 6 else [(1, "A"), (1, "B")] if i < 12 else [(1, "E")]
        for i in range(25)
    ]
    cfg = KMCConfiguration(
        lattice=lat, types=types, possible_types=["E", "A", "B"]
    )
    procs = [
        KMCBucketProcess(
            coordinates=[[0.0, 0.0, 0.0]],
            minimum_match=[[(1, "A")]],
            update=[[(-1, "A"), (1, "B")]],
            basis_sites=[0],
            rate_constant=1.0,
        ),
        KMCBucketProcess(
            coordinates=[[0.0, 0.0, 0.0]],
            minimum_match=[[(1, "B")]],
            update=[[(-1, "B"), (1, "A")]],
            basis_sites=[0],
            rate_constant=1.0,
        ),
    ]
    model = KMCLatticeModel(cfg, KMCInteractions(processes=procs))
    counts_before = list(cfg._backend().particlesPerType())
    moved = model.redistribute(
        fraction=0.5, mode="adsorbates", empty_species="E", seed=33
    )
    assert moved > 0
    assert list(cfg._backend().particlesPerType()) == counts_before

    # Verify fresh rematching equivalence.
    fresh_cfg = KMCConfiguration(
        lattice=lat,
        types=[
            [(c, sp) for sp, c in Counter(site).items()]
            for site in cfg._backend().elements()
        ],
        possible_types=["E", "A", "B"],
    )
    fresh_model = KMCLatticeModel(fresh_cfg, KMCInteractions(processes=procs))
    assert model.total_rate == pytest.approx(fresh_model.total_rate, rel=1e-12)


def test_latest_event_preserved_and_fused_matches_python() -> None:
    """Fused C++ composition/event tracking matches non-fused Python plugins."""

    class PyRecorder(KMCAnalysisPlugin):
        def __init__(self) -> None:
            self.procs: list[int] = []
            self.times: list[float] = []

        def setup(self, step, time, configuration):
            pass

        def registerStep(self, step, time, configuration):
            self.procs.append(int(configuration.latestEventProcess()))
            self.times.append(float(time))

        def finalize(self):
            pass

    def _run_pair(with_py_plugin: bool) -> tuple[Any, Any, Any, list[str]]:
        lat = _square_lattice(size=6)
        types = ["A"] * 10 + ["B"] * 10 + ["E"] * 16
        cfg = KMCConfiguration(
            lattice=lat, types=types, possible_types=["E", "A", "B"]
        )
        redist = RandomRedistribution(
            fraction=0.2,
            interval=1,
            mode="adsorbates",
            empty_species="E",
            seed=2026,
        )
        comp = TimeAveragedComposition(time_interval=0.5)
        counter = EventCounter(list(range(12)), skip_steps=10)
        plugins: list[Any] = [comp, counter]
        rec = PyRecorder()
        if with_py_plugin:
            plugins.append(rec)
        model = KMCLatticeModel(
            cfg, _pair_interactions(), redistribution=redist
        )
        model.run(
            KMCControlParameters(
                number_of_steps=120,
                dump_interval=60,
                analysis_interval=1,
                seed=55,
            ),
            analysis=plugins,
            quiet=True,
        )
        return comp, counter, rec, list(cfg.types())

    comp_f, cnt_f, _, types_f = _run_pair(False)
    comp_p, cnt_p, rec_p, types_p = _run_pair(True)

    assert types_f == types_p
    assert cnt_f.per_process == cnt_p.per_process
    assert cnt_f.count == cnt_p.count
    assert comp_f.mean_coverages() == pytest.approx(
        comp_p.mean_coverages(), rel=1e-12, abs=1e-12
    )
    # Every recorded latestEventProcess after redistribution matches EventCounter.
    assert Counter(rec_p.procs[10:]) == {
        k: v for k, v in cnt_f.per_process.items() if v > 0
    }


def test_unbiased_stochastic_rounding_dilute_limit() -> None:
    """With 1 occupied site and fraction=0.05, mean move probability is ~0.05."""
    lat = _square_lattice(size=5)
    types = ["A"] + ["E"] * 24
    cfg = KMCConfiguration(lattice=lat, types=types, possible_types=["E", "A"])
    procs = [KMCProcess.site_reaction("A", "E", rate_constant=1.0)]
    model = KMCLatticeModel(cfg, KMCInteractions(processes=procs))
    model._ensure_redistribution_backend().seedRedistribution(12345)

    n_trials = 2000
    moved_trials = 0
    for _ in range(n_trials):
        n_changed = model.redistribute(
            fraction=0.05, mode="adsorbates_to_vacancies", empty_species="E"
        )
        if n_changed > 0:
            assert n_changed == 2
            moved_trials += 1
    rate = moved_trials / n_trials
    assert 0.03 <= rate <= 0.07


def test_upgrade_after_step_and_msd_conflict() -> None:
    """An already-initialized model upgrades cleanly; OnTheFlyMSD is rejected."""
    lat = _square_lattice(size=6)
    types = ["A"] * 12 + ["B"] * 6 + ["E"] * 18
    cfg = KMCConfiguration(
        lattice=lat, types=types, possible_types=["E", "A", "B"]
    )
    model = KMCLatticeModel(cfg, _pair_interactions())

    # Initialize plain upstream LatticeModel first.
    t1 = model.step(10)
    assert t1 > 0.0
    assert model.available_sites > 0

    # Now call redistribute() and run(..., redistribution=...) including
    # dump_time_interval stepping.
    moved = model.redistribute(
        fraction=0.5, mode="adsorbates", empty_species="E", seed=9
    )
    assert moved >= 0
    model.run(
        steps=20,
        seed=9,
        dump_time_interval=0.05,
        redistribution=RandomRedistribution(
            fraction=0.2, interval=2, mode="adsorbates", empty_species="E"
        ),
        quiet=True,
    )
    assert model.simulation_time > t1
    _assert_matches_fresh_model(model, cfg, _pair_interactions)

    # OnTheFlyMSD + RandomRedistribution must raise Error.
    msd = OnTheFlyMSD(history_steps=5, n_bins=5, t_max=1.0, track_type="A")
    with pytest.raises(Error, match="OnTheFlyMSD"):
        model.run(
            steps=5,
            seed=9,
            analysis=[msd],
            redistribution=RandomRedistribution(fraction=0.1, interval=1),
            quiet=True,
        )


def test_cli_redistribution_config(tmp_path: Path) -> None:
    """pykmclib.cli.run instantiates and applies model.redistribution."""
    cfg_dict = {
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
                    "repetitions": [5, 5, 1],
                    "periodic": [True, True, False],
                },
                "types": ["A"] * 10 + ["E"] * 15,
                "possible_types": ["E", "A"],
            },
            "interactions": {
                "_target_": "pykmclib.KMCInteractions",
                "processes": [
                    {
                        "_target_": "pykmclib.KMCProcess.site_reaction",
                        "before": "E",
                        "after": "A",
                        "rate_constant": 1.0,
                    },
                    {
                        "_target_": "pykmclib.KMCProcess.site_reaction",
                        "before": "A",
                        "after": "E",
                        "rate_constant": 1.0,
                    },
                ],
            },
            "redistribution": {
                "_target_": "pykmclib.RandomRedistribution",
                "fraction": 0.2,
                "interval": 2,
                "mode": "adsorbates",
                "empty_species": "E",
                "seed": 7,
            },
        },
        "control": {
            "number_of_steps": 50,
            "dump_interval": 50,
            "analysis_interval": 1,
            "seed": 7,
            "_target_": "pykmclib.KMCControlParameters",
        },
        "quiet": True,
    }
    model = cli_run(cfg_dict, tmp_path)
    assert model.redistribution is not None
    assert model.redistribution.resolved_mode == "adsorbates"
    assert model.steps_executed == 50
