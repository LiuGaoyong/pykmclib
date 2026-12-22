"""Unit and multi-process integration tests for pykmclib MPI support."""

from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from pykmclib import (
    Error,
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    MPICommons,
    MPIInfo,
    OnTheFlyMSD,
    disable_mpi,
    enable_mpi,
    mpi_info,
    use_mpi,
)
from pykmclib.core import mpi as mpi_mod
from pykmclib.core.backend import Backend as _Backend


class _MockComm:
    """Minimal duck-typed communicator exercising C++ bridge paths without mpi4py."""

    def __init__(self, rank: int = 0, size: int = 2) -> None:
        self._rank = rank
        self._size = size
        self.barriers = 0
        self.bcasts = 0
        self.allreduces = 0

    def Get_rank(self) -> int:
        return self._rank

    def Get_size(self) -> int:
        return self._size

    def Barrier(self) -> None:
        self.barriers += 1

    def Bcast(self, buf: Any, root: int = 0) -> None:
        del root
        self.bcasts += 1
        # Simulate broadcast from rank 0 by leaving buffer intact.
        _ = len(buf)

    def Allreduce(self, sendbuf: Any, recvbuf: Any, op: Any = None) -> None:
        del op
        self.allreduces += 1
        if len(sendbuf) == 1:
            # Simulates summing equal local chunk lengths across ranks.
            recvbuf[0] = sendbuf[0] * self._size
        else:
            for i in range(len(sendbuf)):
                recvbuf[i] = sendbuf[i]


def _make_diffusion_1d(length: int = 20):
    cell = KMCUnitCell(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(length, 1, 1),
        periodic=(True, False, False),
    )
    cfg = KMCConfiguration.from_uniform(
        lattice, "V", overrides={length // 2: "A"}, possible_types=["A", "V"]
    )
    procs = [
        KMCProcess.hop([1, 0, 0], "A", "V", rate_constant=1.2),
        KMCProcess.hop([-1, 0, 0], "A", "V", rate_constant=0.8),
    ]
    interactions = KMCInteractions(processes=procs, implicit_wildcards=True)
    return cfg, interactions


class _TestIsingRate(KMCRateCalculatorPlugin):
    cached = False

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ) -> float:
        del coords, types_after, process_number, global_coordinate
        s0 = 1 if types_before[0] == "U" else -1
        neighbors = sum(1 if sp == "U" else -1 for sp in types_before[1:])
        return float(rate_constant / (1.0 + np.exp(2.0 * s0 * neighbors / 2.5)))

    def cutoff(self) -> float:
        return 1.1

    def cacheRates(self) -> bool:
        return bool(self.cached)


def _make_ising_2d(size: int = 8, *, cached: bool = False):
    cell = KMCUnitCell(
        cell_vectors=np.eye(3),
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(size, size, 1),
        periodic=(True, True, False),
    )
    cfg = KMCConfiguration.from_uniform(lattice, "U", possible_types=["U", "D"])
    procs = [
        KMCProcess.site_reaction("U", "D", rate_constant=1.0),
        KMCProcess.site_reaction("D", "U", rate_constant=1.0),
    ]
    calc = _TestIsingRate.configured(cached=cached)
    interactions = KMCInteractions(
        processes=procs, implicit_wildcards=True, rate_calculator=calc
    )
    return cfg, interactions


def _is_multiprocess_mpi() -> bool:
    return mpi_info().size > 1


# ---------------------------------------------------------------------------
# Launcher detection & activation policy tests (always run, serial or MPI)
# ---------------------------------------------------------------------------
def test_detect_mpi_launcher_variants():
    assert mpi_mod.detect_mpi_launcher({}) == (None, 1)
    assert mpi_mod.detect_mpi_launcher({"OMPI_COMM_WORLD_SIZE": "1"}) == (
        None,
        1,
    )
    assert mpi_mod.detect_mpi_launcher({"OMPI_COMM_WORLD_SIZE": "4"}) == (
        "openmpi",
        4,
    )
    assert mpi_mod.detect_mpi_launcher({"PMI_SIZE": "2"}) == ("pmi", 2)
    assert mpi_mod.detect_mpi_launcher({"PMIX_SIZE": "4"}) == ("pmix", 4)
    assert mpi_mod.detect_mpi_launcher({"MV2_COMM_WORLD_SIZE": "8"}) == (
        "mvapich",
        8,
    )
    assert mpi_mod.detect_mpi_launcher({"MPI_LOCALNRANKS": "2"}) == (
        "mpi_local",
        2,
    )
    # Slurm sbatch wrapper without step/proc vars must NOT false-trigger.
    assert mpi_mod.detect_mpi_launcher({"SLURM_NTASKS": "4"}) == (None, 1)
    assert mpi_mod.detect_mpi_launcher(
        {"SLURM_NTASKS": "4", "SLURM_PROCID": "0"}
    ) == ("slurm", 4)
    assert mpi_mod.detect_mpi_launcher(
        {"SLURM_STEP_ID": "0", "SLURM_STEP_NUM_TASKS": "2"}
    ) == ("slurm", 2)
    assert mpi_mod.detect_mpi_launcher(
        {"OMPI_COMM_WORLD_SIZE": "not-an-int"}
    ) == (None, 1)


@pytest.mark.skipif(
    _is_multiprocess_mpi() or mpi_info().backend != "bridge",
    reason="Serial bridge unit test",
)
def test_serial_default_and_mock_bridge_lifecycle(monkeypatch):
    info = mpi_info()
    assert isinstance(info, MPIInfo)
    assert info.backend == "bridge"
    assert info.active is False
    assert info.rank == 0
    assert info.size == 1
    assert MPICommons.myRank() == 0
    assert MPICommons.size() == 1
    assert MPICommons.isMaster() is True

    # Invalid communicator object is rejected cleanly.
    with pytest.raises(TypeError, match="MPI communicator"):
        enable_mpi(object())

    # PYKMCLIB_MPI=0 suppresses auto-init even when launcher env is present.
    assert (
        mpi_mod._auto_init_mpi(
            {"PYKMCLIB_MPI": "0", "OMPI_COMM_WORLD_SIZE": "4"}
        ).active
        is False
    )

    with pytest.raises(Error, match="Invalid PYKMCLIB_MPI"):
        mpi_mod._auto_init_mpi({"PYKMCLIB_MPI": "maybe"})

    # Missing mpi4py under PYKMCLIB_MPI=1 raises Error; under auto emits warning.
    def _fail_import():
        raise Error("simulated missing mpi4py")

    monkeypatch.setattr(mpi_mod, "_import_mpi4py", _fail_import)
    with pytest.raises(Error, match="simulated missing mpi4py"):
        mpi_mod._auto_init_mpi({"PYKMCLIB_MPI": "1"})

    with pytest.warns(RuntimeWarning, match="detected MPI launcher 'openmpi'"):
        fallback = mpi_mod._auto_init_mpi({"OMPI_COMM_WORLD_SIZE": "4"})
    assert fallback.active is False
    assert fallback.size == 1

    # Mock communicator exercises C++ rank/size/barrier/bcast/allreduce bridge.
    mock_comm = _MockComm(rank=0, size=2)
    with use_mpi(mock_comm) as active_info:
        assert active_info.active is True
        assert active_info.rank == 0
        assert active_info.size == 2
        assert MPICommons.myRank() == 0
        assert MPICommons.size() == 2
        assert MPICommons.isMaster() is True

        MPICommons.barrier()
        assert mock_comm.barriers == 1

        # time_seed=True triggers distributeToAll -> kmc_mpi_bcast.
        _Backend.seedRandom(True, 7)
        assert mock_comm.bcasts >= 1

        # _bcast_int exercises distributeToAll on the active communicator.
        bcasts_before = mock_comm.bcasts
        assert mpi_mod._bcast_int(123456) == 123456
        assert mock_comm.bcasts == bcasts_before + 1

        # DEVICE RNG must be rejected when MPI size > 1.
        cfg, inter = _make_diffusion_1d(length=10)
        model = KMCLatticeModel(cfg, inter)
        with pytest.raises(Error, match="DEVICE random number generator"):
            model.run(
                KMCControlParameters(
                    number_of_steps=5, dump_interval=5, rng_type="DEVICE"
                ),
                quiet=True,
            )

        # Nested use_mpi with a different rank restores outer mock on exit.
        inner_mock = _MockComm(rank=1, size=2)
        with use_mpi(inner_mock) as inner_info:
            assert inner_info.rank == 1
            assert MPICommons.isMaster() is False
        assert MPICommons.myRank() == 0
        assert MPICommons.isMaster() is True

        # Constructing the backend triggers both MPI_INT (matching) and
        # MPI_DOUBLE (rate) Allreduce calls on even-sized task splits.
        assert mock_comm.allreduces == 0
        cfg2, inter2 = _make_ising_2d(size=4, cached=False)
        model2 = KMCLatticeModel(cfg2, inter2)
        _ = model2._backend()
        assert mock_comm.allreduces >= 4

    # After exiting use_mpi(), bridge reverts to serial.
    after = mpi_info()
    assert after.active is False
    assert after.rank == 0
    assert after.size == 1
    assert disable_mpi().size == 1


@pytest.mark.skipif(
    _is_multiprocess_mpi() or mpi_info().backend != "bridge",
    reason="Serial bridge CLI test",
)
def test_cli_mpi_false_and_non_master_skips_analysis_write(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
):
    from pykmclib.cli import main as cli_main
    from pykmclib.cli import run as cli_run

    cfg: dict[str, Any] = {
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
                "types": ["A", "V", "A", "V", "A", "V"],
                "possible_types": ["A", "V"],
            },
            "interactions": {
                "_target_": "pykmclib.KMCInteractions",
                "processes": [
                    {
                        "_target_": "pykmclib.KMCProcess.site_reaction",
                        "before": "A",
                        "after": "V",
                        "rate_constant": 1.0,
                    },
                    {
                        "_target_": "pykmclib.KMCProcess.site_reaction",
                        "before": "V",
                        "after": "A",
                        "rate_constant": 1.0,
                    },
                ],
                "implicit_wildcards": True,
            },
        },
        "control": {
            "_target_": "pykmclib.KMCControlParameters",
            "number_of_steps": 10,
            "dump_interval": 10,
            "analysis_interval": 1,
            "seed": 3,
        },
        "trajectory": {"filename": None, "type": "lattice"},
        "analysis": [
            {
                "_target_": "pykmclib.TimeAveragedComposition",
                "time_interval": 1.0,
            }
        ],
        "breakers": [],
        "quiet": True,
        "mpi": False,
    }

    # Even inside an active bridge, mpi=False forces serial execution.
    with use_mpi(_MockComm(rank=1, size=2)):
        cli_run(cfg, tmp_path / "serial_override")
        assert (
            tmp_path
            / "serial_override"
            / "analysis_0_TimeAveragedComposition.txt"
        ).is_file()
        assert MPICommons.myRank() == 1

    # With mpi="auto" on non-master rank=1, CLI skips writing analysis file
    # and suppresses --print-config output.
    cfg["mpi"] = "auto"
    with use_mpi(_MockComm(rank=1, size=2)):
        cli_run(cfg, tmp_path / "non_master")
        assert not (
            tmp_path / "non_master" / "analysis_0_TimeAveragedComposition.txt"
        ).exists()
        assert cli_main(["--print-config", "model=diffusion1d"]) == 0
        assert capsys.readouterr().out == ""


# ---------------------------------------------------------------------------
# Real multi-process MPI integration tests (executed under mpiexec / mpirun)
# ---------------------------------------------------------------------------
@pytest.mark.skipif(
    not _is_multiprocess_mpi(),
    reason="Requires running under mpiexec / mpirun with >= 2 ranks",
)
def test_multiprocess_auto_activation_and_bit_for_bit_equivalence():
    MPI = pytest.importorskip("mpi4py.MPI")

    world = MPI.COMM_WORLD
    info = mpi_info()
    assert info.active is True
    assert info.size == world.Get_size() >= 2
    assert info.rank == world.Get_rank()
    assert MPICommons.size() == world.Get_size()
    assert MPICommons.myRank() == world.Get_rank()
    assert MPICommons.isMaster() == (world.Get_rank() == 0)

    # 1. Fixed-rate 1D diffusion + OnTheFlyMSD bit-for-bit identical to serial.
    # Only rank 0 creates the temporary directory so concurrent pytest ranks
    # never contend on pytest's shared tmp_path directory factory.
    cfg_par, inter_par = _make_diffusion_1d(length=20)
    model_par = KMCLatticeModel(cfg_par, inter_par)
    msd_par = OnTheFlyMSD(
        history_steps=20, n_bins=20, t_max=10.0, track_type="A"
    )
    temp_dir = (
        tempfile.TemporaryDirectory(prefix="pykmclib-mpi-")
        if world.Get_rank() == 0
        else None
    )
    try:
        shared_dir = Path(
            world.bcast(temp_dir.name if temp_dir is not None else "", root=0)
        )
        traj_file = shared_dir / "diff_mpi.xyz"
        model_par.run(
            steps=500,
            dump_interval=250,
            analysis_interval=1,
            seed=1234,
            trajectory_filename=traj_file,
            trajectory_type="xyz",
            analysis=[msd_par],
            quiet=True,
        )
        MPICommons.barrier()
        assert traj_file.is_file()
        assert traj_file.read_text(encoding="utf-8").strip()
        MPICommons.barrier()
    finally:
        if temp_dir is not None:
            temp_dir.cleanup()

    # 2. Uncached & cached custom Python rate calculators (cached triggers empty
    #    global_tasks once all local environments are cached).
    cfg_u, inter_u = _make_ising_2d(size=8, cached=False)
    model_u = KMCLatticeModel(cfg_u, inter_u)
    model_u.run(steps=200, dump_interval=200, seed=77, quiet=True)

    cfg_c, inter_c = _make_ising_2d(size=8, cached=True)
    model_c = KMCLatticeModel(cfg_c, inter_c)
    model_c.run(steps=200, dump_interval=200, seed=77, quiet=True)

    # Every rank must have identical state after parallel execution.
    all_times = world.allgather(
        (
            model_par.simulation_time,
            model_u.simulation_time,
            model_c.simulation_time,
        )
    )
    assert all(t == all_times[0] for t in all_times)
    assert model_u.simulation_time == pytest.approx(
        model_c.simulation_time, rel=1e-12, abs=1e-12
    )
    assert cfg_u.types() == cfg_c.types()

    # Compare against exact serial reference in bridge mode.
    if info.backend == "bridge":
        disable_mpi()
        try:
            cfg_s, inter_s = _make_diffusion_1d(length=20)
            model_s = KMCLatticeModel(cfg_s, inter_s)
            msd_s = OnTheFlyMSD(
                history_steps=20, n_bins=20, t_max=10.0, track_type="A"
            )
            model_s.run(
                steps=500,
                dump_interval=250,
                analysis_interval=1,
                seed=1234,
                analysis=[msd_s],
                quiet=True,
            )
            assert model_par.simulation_time == model_s.simulation_time
            assert cfg_par.types() == cfg_s.types()
            assert np.array_equal(msd_par.results(), msd_s.results())
            assert np.array_equal(msd_par.stdDev(), msd_s.stdDev())

            cfg_us, inter_us = _make_ising_2d(size=8, cached=False)
            model_us = KMCLatticeModel(cfg_us, inter_us)
            model_us.run(steps=200, dump_interval=200, seed=77, quiet=True)
            assert model_u.simulation_time == model_us.simulation_time
            assert cfg_u.types() == cfg_us.types()
        finally:
            enable_mpi(world)


@pytest.mark.skipif(
    not _is_multiprocess_mpi() or mpi_info().backend != "bridge",
    reason="Sub-communicator test requires multi-process bridge MPI",
)
def test_multiprocess_subcommunicator_hybrid_parallelism():
    MPI = pytest.importorskip("mpi4py.MPI")

    world = MPI.COMM_WORLD
    rank = world.Get_rank()
    color = rank % 2
    subcomm = world.Split(color=color, key=rank)
    try:
        with use_mpi(subcomm) as sub_info:
            assert sub_info.rank == subcomm.Get_rank()
            assert sub_info.size == subcomm.Get_size()
            cfg, inter = _make_ising_2d(size=6, cached=False)
            model = KMCLatticeModel(cfg, inter)
            # Each sub-communicator runs a different seed and step count.
            steps = 80 if color == 0 else 120
            model.run(
                steps=steps, dump_interval=steps, seed=10 + color, quiet=True
            )
            group_times = subcomm.allgather(model.simulation_time)
            assert all(t == group_times[0] for t in group_times)
    finally:
        subcomm.Free()

    # Outer WORLD communicator must be restored cleanly.
    restored = mpi_info()
    assert restored.active is True
    assert restored.size == world.Get_size()
    assert restored.rank == world.Get_rank()
