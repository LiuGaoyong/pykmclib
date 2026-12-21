#!/usr/bin/env python3
"""Reproducible 1-core (serial) vs 2-core vs 4-core MPI scaling benchmarks.

Measures four representative kMC workloads across 1, 2, and 4 MPI ranks to show
both where MPI delivers strong speedups and where serial execution remains
faster:

1. **Single-trajectory MPI — 3D 2+3-body cluster-expansion rate**
   (uncached 3D cubic lattice, ``cutoff=2.2``, ~57 neighbors per site):
   heavy per-step rate evaluation parallelized across ranks every step;
   verified bit-for-bit identical across 1, 2, and 4 cores.
2. **Single-trajectory MPI — 2D 2+3-body cluster-expansion rate**
   (uncached 20x20 2D lattice, ``cutoff=3.5``, ~37 neighbors per site):
   medium per-step rate evaluation; verified bit-for-bit identical.
3. **Single-trajectory MPI — cheap fixed-rate C++ kMC** (20x20 Langmuir):
   demonstrates why KMCLib's replicated-lattice per-step ``Allreduce`` adds
   net overhead when each step takes only a few microseconds.
4. **Multi-replica parameter sweep (`PYKMCLIB_MPI=0`)** (8 independent 2D Ising
   temperatures/seeds): outer-loop replica parallelism across MPI ranks with
   near-linear scaling.

Run from the repository root (requires ``mpi4py`` and ``mpirun``/``mpiexec``)::

    uv run --no-sync python benchmarks/bench_mpi.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import time
from typing import Any

import numpy as np

from pykmclib import (
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    MPICommons,
    mpi_info,
)


class _ClusterExpansionRate(KMCRateCalculatorPlugin):
    """Uncached 2-body + 3-body local cluster-expansion rate calculator."""

    rcut: float = 3.5
    pair_cut_sq: float = 6.5

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ) -> float:
        del types_after, process_number, global_coordinate
        n = len(types_before)
        if n <= 1:
            return float(rate_constant)

        spins = [1.0 if sp == "U" else -1.0 for sp in types_before]
        x0 = float(coords[0, 0])
        y0 = float(coords[0, 1])
        z0 = float(coords[0, 2])
        s0 = spins[0]
        energy = 0.0
        pair_cut_sq = self.pair_cut_sq

        for i in range(1, n):
            xi = float(coords[i, 0])
            yi = float(coords[i, 1])
            zi = float(coords[i, 2])
            dx = xi - x0
            dy = yi - y0
            dz = zi - z0
            r2 = dx * dx + dy * dy + dz * dz
            si = spins[i]
            energy += si * math.exp(-0.35 * r2)
            for j in range(i + 1, n):
                dx2 = float(coords[j, 0]) - xi
                dy2 = float(coords[j, 1]) - yi
                dz2 = float(coords[j, 2]) - zi
                rij2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2
                if rij2 < pair_cut_sq:
                    energy += (
                        0.12 * si * spins[j] * math.exp(-0.20 * (r2 + rij2))
                    )

        exponent = max(-20.0, min(20.0, 0.015 * s0 * energy))
        return float(rate_constant / (1.0 + math.exp(exponent)))

    def cutoff(self) -> float:
        return float(self.rcut)

    def cacheRates(self) -> bool:
        return False


class _SimpleIsingRate(KMCRateCalculatorPlugin):
    kbt_over_j: float = 2.5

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
        return float(
            rate_constant
            / (1.0 + math.exp(2.0 * s0 * neighbors / self.kbt_over_j))
        )

    def cutoff(self) -> float:
        return 1.1

    def cacheRates(self) -> bool:
        return False


def _config_digest(cfg: KMCConfiguration) -> str:
    payload = "".join(cfg.types()).encode("ascii")
    return hashlib.sha256(payload).hexdigest()[:16]


def _run_cluster_3d(steps: int = 40) -> dict[str, Any]:
    cell = KMCUnitCell(
        cell_vectors=np.eye(3),
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(10, 10, 10),
        periodic=(True, True, True),
    )
    cfg = KMCConfiguration.from_uniform(lattice, "U", possible_types=["U", "D"])
    procs = [
        KMCProcess.site_reaction("U", "D", rate_constant=1.0),
        KMCProcess.site_reaction("D", "U", rate_constant=1.0),
    ]
    calc = _ClusterExpansionRate.configured(rcut=2.2, pair_cut_sq=4.5)
    interactions = KMCInteractions(
        processes=procs,
        implicit_wildcards=True,
        rate_calculator=calc,
    )
    model = KMCLatticeModel(configuration=cfg, interactions=interactions)

    MPICommons.barrier()
    t0 = time.perf_counter()
    model.run(steps=steps, dump_interval=steps, seed=42, quiet=True)
    MPICommons.barrier()
    elapsed = time.perf_counter() - t0
    return {
        "workload": "cluster_3d",
        "elapsed_s": elapsed,
        "sim_time": model.simulation_time,
        "digest": _config_digest(cfg),
        "info": mpi_info().__dict__,
    }


def _run_cluster_2d(steps: int = 80) -> dict[str, Any]:
    cell = KMCUnitCell(
        cell_vectors=np.eye(3),
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(20, 20, 1),
        periodic=(True, True, False),
    )
    cfg = KMCConfiguration.from_uniform(lattice, "U", possible_types=["U", "D"])
    procs = [
        KMCProcess.site_reaction("U", "D", rate_constant=1.0),
        KMCProcess.site_reaction("D", "U", rate_constant=1.0),
    ]
    calc = _ClusterExpansionRate.configured(rcut=3.5, pair_cut_sq=6.5)
    interactions = KMCInteractions(
        processes=procs,
        implicit_wildcards=True,
        rate_calculator=calc,
    )
    model = KMCLatticeModel(configuration=cfg, interactions=interactions)

    MPICommons.barrier()
    t0 = time.perf_counter()
    model.run(steps=steps, dump_interval=steps, seed=42, quiet=True)
    MPICommons.barrier()
    elapsed = time.perf_counter() - t0
    return {
        "workload": "cluster_2d",
        "elapsed_s": elapsed,
        "sim_time": model.simulation_time,
        "digest": _config_digest(cfg),
        "info": mpi_info().__dict__,
    }


def _run_fixed_rate(steps: int = 20_000) -> dict[str, Any]:
    cell = KMCUnitCell(
        cell_vectors=np.eye(3),
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(20, 20, 1),
        periodic=(True, True, False),
    )
    cfg = KMCConfiguration.from_uniform(lattice, "V", possible_types=["A", "V"])
    procs = [
        KMCProcess.site_reaction("V", "A", rate_constant=1.5),
        KMCProcess.site_reaction("A", "V", rate_constant=1.0),
    ]
    interactions = KMCInteractions(processes=procs, implicit_wildcards=True)
    model = KMCLatticeModel(configuration=cfg, interactions=interactions)

    MPICommons.barrier()
    t0 = time.perf_counter()
    model.run(steps=steps, dump_interval=steps, seed=42, quiet=True)
    MPICommons.barrier()
    elapsed = time.perf_counter() - t0
    return {
        "workload": "fixed_rate",
        "elapsed_s": elapsed,
        "sim_time": model.simulation_time,
        "digest": _config_digest(cfg),
        "info": mpi_info().__dict__,
    }


def _run_replica_sweep(
    n_replicas: int = 8, steps: int = 12_000
) -> dict[str, Any]:
    rank = 0
    size = 1
    comm = None
    if os.environ.get("PYKMCLIB_BENCH_MPI_SWEEP") == "1":
        from mpi4py import MPI

        comm = MPI.COMM_WORLD
        rank = comm.Get_rank()
        size = comm.Get_size()

    if comm is not None:
        comm.Barrier()
    t0 = time.perf_counter()

    local_results: list[tuple[int, float, str]] = []
    for rep_idx in range(rank, n_replicas, size):
        kbt_over_j = 1.8 + 0.25 * rep_idx
        cell = KMCUnitCell(
            cell_vectors=np.eye(3),
            basis_points=[[0.0, 0.0, 0.0]],
        )
        lattice = KMCLattice(
            unit_cell=cell,
            repetitions=(20, 20, 1),
            periodic=(True, True, False),
        )
        cfg = KMCConfiguration.from_uniform(
            lattice, "U", possible_types=["U", "D"]
        )
        procs = [
            KMCProcess.site_reaction("U", "D", rate_constant=1.0),
            KMCProcess.site_reaction("D", "U", rate_constant=1.0),
        ]
        interactions = KMCInteractions(
            processes=procs,
            implicit_wildcards=True,
            rate_calculator=_SimpleIsingRate.configured(kbt_over_j=kbt_over_j),
        )
        model = KMCLatticeModel(configuration=cfg, interactions=interactions)
        model.run(
            steps=steps,
            dump_interval=steps,
            seed=100 + rep_idx,
            quiet=True,
        )
        local_results.append(
            (rep_idx, model.simulation_time, _config_digest(cfg))
        )

    if comm is not None:
        comm.Barrier()
        elapsed = time.perf_counter() - t0
        gathered = comm.gather(local_results, root=0)
        if rank != 0:
            return {"workload": "replica_sweep", "rank": rank}
        merged = sorted(
            (item for chunk in (gathered or []) for item in chunk),
            key=lambda x: x[0],
        )
    else:
        elapsed = time.perf_counter() - t0
        merged = sorted(local_results, key=lambda x: x[0])

    digest = hashlib.sha256(
        json.dumps(merged, sort_keys=True).encode("ascii")
    ).hexdigest()[:16]
    return {
        "workload": "replica_sweep",
        "elapsed_s": elapsed,
        "sim_time": sum(item[1] for item in merged),
        "digest": digest,
        "replicas": len(merged),
    }


def _find_launcher() -> str:
    for candidate in ("mpirun", "mpiexec"):
        found = shutil.which(candidate)
        if found is not None:
            return found
    raise RuntimeError(
        "Neither 'mpirun' nor 'mpiexec' was found on PATH. "
        "Install an MPI runtime (e.g. mpich, openmpi, or impi-rt)."
    )


def _invoke_worker(
    launcher: str,
    workload: str,
    ranks: int,
    *,
    sweep_mode: bool = False,
) -> dict[str, Any]:
    env = os.environ.copy()
    for thread_var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[thread_var] = "1"

    if ranks == 1:
        env["PYKMCLIB_MPI"] = "0"
        env.pop("PYKMCLIB_BENCH_MPI_SWEEP", None)
        cmd = [sys.executable, __file__, "--worker", workload]
    elif sweep_mode:
        env["PYKMCLIB_MPI"] = "0"
        env["PYKMCLIB_BENCH_MPI_SWEEP"] = "1"
        cmd = [
            launcher,
            "-n",
            str(ranks),
            sys.executable,
            __file__,
            "--worker",
            workload,
        ]
    else:
        env["PYKMCLIB_MPI"] = "auto"
        env.pop("PYKMCLIB_BENCH_MPI_SWEEP", None)
        cmd = [
            launcher,
            "-n",
            str(ranks),
            sys.executable,
            __file__,
            "--worker",
            workload,
        ]

    proc = subprocess.run(
        cmd,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    for line in reversed(proc.stdout.splitlines()):
        line = line.strip()
        if line.startswith("{") and line.endswith("}"):
            return json.loads(line)
    raise RuntimeError(
        f"Worker failed to emit JSON output:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )


def _format_rank_result(
    results_by_rank: dict[int, dict[str, Any]], t1: float, rank_count: int
) -> str:
    if rank_count not in results_by_rank:
        return "-"
    tr = float(results_by_rank[rank_count]["elapsed_s"])
    sp = t1 / tr if tr > 0 else 0.0
    eff = sp / rank_count * 100.0
    return f"{tr:.3f}s ({sp:.2f}x, {eff:.0f}%)"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--worker",
        choices=("cluster_3d", "cluster_2d", "fixed_rate", "replica_sweep"),
        default=None,
        help="Internal worker mode invoked by the orchestrator.",
    )
    parser.add_argument(
        "--ranks",
        type=int,
        nargs="+",
        default=[1, 2, 4],
        help="Process counts to benchmark (default: 1 2 4).",
    )
    parser.add_argument(
        "--repeats",
        type=int,
        default=2,
        help="Repeats per (workload, rank); reports fastest clean run.",
    )
    args = parser.parse_args(argv)

    if args.worker is not None:
        if args.worker == "cluster_3d":
            res = _run_cluster_3d()
            if MPICommons.isMaster():
                print(json.dumps(res))
        elif args.worker == "cluster_2d":
            res = _run_cluster_2d()
            if MPICommons.isMaster():
                print(json.dumps(res))
        elif args.worker == "fixed_rate":
            res = _run_fixed_rate()
            if MPICommons.isMaster():
                print(json.dumps(res))
        else:
            res = _run_replica_sweep()
            if "elapsed_s" in res:
                print(json.dumps(res))
        return 0

    launcher = _find_launcher()
    ranks_list = list(args.ranks)
    if 1 not in ranks_list:
        ranks_list.insert(0, 1)

    workloads = [
        (
            "cluster_3d",
            "Single-traj 3D 2+3-body cluster rate (10x10x10, cutoff=2.2, 40 steps)",
            False,
        ),
        (
            "cluster_2d",
            "Single-traj 2D 2+3-body cluster rate (20x20, cutoff=3.5, 80 steps)",
            False,
        ),
        (
            "fixed_rate",
            "Single-traj fixed-rate Langmuir (20x20, 20,000 steps)",
            False,
        ),
        (
            "replica_sweep",
            "Multi-replica 2D Ising sweep (8 replicas x 12,000 steps, PYKMCLIB_MPI=0)",
            True,
        ),
    ]

    print(
        f"Host: {platform.system()} {platform.machine()}, "
        f"Python {platform.python_version()}, launcher={launcher}"
    )
    print()
    print(
        "| Workload | 1 core (serial) | 2 cores (speedup) | 4 cores (speedup) | Consistency |"
    )
    print("| --- | ---: | ---: | ---: | --- |")

    for key, label, sweep_mode in workloads:
        results_by_rank: dict[int, dict[str, Any]] = {}
        for r in ranks_list:
            runs = [
                _invoke_worker(launcher, key, r, sweep_mode=sweep_mode)
                for _ in range(max(1, args.repeats))
            ]
            runs.sort(key=lambda item: item["elapsed_s"])
            results_by_rank[r] = runs[0]

        base = results_by_rank[1]
        t1 = float(base["elapsed_s"])
        identical = all(
            results_by_rank[r]["digest"] == base["digest"]
            and results_by_rank[r]["sim_time"] == base["sim_time"]
            for r in ranks_list
        )
        if not identical:
            raise AssertionError(
                f"MPI result diverged from serial on workload {key!r}: {results_by_rank}"
            )

        print(
            f"| {label} | {t1:.3f}s | "
            f"{_format_rank_result(results_by_rank, t1, 2)} | "
            f"{_format_rank_result(results_by_rank, t1, 4)} | "
            "bit-for-bit identical |"
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
