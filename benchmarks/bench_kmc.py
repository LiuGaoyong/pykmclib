#!/usr/bin/env python3
"""Reproducible performance and bit-for-bit equivalence benchmarks for pykmclib.

Run from the repository root::

    uv run python benchmarks/bench_kmc.py
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

import numpy as np

from pykmclib import (
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    OnTheFlyMSD,
    TimeAveragedComposition,
)
from pykmclib._core.Analysis.OnTheFlyMSD import OnTheFlyMSD as _CoreOnTheFlyMSD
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
from pykmclib._core.CoreComponents.KMCProcess import (
    KMCProcess as _CoreKMCProcess,
)
from pykmclib._core.CoreComponents.KMCUnitCell import (
    KMCUnitCell as _CoreKMCUnitCell,
)


@dataclass(frozen=True)
class BenchmarkResult:
    name: str
    elapsed_s: float
    throughput: str
    detail: str


def _make_langmuir(
    size: int = 20, *, core_only: bool = False
) -> tuple[KMCConfiguration, KMCInteractions]:
    unit_cls = _CoreKMCUnitCell if core_only else KMCUnitCell
    lat_cls = _CoreKMCLattice if core_only else KMCLattice
    cfg_cls = _CoreKMCConfiguration if core_only else KMCConfiguration
    proc_cls = _CoreKMCProcess if core_only else KMCProcess
    inter_cls = _CoreKMCInteractions if core_only else KMCInteractions

    cell = unit_cls(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = lat_cls(
        unit_cell=cell,
        repetitions=(size, size, 1),
        periodic=(True, True, False),
    )
    config = cfg_cls(
        lattice=lattice,
        types=["V"] * (size * size),
        possible_types=["A", "V"],
    )
    ads = proc_cls(
        coordinates=[[0.0, 0.0, 0.0]],
        elements_before=["V"],
        elements_after=["A"],
        basis_sites=[0],
        rate_constant=1.5,
    )
    des = proc_cls(
        coordinates=[[0.0, 0.0, 0.0]],
        elements_before=["A"],
        elements_after=["V"],
        basis_sites=[0],
        rate_constant=1.0,
    )
    interactions = inter_cls(processes=[ads, des], implicit_wildcards=True)
    return config, interactions  # type: ignore[return-value]


def _make_diffusion_1d(
    length: int = 100, *, core_only: bool = False
) -> tuple[KMCConfiguration, KMCInteractions]:
    unit_cls = _CoreKMCUnitCell if core_only else KMCUnitCell
    lat_cls = _CoreKMCLattice if core_only else KMCLattice
    cfg_cls = _CoreKMCConfiguration if core_only else KMCConfiguration
    proc_cls = _CoreKMCProcess if core_only else KMCProcess
    inter_cls = _CoreKMCInteractions if core_only else KMCInteractions

    cell = unit_cls(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = lat_cls(
        unit_cell=cell,
        repetitions=(length, 1, 1),
        periodic=(True, False, False),
    )
    types = ["V"] * length
    types[length // 2] = "A"
    config = cfg_cls(lattice=lattice, types=types, possible_types=["A", "V"])
    right = proc_cls(
        coordinates=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        elements_before=["A", "V"],
        elements_after=["V", "A"],
        move_vectors=[(0, [1.0, 0.0, 0.0]), (1, [-1.0, 0.0, 0.0])],
        basis_sites=[0],
        rate_constant=1.0,
    )
    left = proc_cls(
        coordinates=[[0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
        elements_before=["A", "V"],
        elements_after=["V", "A"],
        move_vectors=[(0, [-1.0, 0.0, 0.0]), (1, [1.0, 0.0, 0.0])],
        basis_sites=[0],
        rate_constant=1.0,
    )
    interactions = inter_cls(processes=[right, left], implicit_wildcards=True)
    return config, interactions  # type: ignore[return-value]


class _UncachedIsingRate(KMCRateCalculatorPlugin):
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
        s0 = 1 if types_before[0] == "U" else -1
        neighbors = 0
        for species in types_before[1:]:
            neighbors += 1 if species == "U" else -1
        delta_e = 2.0 * s0 * neighbors
        return float(
            rate_constant / (1.0 + math.exp(delta_e / self.kbt_over_j))
        )

    def cutoff(self) -> float:
        return 1.1

    def cacheRates(self) -> bool:
        return False


def bench_bare_loop(steps: int = 200_000) -> BenchmarkResult:
    config, interactions = _make_langmuir()
    model = KMCLatticeModel(configuration=config, interactions=interactions)
    ctrl = KMCControlParameters(
        number_of_steps=steps, dump_interval=steps, seed=42
    )
    t0 = time.perf_counter()
    model.run(ctrl, quiet=True)
    dt = time.perf_counter() - t0
    return BenchmarkResult(
        name=f"Langmuir 20x20 bare loop ({steps:,} steps)",
        elapsed_s=dt,
        throughput=f"{steps / dt / 1e3:,.1f} ksteps/s",
        detail=f"t={model.simulation_time:.4f}",
    )


def bench_time_averaged_composition(steps: int = 200_000) -> BenchmarkResult:
    config, interactions = _make_langmuir()
    model = KMCLatticeModel(configuration=config, interactions=interactions)
    ctrl = KMCControlParameters(
        number_of_steps=steps,
        dump_interval=steps,
        analysis_interval=1,
        seed=42,
    )
    comp = TimeAveragedComposition(time_interval=5.0)
    t0 = time.perf_counter()
    model.run(ctrl, analysis=[comp], quiet=True)
    dt = time.perf_counter() - t0
    cov = comp.mean_coverages(skip_blocks=1).get("A", 0.0)
    return BenchmarkResult(
        name=f"Langmuir + TimeAveragedComposition ({steps:,} steps)",
        elapsed_s=dt,
        throughput=f"{steps / dt / 1e3:,.1f} ksteps/s",
        detail=f"theta_A={cov:.4f}",
    )


def bench_onthefly_msd(steps: int = 200_000) -> BenchmarkResult:
    config, interactions = _make_diffusion_1d()
    model = KMCLatticeModel(configuration=config, interactions=interactions)
    ctrl = KMCControlParameters(
        number_of_steps=steps,
        dump_interval=steps,
        analysis_interval=1,
        seed=42,
    )
    msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="A")
    t0 = time.perf_counter()
    model.run(ctrl, analysis=[msd], quiet=True)
    dt = time.perf_counter() - t0
    return BenchmarkResult(
        name=f"1D diffusion + OnTheFlyMSD ({steps:,} steps)",
        elapsed_s=dt,
        throughput=f"{steps / dt / 1e3:,.1f} ksteps/s",
        detail=f"t={model.simulation_time:.1f}",
    )


def bench_types_queries(
    size: int = 40, calls: int = 2_000
) -> list[BenchmarkResult]:
    config, _ = _make_langmuir(size=size)
    _ = config._backend()

    t0 = time.perf_counter()
    for _ in range(calls):
        _ = config.types()
    dt_types = time.perf_counter() - t0
    results = [
        BenchmarkResult(
            name=f"config.types() on {size}x{size} ({calls:,} calls)",
            elapsed_s=dt_types,
            throughput=f"{calls / dt_types:,.0f} calls/s",
            detail=f"{dt_types / calls * 1e6:.1f} us/call",
        )
    ]
    if hasattr(config, "type_indices"):
        t0 = time.perf_counter()
        for _ in range(calls):
            _ = config.type_indices()
        dt_idx = time.perf_counter() - t0
        results.append(
            BenchmarkResult(
                name=f"config.type_indices() on {size}x{size} ({calls:,} calls)",
                elapsed_s=dt_idx,
                throughput=f"{calls / dt_idx:,.0f} calls/s",
                detail=f"{dt_idx / calls * 1e6:.1f} us/call ({dt_types / dt_idx:.1f}x vs types)",
            )
        )
    return results


def bench_uncached_python_rate(
    size: int = 40, steps: int = 20_000
) -> BenchmarkResult:
    cell = KMCUnitCell(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(size, size, 1),
        periodic=(True, True, False),
    )
    config = KMCConfiguration.from_uniform(
        lattice=lattice, default_type="U", possible_types=["U", "D"]
    )
    p_ud = KMCProcess(
        coordinates=[[0.0, 0.0, 0.0]],
        elements_before=["U"],
        elements_after=["D"],
        basis_sites=[0],
        rate_constant=1.0,
    )
    p_du = KMCProcess(
        coordinates=[[0.0, 0.0, 0.0]],
        elements_before=["D"],
        elements_after=["U"],
        basis_sites=[0],
        rate_constant=1.0,
    )
    interactions = KMCInteractions(
        processes=[p_ud, p_du],
        implicit_wildcards=True,
        rate_calculator=_UncachedIsingRate,
    )
    model = KMCLatticeModel(configuration=config, interactions=interactions)
    ctrl = KMCControlParameters(
        number_of_steps=steps, dump_interval=steps, seed=42
    )
    t0 = time.perf_counter()
    model.run(ctrl, quiet=True)
    dt = time.perf_counter() - t0
    return BenchmarkResult(
        name=f"Uncached Python rate callback 40x40 ({steps:,} steps)",
        elapsed_s=dt,
        throughput=f"{steps / dt / 1e3:,.1f} ksteps/s",
        detail=f"t={model.simulation_time:.4f}",
    )


def bench_large_config_setup(side: int = 30) -> BenchmarkResult:
    cell = KMCUnitCell(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    t0 = time.perf_counter()
    lattice = KMCLattice(
        unit_cell=cell,
        repetitions=(side, side, side),
        periodic=(True, True, True),
    )
    config = KMCConfiguration(
        lattice=lattice,
        types=["A"] * (side**3),
        possible_types=["A", "V"],
    )
    _ = config._backend()
    dt = time.perf_counter() - t0
    return BenchmarkResult(
        name=f"Large {side}^3 ({side**3:,} sites) lattice+backend setup",
        elapsed_s=dt,
        throughput=f"{side**3 / dt / 1e3:,.0f} ksites/s",
        detail=f"{dt * 1e3:.1f} ms",
    )


def verify_bit_for_bit_equivalence() -> None:
    """Confirm core fast paths match upstream _core bit-for-bit."""
    import contextlib
    import io

    # 1. Bare Langmuir loop
    c_ref, i_ref = _make_langmuir(core_only=True)
    m_ref = _CoreKMCLatticeModel(configuration=c_ref, interactions=i_ref)
    ctrl_ref = _CoreKMCControlParameters(
        number_of_steps=5_000, dump_interval=1_000, seed=123
    )
    with contextlib.redirect_stdout(io.StringIO()):
        m_ref.run(ctrl_ref)

    c_new, i_new = _make_langmuir(core_only=False)
    m_new = KMCLatticeModel(configuration=c_new, interactions=i_new)
    ctrl_new = KMCControlParameters(
        number_of_steps=5_000, dump_interval=1_000, seed=123
    )
    m_new.run(ctrl_new, quiet=True)

    t_ref = float(m_ref._KMCLatticeModel__cpp_timer.simulationTime())  # type: ignore[attr-defined]
    if m_new.simulation_time != t_ref or c_new.types() != c_ref.types():
        raise AssertionError("Bare loop diverged from upstream _core!")

    # 2. OnTheFlyMSD fused loop
    c_ref2, i_ref2 = _make_diffusion_1d(core_only=True)
    m_ref2 = _CoreKMCLatticeModel(configuration=c_ref2, interactions=i_ref2)
    msd_ref = _CoreOnTheFlyMSD(
        history_steps=50, n_bins=50, t_max=20.0, track_type="A"
    )
    ctrl_ref2 = _CoreKMCControlParameters(
        number_of_steps=10_000,
        dump_interval=2_000,
        analysis_interval=1,
        seed=99,
    )
    with contextlib.redirect_stdout(io.StringIO()):
        m_ref2.run(ctrl_ref2, analysis=[msd_ref])

    c_new2, i_new2 = _make_diffusion_1d(core_only=False)
    m_new2 = KMCLatticeModel(configuration=c_new2, interactions=i_new2)
    msd_new = OnTheFlyMSD(
        history_steps=50, n_bins=50, t_max=20.0, track_type="A"
    )
    ctrl_new2 = KMCControlParameters(
        number_of_steps=10_000,
        dump_interval=2_000,
        analysis_interval=1,
        seed=99,
    )
    m_new2.run(ctrl_new2, analysis=[msd_new], quiet=True)

    if not np.array_equal(msd_new.results(), msd_ref.results()):
        raise AssertionError("OnTheFlyMSD results diverged from _core!")
    if not np.array_equal(msd_new.stdDev(), msd_ref.stdDev()):
        raise AssertionError("OnTheFlyMSD stdDev diverged from _core!")


def main() -> int:
    verify_bit_for_bit_equivalence()
    results = [
        bench_bare_loop(),
        bench_time_averaged_composition(),
        bench_onthefly_msd(),
        *bench_types_queries(),
        bench_uncached_python_rate(),
        bench_large_config_setup(),
    ]
    print(f"{'Benchmark':56s} {'Time':>9s} {'Throughput':>16s}  Detail")
    print("-" * 104)
    for r in results:
        print(
            f"{r.name:56s} {r.elapsed_s:8.3f}s {r.throughput:>16s}  {r.detail}"
        )
    print("\nBit-for-bit equivalence vs upstream _core: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
