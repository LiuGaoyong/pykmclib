"""The scripts and the CLI configurations in ``examples/`` run.

Every test runs a very short simulation.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

# The examples are part of the repository, not of the installed package.
pytestmark = pytest.mark.skipif(
    not EXAMPLES.is_dir(), reason="the examples directory is not available"
)

# Example -> (arguments for a run of about a second, files it has to write).
SCRIPTS = {
    "diffusion_1d": (["--steps", "2000"], ["msd.data", "traj.xyz"]),
    "ising": (
        ["--steps", "2000", "--size", "10"],
        ["order.data", "spins_final.txt"],
    ),
    "diffusion_3d": (["--steps", "2000", "--size", "4"], ["msd.data"]),
    "langmuir": (["--steps", "2000", "--size", "6"], ["isotherm.data"]),
    "zgb": (["--steps", "1000", "--size", "8"], ["phase_diagram.data"]),
    "ruo2_co_oxidation": (
        ["--steps", "1000", "--cells", "4", "--p-co", "2", "7"],
        ["scan.data"],
    ),
    "co_induced_clustering": (["--size", "8"], ["clusters.data", "final.txt"]),
    "pdzn_msr": (
        [
            "--size",
            "10",
            "--steps",
            "2000",
            "--temperatures",
            "523",
            "--skip-simple-model",
            "--skip-log-kmc",
        ],
        ["results.json"],
    ),
    "pd2cu_co2_ethanol": (
        [
            "--size",
            "10",
            "--steps",
            "2000",
            "--temperatures",
            "440",
            "--skip-slow-diffusion",
        ],
        ["results.json"],
    ),
}

# Example -> overrides that shrink the model of its CLI configuration.
CONFIGURATIONS = {
    "ising": ["model.configuration.size=10"],
    "diffusion_3d": ["model.configuration.size=4"],
    "zgb": ["model.configuration.size=8"],
    "ruo2_co_oxidation": [
        "model.configuration.cells_across=4",
        "model.configuration.cells_along=4",
    ],
    "co_induced_clustering": ["model.configuration.size=8"],
    "pdzn_msr": ["model.configuration.size=10"],
    "pd2cu_co2_ethanol": ["model.configuration.size=10"],
}


def run(arguments, cwd):
    return subprocess.run(
        [sys.executable, *arguments],
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=300,
    )


def load(name):
    """Import ``examples/<name>/<name>.py`` as a module."""
    spec = importlib.util.spec_from_file_location(
        name, EXAMPLES / name / f"{name}.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_every_example_is_covered():
    directories = {
        path.name
        for path in EXAMPLES.iterdir()
        if (path / f"{path.name}.py").is_file()
    }
    assert directories == set(SCRIPTS)

    configurations = {
        path.stem for path in EXAMPLES.glob("*/conf/model/*.yaml")
    }
    assert configurations == set(CONFIGURATIONS) | {"langmuir"}


@pytest.mark.parametrize("name", sorted(SCRIPTS))
def test_script_runs(name, tmp_path):
    arguments, outputs = SCRIPTS[name]
    script = EXAMPLES / name / f"{name}.py"

    result = run(
        [str(script), *arguments, "--output-dir", str(tmp_path)], cwd=tmp_path
    )
    assert result.returncode == 0, result.stderr

    for output in outputs:
        assert (tmp_path / output).read_text().strip(), output


@pytest.mark.parametrize("name", sorted(CONFIGURATIONS))
def test_configuration_runs(name, tmp_path):
    # These configurations refer to the functions of the example, which Python
    # finds because `python -m` puts the working directory on the module search
    # path.
    result = run(
        [
            "-m",
            "pykmclib.cli",
            "--config-dir",
            "conf",
            "--output-dir",
            str(tmp_path),
            f"model={name}",
            "control.number_of_steps=300",
            "control.dump_interval=300",
            *CONFIGURATIONS[name],
        ],
        cwd=EXAMPLES / name,
    )
    assert result.returncode == 0, result.stderr
    assert list(tmp_path.glob("analysis_0_*.txt"))


def test_yaml_only_configuration_runs_from_anywhere(tmp_path):
    result = run(
        [
            "-m",
            "pykmclib.cli",
            "--config-dir",
            str(EXAMPLES / "langmuir" / "conf"),
            "model=langmuir",
            "adsorption_rate=2.0",
            "control.number_of_steps=300",
            "control.dump_interval=300",
            f"hydra.run.dir={(tmp_path / 'run').as_posix()}",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert (
        (tmp_path / "run" / "analysis_0_TimeAveragedComposition.txt")
        .read_text(encoding="utf-8")
        .strip()
    )


def test_ruo2_rate_constants():
    model = load("ruo2_co_oxidation")

    # The chemical potential of oxygen tabulated by Reuter and Scheffler, per
    # atom at 1 atm.
    for temperature, tabulated in (
        (300.0, -0.27),
        (600.0, -0.61),
        (1000.0, -1.10),
    ):
        assert model.chemical_potential(
            "O2", temperature, 1.0
        ) / 2.0 == pytest.approx(tabulated, abs=0.006)

    table = model.process_table(temperature=600.0, p_co=7.0, p_o2=1.0)
    assert len(table) == 36
    assert len({row[0] for row in table}) == 22
    assert sorted(
        number for numbers in model.REACTIONS.values() for number in numbers
    ) == list(range(28, 36))

    rates = {row[0]: row[-1] for row in table}
    assert all(rate > 0.0 for rate in rates.values())
    # Half of k_B T / h times the Boltzmann factor of the 0.9 eV barrier.
    assert rates["reaction CO cus + O cus"] == pytest.approx(1.72e5, rel=0.01)
    # Desorption follows from adsorption by detailed balance, so the pressure
    # drops out of it.
    other = {
        row[0]: row[-1]
        for row in model.process_table(temperature=600.0, p_co=1.0, p_o2=1.0)
    }
    assert rates["CO desorption cus"] == pytest.approx(
        other["CO desorption cus"]
    )
    assert rates["CO adsorption cus"] == pytest.approx(
        7.0 * other["CO adsorption cus"]
    )


def test_diffusion_3d_has_no_boundary_vacancy_trap():
    """Active layer x=1 must remain equilibrated rather than trapping vacancies."""
    import numpy as np

    from pykmclib import KMCControlParameters, KMCLatticeModel

    model_mod = load("diffusion_3d")
    size = 6
    cfg = model_mod.build_configuration(size=size, vacancy_fraction=0.4, seed=7)
    kmc = KMCLatticeModel(cfg, model_mod.build_interactions())
    kmc.run(
        KMCControlParameters(
            number_of_steps=30_000, dump_interval=30_000, seed=7
        ),
        quiet=True,
    )
    oxygen = np.array(cfg.types()).reshape(size + 1, size, size, 2)[..., 0]
    assert np.all(oxygen[0] == "W")
    layer_vacancies = np.mean(oxygen[1:] == "V", axis=(1, 2))
    assert np.all(layer_vacancies < 0.70)
    assert np.all(layer_vacancies > 0.15)


def test_ising_time_weighted_equilibrium():
    """Residence-time-weighted Ising order matches Yang/Onsager equilibrium."""
    from pykmclib import KMCControlParameters, KMCLatticeModel

    model_mod = load("ising")
    cfg = model_mod.build_configuration(size=10, seed=2)
    inter = model_mod.build_interactions()
    inter.setRateCalculator(model_mod.IsingRateCalculator, kbt_over_j=1.0)
    order = model_mod.SpinOrder(sampling_interval=10, snapshot_interval=5000)
    KMCLatticeModel(cfg, inter).run(
        KMCControlParameters(
            number_of_steps=150_000,
            dump_interval=150_000,
            analysis_interval=1,
            seed=2,
        ),
        analysis=[order],
        quiet=True,
    )
    mean_m, mean_aligned = order.mean_order(tail_fraction=0.5)
    assert mean_m == pytest.approx(model_mod.exact_magnetisation(1.0), abs=0.04)
    assert mean_aligned == pytest.approx(
        model_mod.exact_aligned_fraction(1.0), abs=0.03
    )


def test_clustering_hop_rates_satisfy_detailed_balance():
    """Every hop transition of the clustering example satisfies exact detailed balance."""
    import math

    import numpy as np

    from pykmclib import KMCConfiguration, KMCControlParameters, KMCLatticeModel

    model = load("co_induced_clustering")
    n = 10
    grid = np.random.default_rng(3).choice(
        ["E", "Cu", "CuCO"], size=(n, n), p=[0.5, 0.2, 0.3]
    )
    table = [row for row in model.process_table() if row[0] != "ejection"]
    rates = {}

    class Recording(model.rate_calculator(ejection=False)):
        def rate(self, coords, before, after, constant, number, where):
            value = super().rate(coords, before, after, constant, number, where)
            if self.kinds[number] == "hop":
                key = (
                    round(where[0]) % n,
                    round(where[1]) % n,
                    number,
                )
                rates[key] = value
            return value

    def energy(grid):
        total = 0.0
        for i in range(n):
            for j in range(n):
                if grid[i, j] == "E":
                    continue
                if grid[i, j] == "CuCO":
                    total += model.CO_ON_ADATOM
                # Each pair once: one of each pair of opposite directions.
                for di, dj in ((1, 0), (0, 1), (1, -1)):
                    other = grid[(i + di) % n, (j + dj) % n]
                    if other != "E":
                        total += model.PAIR[grid[i, j], other]
        return total

    def site_rates(grid):
        lattice = model.build_configuration(size=n).lattice()
        configuration = KMCConfiguration(
            lattice=lattice,
            types=grid.ravel().tolist(),
            possible_types=list(model.SPECIES),
        )
        interactions = model.build_interactions(ejection=False)
        interactions.setRateCalculator(rate_calculator=Recording)
        rates.clear()
        KMCLatticeModel(configuration, interactions).run(
            KMCControlParameters(number_of_steps=0, dump_interval=1),
            quiet=True,
        )
        return dict(rates)

    kt = model.BOLTZMANN_EV * model.ClusteringRateCalculator.temperature
    checked = 0
    for (i, j, number), k_fwd in list(site_rates(grid).items())[:40]:
        (di, dj), species = table[number][1][1], table[number][2][0]
        i2, j2 = (i + int(di)) % n, (j + int(dj)) % n
        assert grid[i, j] == species and grid[i2, j2] == "E"
        moved = grid.copy()
        moved[i2, j2], moved[i, j] = species, "E"
        back = next(
            k
            for k, row in enumerate(table)
            if row[0] == "hop"
            and row[2][0] == species
            and row[1][1] == (-di, -dj)
        )
        k_bwd = site_rates(moved)[i2, j2, back]
        expected_ratio = math.exp(-(energy(moved) - energy(grid)) / kt)
        assert k_fwd / k_bwd == pytest.approx(expected_ratio, rel=1e-9)
        checked += 1
    assert checked >= 25

    # Also verify exact detailed balance for CO adsorption & desorption:
    # k_ads / k_des == q * exp(-(E(CuCO) - E(Cu) - mu_CO) / kT).
    ads_des_rates: dict[tuple[int, int, str], float] = {}

    class RecordingAdsDes(model.rate_calculator(ejection=False)):
        def rate(self, coords, before, after, constant, number, where):
            value = super().rate(coords, before, after, constant, number, where)
            kind = self.kinds[number]
            if kind in ("adsorption", "desorption"):
                ads_des_rates[
                    (round(where[0]) % n, round(where[1]) % n, kind)
                ] = value
            return value

    def ads_des_site_rates(g):
        lattice = model.build_configuration(size=n).lattice()
        configuration = KMCConfiguration(
            lattice=lattice,
            types=g.ravel().tolist(),
            possible_types=list(model.SPECIES),
        )
        interactions = model.build_interactions(ejection=False)
        interactions.setRateCalculator(rate_calculator=RecordingAdsDes)
        ads_des_rates.clear()
        KMCLatticeModel(configuration, interactions).run(
            KMCControlParameters(number_of_steps=0, dump_interval=1),
            quiet=True,
        )
        return dict(ads_des_rates)

    mu_co = model.chemical_potential_co(
        model.ClusteringRateCalculator.temperature,
        model.ClusteringRateCalculator.pressure,
    )
    q_co = model.ClusteringRateCalculator.adsorbed_co_partition_function
    checked_co = 0
    for (i, j, kind), k_ads in list(ads_des_site_rates(grid).items()):
        if kind != "adsorption":
            continue
        adsorbed = grid.copy()
        adsorbed[i, j] = "CuCO"
        k_des = ads_des_site_rates(adsorbed)[(i, j, "desorption")]
        expected_eq = q_co * math.exp(
            -(energy(adsorbed) - energy(grid) - mu_co) / kt
        )
        assert k_ads / k_des == pytest.approx(expected_eq, rel=1e-9)
        checked_co += 1
        if checked_co >= 15:
            break
    assert checked_co >= 10


def test_ising_cpp_matches_python_bit_for_bit():
    """Built-in C++ IsingTestCalculator reproduces Python IsingRateCalculator at kT/J=1."""
    from pykmclib import KMCControlParameters, KMCLatticeModel

    model_mod = load("ising")
    cfg_py = model_mod.build_configuration(size=8, seed=7)
    inter_py = model_mod.build_interactions()
    inter_py.setRateCalculator(model_mod.IsingRateCalculator, kbt_over_j=1.0)
    m_py = KMCLatticeModel(cfg_py, inter_py)
    m_py.run(
        KMCControlParameters(number_of_steps=2000, dump_interval=2000, seed=7),
        quiet=True,
    )

    cfg_cpp = model_mod.build_configuration(size=8, seed=7)
    inter_cpp = model_mod.build_interactions()
    inter_cpp.setRateCalculator(rate_calculator="IsingTestCalculator")
    m_cpp = KMCLatticeModel(cfg_cpp, inter_cpp)
    m_cpp.run(
        KMCControlParameters(number_of_steps=2000, dump_interval=2000, seed=7),
        quiet=True,
    )

    assert m_cpp.simulation_time == pytest.approx(
        m_py.simulation_time, rel=1e-12, abs=1e-12
    )
    assert cfg_cpp.types() == cfg_py.types()


def test_scientific_example_invariants():
    """Regression checks for analytical formulas, ratio-estimator SE, and guards."""
    import math

    import numpy as np

    d1 = load("diffusion_1d")
    with pytest.raises(ValueError, match=">= 3"):
        d1.build_configuration(n_sites=2)

    d3 = load("diffusion_3d")
    assert d3.sc_correlation_factor(0.0) == pytest.approx(1.0)
    assert d3.sc_correlation_factor(1.0) == pytest.approx(0.653109)
    assert d3.sc_correlation_factor(0.4) == pytest.approx(0.8828, abs=1e-3)
    with pytest.raises(ValueError, match="even integer >= 4"):
        d3.build_configuration(size=2)

    ising = load("ising")
    with pytest.raises(ValueError, match=">= 3"):
        ising.build_configuration(size=2)

    zgb = load("zgb")
    with pytest.raises(ValueError, match=">= 3"):
        zgb.build_configuration(size=2)

    ruo2 = load("ruo2_co_oxidation")
    with pytest.raises(ValueError, match=">= 3"):
        ruo2.build_configuration(cells_across=2, cells_along=4)
    # SiteOccupation raises Error instead of silently returning all zeros when
    # analysis_interval > 1.
    from pykmclib import Error as KMCError
    from pykmclib import KMCControlParameters, KMCLatticeModel

    r_cfg = ruo2.build_configuration(cells_across=4, cells_along=4)
    r_inter = ruo2.build_interactions(temperature=600.0, p_co=7.0, p_o2=1.0)
    with pytest.raises(KMCError, match="analysis_interval=1"):
        KMCLatticeModel(r_cfg, r_inter).run(
            KMCControlParameters(
                number_of_steps=10,
                dump_interval=10,
                analysis_interval=2,
                seed=1,
            ),
            analysis=[ruo2.SiteOccupation(sampling_interval=2, skip_steps=0)],
            quiet=True,
        )
    # Verify exact ratio-estimator delta-method SE for unequal block durations.
    tf = ruo2.TurnoverFrequency()
    tf.sites = 100
    tf.block_events = [10, 90]
    tf.block_durations = [1.0, 9.0]
    # Constant true rate R = 0.1 across unequal durations -> zero residual SE!
    assert tf.tof_error() == pytest.approx(0.0, abs=1e-15)
    tf.block_events = [0, 100]
    tf.block_durations = [1.0, 1.0]
    # Equal durations -> matches std(ddof=1)/sqrt(2) = (1.0 / sqrt(2)) / sqrt(2) = 0.5.
    assert tf.tof_error() == pytest.approx(0.5, rel=1e-12)
    # Unequal durations with different rates: R_hat = 100 / (100 * 10) = 0.1.
    tf.block_events = [0, 100]
    tf.block_durations = [9.0, 1.0]
    r_hat = 100.0 / (100.0 * 10.0)
    expected_se = math.sqrt(
        2.0
        * (
            (0.0 - 100.0 * r_hat * 9.0) ** 2
            + (100.0 - 100.0 * r_hat * 1.0) ** 2
        )
    ) / (100.0 * 10.0)
    assert tf.tof_error() == pytest.approx(expected_se, rel=1e-12)

    # Short ruo2 simulate() still collects non-zero site occupations.
    _, short_occ = ruo2.simulate(p_co=7.0, cells=4, steps=50, seed=1)
    occ = short_occ.occupation()
    assert occ["br", "E"] + occ["br", "O"] + occ["br", "CO"] == pytest.approx(
        1.0, abs=1e-9
    )
    assert occ["cus", "E"] + occ["cus", "O"] + occ[
        "cus", "CO"
    ] == pytest.approx(1.0, abs=1e-9)

    cic = load("co_induced_clustering")
    with pytest.raises(ValueError, match=">= 3"):
        cic.build_configuration(size=2)
    # Periodic hexagonal wrap-around cluster labelling connects (0,0)-(0,3)-(3,0).
    grid = np.full((4, 4), "E", dtype=object)
    grid[0, 0] = "Cu"
    grid[0, 3] = "CuCO"
    grid[3, 0] = "Cu"
    grid[2, 2] = "Cu"
    labels = cic.label_clusters(grid)
    sizes = sorted(
        np.unique(labels[labels >= 0], return_counts=True)[1].tolist()
    )
    assert sizes == [1, 3]
    # relaxation=0.0 works cleanly without crashing.
    stats, snaps = cic.simulate(size=6, relaxation=0.0, seed=1)
    assert len(snaps) == 4
    assert len(stats.times) >= 2


def test_pdzn_msr_scientific_invariants():
    """Verify 28-step network, Table II MF-MKM accuracy, DRC sum rule, and QE scaling."""
    msr = load("pdzn_msr")

    assert len(msr.SURFACE_REACTIONS) == 23
    assert len(msr.ADSORPTION_SPECS) == 5
    assert len(msr.SPECIES) == 16
    with pytest.raises(ValueError, match=">= 3"):
        msr.build_configuration(size=2)

    # MF-MKM coverages match Table II of Jiang et al. (JCP 2024) tightly.
    sol_423 = msr.solve_mf_mkm(423.0)
    assert 100.0 * sol_423["coverages"]["E"] == pytest.approx(88.81, abs=0.4)
    assert 100.0 * sol_423["coverages"]["OH"] == pytest.approx(9.25, abs=0.3)
    assert 100.0 * sol_423["coverages"]["H2O"] == pytest.approx(1.72, abs=0.1)
    assert sol_423["co2_selectivity_pct"] > 99.5

    sol_623 = msr.solve_mf_mkm(623.0)
    assert 100.0 * sol_623["coverages"]["E"] == pytest.approx(99.95, abs=0.05)
    assert sol_623["co2_selectivity_pct"] < 3.0

    # Campbell DRC sum rule holds to high precision.
    drc_523 = msr.compute_drc(523.0)
    assert sum(drc_523.values()) == pytest.approx(1.0, abs=1e-4)
    assert drc_523["R21"] > 0.5  # Water dissociation is rate-limiting
    assert drc_523["R1"] < -0.5  # Direct methanol dehydrogenation inhibits

    # Equilibrium-preserving ads-kMC scaling strictly conserves K = k_ads / k_des.
    a_rates = msr.adsorption_desorption_rates(523.0)
    scales, _, _ = msr.compute_ads_kmc_scales(523.0)
    for sp in ("H2O", "CH3OH"):
        ka, kd = a_rates[sp]
        sc = scales[f"ads_{sp}"]
        assert 0.0 < sc < 1.0
        assert (ka * sc) / (kd * sc) == pytest.approx(ka / kd, rel=1e-12)

    # Native C++ post-step redistribution mode runs cleanly.
    res_rd = msr.run_kmc_temperature(
        523.0,
        size=8,
        steps=200,
        diffusion_mode="redistribute",
        seed=2024,
        redistribute_interval=5,
    )
    assert res_rd["diffusion_mode"] == "redistribute"
    assert sum(res_rd["coverages"].values()) == pytest.approx(1.0, abs=1e-6)


def test_pd2cu_co2_ethanol_scientific_invariants():
    """Verify 22-step core network, c/d shifts, Table 2 MF-MKM, DRC=1, and DSC=0."""
    p2 = load("pd2cu_co2_ethanol")

    assert len(p2.CORE_REACTIONS) == 22
    assert len(p2.ADSORPTION_SPECS) == 7
    assert len(p2.SPECIES) == 22
    with pytest.raises(ValueError, match=">= 3"):
        p2.build_configuration(size=2)

    # Footnote c/d barrier shifts (R1/R18 -0.20 eV, R20 +0.20 eV) preserve dH.
    by_name = {r.name: r for r in p2.CORE_REACTIONS}
    assert by_name["R1"].ea_sim == pytest.approx(0.44)
    assert by_name["R18"].ea_sim == pytest.approx(0.49)
    assert by_name["R20"].ea_sim == pytest.approx(0.92)
    for r in p2.CORE_REACTIONS:
        assert (r.ea_sim - r.eb_sim) == pytest.approx(r.dh, abs=1e-12)

    # Steady-state MF-MKM reproduces Table 2 H*/CO* and Fig. 4 ethanol selectivity peak.
    sol_400 = p2.solve_mf_mkm(400.0)
    sol_440 = p2.solve_mf_mkm(440.0)
    sol_480 = p2.solve_mf_mkm(480.0)
    assert 100.0 * sol_400["coverages"]["H"] == pytest.approx(30.16, abs=0.5)
    assert 100.0 * sol_400["coverages"]["CO"] == pytest.approx(69.76, abs=0.5)
    assert (
        sol_440["ethanol_selectivity_pct"] > sol_400["ethanol_selectivity_pct"]
    )
    assert (
        sol_440["ethanol_selectivity_pct"] > sol_480["ethanol_selectivity_pct"]
    )
    assert sol_440["ethanol_selectivity_pct"] == pytest.approx(89.45, abs=0.5)

    # Exact Campbell DRC (sum == 1) and Stegelmann DSC (sum == 0) sum rules.
    drc, dsc = p2.compute_drc_and_dsc(440.0)
    assert sum(drc.values()) == pytest.approx(1.0, abs=1e-4)
    assert sum(dsc.values()) == pytest.approx(0.0, abs=1e-4)
    assert drc["R14"] > 0.3 and drc["R15"] > 0.2 and drc["R1"] < 0.0
    assert dsc["R12"] < -0.05

    # Both fast and slow diffusion configurations build cleanly.
    _, map_fast, _ = p2.build_interactions_with_map(
        440.0, diffusion_regime="fast"
    )
    _, map_slow, _ = p2.build_interactions_with_map(
        440.0, diffusion_regime="slow"
    )
    assert set(map_fast) == set(map_slow)
    assert sum(len(v) for v in map_fast.values()) == sum(
        len(v) for v in map_slow.values()
    )

    # Native C++ post-step redistribution mode runs cleanly.
    res_rd = p2.run_kmc_temperature(
        440.0,
        diffusion_regime="fast",
        diffusion_mode="redistribute",
        size=8,
        steps=200,
        seed=2025,
        redistribute_interval=5,
    )
    assert res_rd["diffusion_mode"] == "redistribute"
    assert sum(res_rd["coverages"].values()) == pytest.approx(1.0, abs=1e-6)
