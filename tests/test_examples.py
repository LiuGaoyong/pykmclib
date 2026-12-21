"""The scripts and the Hydra configurations in ``examples/`` run.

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
}

# Example -> overrides that shrink the model of its Hydra configuration.
CONFIGURATIONS = {
    "ising": ["model.configuration.size=10", "control.analysis_interval=100"],
    "diffusion_3d": ["model.configuration.size=4"],
    "zgb": ["model.configuration.size=8"],
    "ruo2_co_oxidation": [
        "model.configuration.cells_across=4",
        "model.configuration.cells_along=4",
    ],
    "co_induced_clustering": ["model.configuration.size=8"],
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
            f"model={name}",
            "control.number_of_steps=300",
            "control.dump_interval=300",
            f"hydra.run.dir={tmp_path.as_posix()}",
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
