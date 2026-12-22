"""Three-dimensional diffusion of oxygen vacancies in a fluorite type oxide.

Adapted from the third example of the KMCLib manual.  The lattice has two sites
per cell: an oxygen site, occupied by an oxygen ion ("O") or a vacancy ("V"),
and a metal site, which is occupied by a metal ion ("M") or a dopant ("D") or
is empty ("E").  Only the oxygen sub-lattice is mobile: a vacancy swaps place
with an oxygen ion on one of its six neighbouring oxygen sites.

Three choices make the mean square displacement (MSD) of the vacancies behave
differently along each axis:

* x: the lattice is not periodic, so the vacancies are confined between two
  reflecting walls (an inert wall layer "W" at x = 0 ensures every active
  oxygen layer x = 1..size has a complete 8-fold metal coordination shell so no
  vacancies are trapped at the x = 0 boundary);
* y: periodic and unbiased, ordinary correlated tracer diffusion;
* z: periodic, with hops down faster than hops up, so the vacancies drift.

Run it with::

    python diffusion_3d.py            # about 30 s
    python diffusion_3d.py --plot     # also writes a figure (needs matplotlib)

References:
  M. Leetmaa and N. V. Skorodumova, Comput. Phys. Commun. 185 (2014) 2340.
  K. Nakazato and K. Kitahara, Prog. Theor. Phys. 64 (1980) 2261.
  K. W. Kehr, R. Kutner and K. Binder, Phys. Rev. B 23 (1981) 4931.
  R. A. Tahir-Kheli and R. J. Elliott, Phys. Rev. B 27 (1983) 844.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from pykmclib import (
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    OnTheFlyMSD,
)

# The distance between neighbouring oxygen sites, in Angstrom.
LATTICE_CONSTANT = 2.782
# The index of the oxygen site among the basis points of the cell.
OXYGEN_SITE = 0
# Exact Bardeen-Herring single-vacancy correlation limit for the simple-cubic
# lattice (Compaan & Haven 1956; Nakazato & Kitahara 1980).
SC_VACANCY_LIMIT_F0 = 0.653109


def sc_correlation_factor(concentration):
    """Simple-cubic lattice-gas tracer correlation factor ``f_SC(c)``.

    Uses the closed-form Nakazato & Kitahara (1980) / Tahir-Kheli & Elliott
    (1983) expression, which is exact in both the dilute (``c -> 0``, ``f = 1``)
    and dense (``c -> 1``, ``f = 0.653109``) limits and agrees with the Monte
    Carlo simulations of Kehr, Kutner & Binder (1981) to within ~1% across
    ``0 <= c <= 1`` (giving ``f_SC(0.4) = 0.883``).
    """
    c = float(concentration)
    if not 0.0 <= c <= 1.0:
        raise ValueError(f"concentration must lie in [0, 1], got {c}")
    return 1.0 / (
        1.0
        + (2.0 * c / (2.0 - c))
        * (1.0 - SC_VACANCY_LIMIT_F0)
        / (2.0 * SC_VACANCY_LIMIT_F0)
    )


def build_configuration(
    size=12, vacancy_fraction=0.4, dopant_fraction=0.4, seed=1
):
    """A fluorite slab with ``size``^3 active cells and random vacancies/dopants.

    :param size: number of active cells along each axis (must be even >= 4 so
        the alternating metal sublattice matches across the periodic y/z faces).
    :param vacancy_fraction: fraction of the active oxygen sites that are vacant.
    :param dopant_fraction: fraction of the occupied metal ions replaced by dopants.
    """
    if size < 4 or size % 2 != 0:
        raise ValueError(
            f"size must be an even integer >= 4 to keep the fluorite metal "
            f"sublattice periodic along y and z with distinct neighbours (got {size})"
        )
    if not 0.0 < float(vacancy_fraction) < 1.0:
        raise ValueError(
            f"vacancy_fraction must lie in (0, 1), got {vacancy_fraction}"
        )
    if not 0.0 <= float(dopant_fraction) <= 1.0:
        raise ValueError(
            f"dopant_fraction must lie in [0, 1], got {dopant_fraction}"
        )

    unit_cell = KMCUnitCell(
        cell_vectors=LATTICE_CONSTANT * np.eye(3),
        # Positions within the cell, in units of the cell vectors: the oxygen
        # site and the metal site.
        basis_points=[[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
    )
    # The metal basis point sits at (+0.5, +0.5, +0.5), at distance sqrt(3)/2
    # (< 1.0) from its surrounding oxygen sites. Because a nearest-neighbour
    # oxygen hop has match radius 1.0, an active oxygen site at x = 0 would miss
    # its four x = -0.5 metal neighbours on a non-periodic x axis and match zero
    # processes, acting as a one-way vacancy trap. Padding x = 0 with an inert
    # wall layer ("W") gives every active layer x = 1..size a full, symmetric
    # 8-fold metal shell and exact reflecting walls at both x = 1 and x = size.
    lattice = KMCLattice(
        unit_cell=unit_cell,
        repetitions=(size + 1, size, size),
        periodic=(False, True, True),
    )

    cells = np.indices((size + 1, size, size)).reshape(3, -1).T
    active = cells[:, 0] >= 1
    active_indices = np.flatnonzero(active)
    rng = np.random.default_rng(seed)

    oxygen = np.full(len(cells), "W", dtype=object)
    oxygen[active_indices] = "O"
    n_vacancies = round(vacancy_fraction * len(active_indices))
    if not 0 < n_vacancies < len(active_indices):
        raise ValueError(
            f"vacancy_fraction={vacancy_fraction} yields {n_vacancies} vacancies "
            f"on {len(active_indices)} active sites; at least one vacancy and one "
            "oxygen ion are required"
        )
    oxygen[rng.choice(active_indices, size=n_vacancies, replace=False)] = "V"

    # In this primitive cell of the oxygen sub-lattice only every second metal
    # site exists (checkerboard pattern across all layers, including x = 0 so
    # x = 1 sees the proper metal sublattice on its -x side).
    metal = np.where(cells.sum(axis=1) % 2 == 0, "M", "E").astype(object)
    occupied = np.flatnonzero(metal == "M")
    n_dopants = int(dopant_fraction * len(occupied))
    metal[rng.choice(occupied, size=n_dopants, replace=False)] = "D"

    # The types are listed cell by cell, and within a cell basis point by basis
    # point.
    types = np.column_stack([oxygen, metal]).ravel().tolist()
    return KMCConfiguration(
        lattice=lattice,
        types=types,
        possible_types=["E", "M", "D", "O", "V", "W"],
    )


def build_interactions(
    rate_constant=1.0, rate_constant_up=0.9, rate_constant_down=1.1
):
    """Six processes: a vacancy swaps place with a neighbouring oxygen ion."""
    for name, val in (
        ("rate_constant", rate_constant),
        ("rate_constant_up", rate_constant_up),
        ("rate_constant_down", rate_constant_down),
    ):
        if float(val) <= 0.0:
            raise ValueError(f"{name} must be positive, got {val}")
    rate_constants = {
        (1.0, 0.0, 0.0): rate_constant,
        (-1.0, 0.0, 0.0): rate_constant,
        (0.0, 1.0, 0.0): rate_constant,
        (0.0, -1.0, 0.0): rate_constant,
        (0.0, 0.0, 1.0): rate_constant_up,
        (0.0, 0.0, -1.0): rate_constant_down,
    }
    processes = [
        KMCProcess(
            coordinates=[[0.0, 0.0, 0.0], list(direction)],
            elements_before=["V", "O"],
            elements_after=["O", "V"],
            # The process is only tried on oxygen sites.
            basis_sites=[OXYGEN_SITE],
            rate_constant=float(rate),
        )
        for direction, rate in rate_constants.items()
    ]
    return KMCInteractions(processes=processes, implicit_wildcards=True)


def slope(times, values):
    """The slope of a line through the points (``nan`` for fewer than two)."""
    if len(times) < 2:
        return float("nan")
    return float(np.polyfit(times, values, 1)[0])


def plot(msd, filename):
    try:
        import matplotlib
    except ImportError:
        print("matplotlib is not installed, no figure was written.")
        return
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cutoff = msd.safeCutoff()
    times = msd.timeSteps()[:cutoff]
    figure, axes = plt.subplots(figsize=(5.0, 3.6), dpi=110)
    labels = [
        "x: confined by walls",
        "y: free diffusion",
        "z: diffusion with drift",
    ]
    for index, label in enumerate(labels):
        axes.errorbar(
            times,
            msd.results()[index][:cutoff],
            yerr=msd.stdDev()[index][:cutoff],
            fmt=".-",
            ms=3,
            lw=0.8,
            label=label,
        )
    axes.set_xlabel("time lag")
    axes.set_ylabel(r"MSD of the vacancies ($\mathrm{\AA}^2$)")
    axes.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(filename)
    plt.close(figure)
    print(f"Figure written to {filename}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--size",
        type=int,
        default=12,
        help="number of active cells along each axis, even >= 4 (default: %(default)s)",
    )
    parser.add_argument(
        "--steps",
        type=int,
        default=500_000,
        help="number of kMC steps (default: %(default)s)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=2014,
        help="seed of the random number generator",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "output",
    )
    parser.add_argument(
        "--plot",
        action="store_true",
        help="write a figure of the MSD (needs matplotlib)",
    )
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    vacancy_fraction = 0.4
    rate_constant, rate_constant_up, rate_constant_down = 1.0, 0.9, 1.1
    configuration = build_configuration(
        size=args.size, vacancy_fraction=vacancy_fraction, seed=args.seed
    )
    interactions = build_interactions(
        rate_constant, rate_constant_up, rate_constant_down
    )
    model = KMCLatticeModel(
        configuration=configuration, interactions=interactions
    )

    # Track every particle of type "V". Each vacancy keeps its last 200
    # positions.
    msd = OnTheFlyMSD(
        history_steps=200, n_bins=100, t_max=100.0, track_type="V"
    )
    control_parameters = KMCControlParameters(
        number_of_steps=args.steps,
        dump_interval=max(1, args.steps // 10),
        analysis_interval=1,
        seed=args.seed,
    )
    model.run(control_parameters=control_parameters, analysis=[msd])

    with (args.output_dir / "msd.data").open("w", encoding="utf-8") as stream:
        msd.printResults(stream)

    # Only the bins below the "safe cutoff" have seen the full history buffer.
    cutoff = msd.safeCutoff()
    times = msd.timeSteps()[:cutoff]
    msd_x, msd_y, msd_z = (msd.results()[index][:cutoff] for index in range(3))
    third = cutoff // 3

    print()
    print(f"Results written to {args.output_dir}")
    if third < 2:
        print("Not enough data to analyse the MSD, run more steps.")
        return 0
    print(
        f"MSD of the vacancies, time lags up to {times[-1]:.1f};"
        " slopes in A^2 per unit time"
    )
    print("  direction    short lags    long lags    ratio    expected")
    expectations = ["< 1, confined", "= 1, diffusion", "> 1, drift"]
    for axis, values, expected in zip(
        "xyz", (msd_x, msd_y, msd_z), expectations, strict=True
    ):
        early = slope(times[:third], values[:third])
        late = slope(times[cutoff - third :], values[cutoff - third :])
        ratio = late / early if early else float("nan")
        print(
            f"  {axis}          {early:10.2f}   {late:10.2f}   {ratio:6.2f}"
            f"    {expected}"
        )

    # Mean-field blocking factor (1 - c) gives the exact ASEP collective drift
    # along z, while tracer self-diffusion along y is further reduced by the
    # simple-cubic correlation factor f_SC(c) (Nakazato & Kitahara 1980; Kehr
    # et al. 1981). Use the exact realized vacancy concentration on the active
    # sublattice.
    actual_c = configuration.type_counts()["V"] / float(args.size**3)
    blocking = 1.0 - actual_c
    f_sc = sc_correlation_factor(actual_c)
    uncorrelated_slope = 2.0 * rate_constant * LATTICE_CONSTANT**2 * blocking
    correlated_slope = uncorrelated_slope * f_sc
    drift_estimate = (
        (rate_constant_down - rate_constant_up) * LATTICE_CONSTANT * blocking
    )
    # The drift adds (velocity * time)^2 to the MSD along z, compared to the
    # unbiased y direction.
    drift = float(
        np.sqrt(max(0.0, np.sum(times**2 * (msd_z - msd_y)) / np.sum(times**4)))
    )
    print(
        f"Slope along y:          {slope(times, msd_y):6.2f} A^2 per unit time"
        f" (bulk correlated theory: {correlated_slope:.2f}, f_SC={f_sc:.3f};"
        f" uncorrelated: {uncorrelated_slope:.2f})"
    )
    print(
        f"Drift velocity along z: {drift:6.3f} A per unit time"
        f" (exact ASEP: {drift_estimate:.3f})"
    )

    if args.plot:
        plot(msd, args.output_dir / "diffusion_3d.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
