"""CO-induced formation of Cu clusters on Cu(111) by ejection of step atoms.

A reduced single-sublattice version of the kinetic Monte Carlo case study of
L. Xu et al., Science 380 (2023) 70 (supplementary materials, "Kinetic Monte
Carlo Simulations").  Exposed to CO, kink atoms of a stepped Cu surface detach
from the step, diffuse over the (111) terrace and aggregate into clusters that
CO decorates; those clusters are the active sites of the paper.

The lattice holds the fcc hollow sites of a Cu(111) terrace.  A site is empty
("E") or carries a Cu adatom without ("Cu") or with ("CuCO") a CO molecule on
top.  The processes are

* ejection: a CO-covered atom of the step edge, which is not represented
  explicitly, appears on an empty site.  The flux stops once 25 % of a
  monolayer has been ejected, the proportion of step to terrace atoms of the
  Cu(874) surface of the paper;
* hops of adatoms to neighbouring empty sites;
* CO adsorption on and desorption from adatoms.

A rate calculator derives every rate from four terms of the cluster expansion
of the paper (Table S2, Fig. S6A):

* Fig. 5  (Cu-Cu 1NN pair):                    -0.22 eV;
* Fig. 6  (CuCO on-site):                      -1.93 eV;
* Fig. 19 (CuCO-CuCO 1NN pair):                +0.30 eV;
* Fig. 21 (CuCO adjacent to an empty 1NN):     +0.17 eV (6 around an isolated CuCO).

Rewriting the CuCO-empty interaction (Fig. 21) in terms of occupied neighbours
yields an exact equivalent pair Hamiltonian on the single hollow sublattice:

* isolated CO binding to an adatom:  -1.93 + 6 * 0.17 = -0.91 eV;
* effective Cu-Cu pair:              -0.22 eV;
* effective Cu-CuCO pair:            -0.17 eV;
* effective CuCO-CuCO pair:          -2 * 0.17 + 0.30 = -0.04 eV.

Because every effective pair energy is non-positive, the initial-state
detachment barrier never clamps at zero and every hop transition satisfies
exact detailed balance to machine precision.  At the same time, CO binding is
strongest on isolated or low-coordinated rim adatoms (-0.91 eV vs -0.61 eV for
a 6-coordinated interior Cu atom surrounded by bare Cu, and weaker still next
to other CuCO), so growing clusters spontaneously develop a bare Cu core with
CO decorating the periphery, reproducing the qualitative morphology and
CO/adatom stoichiometry of the paper.

Run it with::

    python co_induced_clustering.py            # about 1 s
    python co_induced_clustering.py --plot     # also writes a figure
    python co_induced_clustering.py --ejection-barrier 0.35   # the DFT value

Reference:
  L. Xu, K. G. Papanikolaou, B. A. J. Lechner, L. Je, G. A. Somorjai,
  M. Salmeron and M. Mavrikakis, Science 380 (2023) 70.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

from pykmclib import (
    KMCAnalysisPlugin,
    KMCBreakerPlugin,
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    MPICommons,
    TimeLimitBreaker,
)
from pykmclib.core.backend._backend import Configuration as _ExtConfiguration

# Physical constants.
BOLTZMANN_EV = 8.617333262e-5  # eV / K
BOLTZMANN_J = 1.380649e-23  # J / K
PLANCK_J = 6.62607015e-34  # J s
ATOMIC_MASS = 1.66053907e-27  # kg
TORR = 133.322  # Pa

# Cu(111): the distance between neighbouring atoms from the PBE lattice
# constant of the paper (3.638 A), and the area per surface atom.
NEIGHBOUR_DISTANCE = 3.638 / math.sqrt(2.0)  # Angstrom
SITE_AREA = math.sqrt(3.0) / 2.0 * NEIGHBOUR_DISTANCE**2 * 1.0e-20  # m^2
# CO: mass (atomic units), rotational temperature (K), symmetry number,
# vibrational temperature (K).
CO_MASS, CO_ROTATION, CO_SYMMETRY, CO_VIBRATION = 28.010, 2.779, 1, 3122.0

SPECIES = ("E", "Cu", "CuCO")
STEP_FRACTION = 0.25  # step atoms that can be ejected, per terrace atom

# Raw cluster-expansion ECIs from Xu et al. (2023), Table S2 and Fig. S6A (eV).
FIG_5_CU_CU = -0.22
FIG_6_CUCO_ONSITE = -1.93
FIG_19_CUCO_CUCO = +0.30
FIG_21_CUCO_EMPTY = +0.17

# Exact single-sublattice reduction of Table S2 Figures 5, 6, 19 and 21.
# Each isolated CuCO has 6 empty nearest neighbours (6 * +0.17 eV); occupying a
# neighbour with Cu removes one +0.17 eV penalty (-0.17 eV effective pair), and
# occupying it with CuCO removes two +0.17 eV penalties while adding Fig. 19
# (+0.30 eV), giving -0.04 eV.
CO_ON_ADATOM = FIG_6_CUCO_ONSITE + 6.0 * FIG_21_CUCO_EMPTY  # -0.91 eV
PAIR = {
    ("Cu", "Cu"): FIG_5_CU_CU,  # -0.22 eV
    ("Cu", "CuCO"): -FIG_21_CUCO_EMPTY,  # -0.17 eV
    ("CuCO", "Cu"): -FIG_21_CUCO_EMPTY,  # -0.17 eV
    ("CuCO", "CuCO"): FIG_19_CUCO_CUCO - 2.0 * FIG_21_CUCO_EMPTY,  # -0.04 eV
}

DIFFUSION_BARRIER = 0.04  # hop of a free adatom (Fig. 4C)
EDGE_BARRIER = 0.15  # hop of an adatom along the edge of a cluster
EJECTION_BARRIER_DFT = 0.35
EJECTION_BARRIER_FITTED = 0.20

# Displacements to the six neighbouring sites, in units of the cell vectors.
NEIGHBOURS = ((1, 0), (0, 1), (-1, 0), (0, -1), (1, -1), (-1, 1))


def chemical_potential_co(temperature, pressure):
    """The chemical potential of CO gas in eV, relative to a molecule at rest.

    :param temperature: in K.
    :param pressure: in Pa.
    """
    if float(temperature) <= 0.0:
        raise ValueError(f"temperature must be positive, got {temperature}")
    if float(pressure) <= 0.0:
        raise ValueError(f"pressure must be positive, got {pressure}")
    kt = BOLTZMANN_J * temperature
    mass = CO_MASS * ATOMIC_MASS
    wavelength = PLANCK_J / math.sqrt(2.0 * math.pi * mass * kt)
    translation = kt / (pressure * wavelength**3)
    rotation = temperature / (CO_SYMMETRY * CO_ROTATION)
    vibration = 1.0 / (1.0 - math.exp(-CO_VIBRATION / temperature))
    return (
        -BOLTZMANN_EV
        * temperature
        * math.log(translation * rotation * vibration)
    )


def impingement_rate(temperature, pressure):
    """CO molecules hitting one site per second (kinetic theory of gases)."""
    mass = CO_MASS * ATOMIC_MASS
    return (
        pressure
        * SITE_AREA
        / math.sqrt(2.0 * math.pi * mass * BOLTZMANN_J * temperature)
    )


def build_configuration(size=30):
    """The fcc hollow sites of a ``size`` x ``size`` Cu(111) terrace, empty."""
    if size < 3:
        raise ValueError(
            f"size must be >= 3 so periodic nearest neighbours are distinct (got {size})"
        )
    a = NEIGHBOUR_DISTANCE
    unit_cell = KMCUnitCell(
        cell_vectors=[
            [a, 0.0, 0.0],
            [a / 2.0, a * math.sqrt(3.0) / 2.0, 0.0],
            [0.0, 0.0, 10.0],
        ],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=unit_cell,
        repetitions=(size, size, 1),
        periodic=(True, True, False),
    )
    return KMCConfiguration(
        lattice=lattice,
        types=["E"] * (size * size),
        possible_types=list(SPECIES),
    )


def process_table():
    """All processes as rows ``(kind, coordinates, before, after)``.

    The rate constants given to ``KMCProcess`` are placeholders: the rate
    calculator computes the actual rates.
    """
    origin = (0.0, 0.0)
    rows = [
        ("ejection", (origin,), ["E"], ["CuCO"]),
        ("adsorption", (origin,), ["Cu"], ["CuCO"]),
        ("desorption", (origin,), ["CuCO"], ["Cu"]),
    ]
    for species in ("Cu", "CuCO"):
        for neighbour in NEIGHBOURS:
            rows.append(
                ("hop", (origin, neighbour), [species, "E"], ["E", species])
            )
    return rows


def process_kinds(ejection=True):
    """The kind of every process, in the order of ``build_interactions``."""
    return [
        row[0] for row in process_table() if ejection or row[0] != "ejection"
    ]


def build_interactions(ejection=True):
    """The processes of the model; their rates come from the rate calculator.

    :param ejection: whether step atoms can still be ejected.  The rate
                     calculator has to be built with the same choice.
    """
    processes = []
    for kind, coordinates, before, after in process_table():
        if kind == "ejection" and not ejection:
            continue
        processes.append(
            KMCProcess(
                coordinates=[[float(x), float(y), 0.0] for x, y in coordinates],
                elements_before=before,
                elements_after=after,
                basis_sites=[0],
                rate_constant=1.0,
            )
        )
    return KMCInteractions(processes=processes, implicit_wildcards=True)


class ClusteringRateCalculator(KMCRateCalculatorPlugin):
    """Rates from the reduced 4-term Table S2 cluster expansion.

    Every effective pair energy in :data:`PAIR` is non-positive, so the
    detachment energy ``kept - binding_energy(initial)`` is always non-negative
    and never clamps at zero.  Every hop and every CO adsorption/desorption
    transition therefore satisfies exact detailed balance to machine precision.

    The class attributes are the parameters: the ``pykmclib`` command can
    override them directly in YAML or on the command line via ``_class_``.
    """

    temperature = 298.0  # K
    pressure = 0.3 * TORR  # Pa
    ejection = True  # as given to build_interactions
    ejection_barrier = EJECTION_BARRIER_FITTED  # eV
    # Attempt frequency of hops and ejections.  The physical value, about
    # 1e13 per second, would make a free adatom hop 1e12 times per second,
    # 1e7 times more often than CO arrives on a site; like the paper, the
    # simulation uses a much smaller value.  Every barrier is unchanged, so
    # the equilibrium between any two states is unchanged as well.
    attempt_frequency = 1.0e8  # per second
    # Effective vibrational partition function of adsorbed CO entering the
    # desorption rate.
    adsorbed_co_partition_function = 10.0

    def initialize(self):
        if float(self.temperature) <= 0.0:
            raise ValueError(
                f"temperature must be positive, got {self.temperature}"
            )
        if float(self.pressure) <= 0.0:
            raise ValueError(f"pressure must be positive, got {self.pressure}")
        if float(self.attempt_frequency) <= 0.0:
            raise ValueError(
                f"attempt_frequency must be positive, got {self.attempt_frequency}"
            )
        if float(self.adsorbed_co_partition_function) <= 0.0:
            raise ValueError(
                "adsorbed_co_partition_function must be positive, "
                f"got {self.adsorbed_co_partition_function}"
            )
        self.kt = BOLTZMANN_EV * self.temperature
        self.k_ads = impingement_rate(self.temperature, self.pressure)
        self.mu_co = chemical_potential_co(self.temperature, self.pressure)
        # The step atoms eject at this rate each; their flux is spread over
        # the terrace sites, STEP_FRACTION of which they can fill.
        ejection = self.attempt_frequency * math.exp(
            -self.ejection_barrier / self.kt
        )
        self.k_eject = STEP_FRACTION * ejection
        self.kinds = process_kinds(self.ejection)
        self._regions = {}

    def cutoff(self):
        # Every energy involves the neighbours of the site only.  The backend
        # measures distances in units of the cell vectors as if they were
        # orthogonal; the six neighbours are within sqrt(2) of the site.
        return 1.5

    def cacheRates(self):
        # The rate depends on the local environment only.
        return True

    def neighbours(self, process_number, coords):
        """The neighbour lists of the region of a process, and the hop target.

        The region around a site is the same wherever the process happens, so
        this is worked out once per process.

        :returns: ``(neighbours, target)``: for every site of the region the
                  indices of its neighbours, and the index of the site a hop
                  leads to (``None`` for the other processes).
        """
        if process_number not in self._regions:
            a = NEIGHBOUR_DISTANCE
            cell = np.array([[a, 0.0], [a / 2.0, a * math.sqrt(3.0) / 2.0]])
            cartesian = coords[:, :2] @ cell
            distance = np.linalg.norm(
                cartesian[:, None, :] - cartesian[None, :, :], axis=2
            )
            neighbours = [
                np.flatnonzero(np.abs(row - a) < 1e-3 * a).tolist()
                for row in distance
            ]

            rows = [
                row
                for row in process_table()
                if self.ejection or row[0] != "ejection"
            ]
            coordinates = rows[process_number][1]
            target = None
            if len(coordinates) > 1:
                (target,) = np.flatnonzero(
                    np.all(
                        np.abs(coords[:, :2] - coordinates[1]) < 1e-6, axis=1
                    )
                )
                target = int(target)
            self._regions[process_number] = (neighbours, target)
        return self._regions[process_number]

    @staticmethod
    def binding_energy(types, neighbours):
        """The energy of the adatom on site 0, relative to the atom alone."""
        return sum(
            PAIR[types[0], types[j]] for j in neighbours[0] if types[j] != "E"
        )

    @staticmethod
    def kept_bonds(types, neighbours, target):
        """The energy of the bonds an adatom keeps while hopping to ``target``.

        The two sites are neighbours of each other; the atom stays bonded to
        the occupied sites that neighbour both.
        """
        shared = [
            j
            for j in neighbours[0]
            if j in neighbours[target] and types[j] != "E"
        ]
        return sum(PAIR[types[0], types[j]] for j in shared), len(shared)

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ):
        kind = self.kinds[process_number]
        if kind == "ejection":
            return self.k_eject
        if kind == "adsorption":
            return self.k_ads

        neighbours, target = self.neighbours(process_number, coords)
        if kind == "desorption":
            # Detailed balance with adsorption: the equilibrium constant of
            # adsorption is q exp(-(E_ads - mu) / kT), where E_ads is the
            # energy of the site with CO minus the energy without.
            e_ads = CO_ON_ADATOM + self.binding_energy(types_before, neighbours)
            e_ads -= self.binding_energy(types_after, neighbours)
            equilibrium = self.adsorbed_co_partition_function * math.exp(
                -(e_ads - self.mu_co) / self.kt
            )
            return self.k_ads / equilibrium

        # Initial-state detachment barrier minus bonds shared by origin and
        # target. Because every entry in PAIR is <= 0, `kept - binding >= 0`
        # holds unconditionally (the max guards only against -1e-16 roundoff),
        # so forward/backward hop rates satisfy exact detailed balance:
        #   k_fwd / k_bwd = exp(-(E_after - E_before) / kT).
        kept, shared = self.kept_bonds(types_before, neighbours, target)
        barrier = EDGE_BARRIER if shared else DIFFUSION_BARRIER
        detach = max(0.0, kept - self.binding_energy(types_before, neighbours))
        return self.attempt_frequency * math.exp(-(barrier + detach) / self.kt)


def rate_calculator(**parameters):
    """A ``ClusteringRateCalculator`` class with custom parameters."""
    return ClusteringRateCalculator.configured(**parameters)


class ReservoirEmpty(KMCBreakerPlugin):
    """Stop the run once the step edge has nothing left to eject."""

    def __init__(self, step_fraction=STEP_FRACTION):
        super().__init__()
        self.step_fraction = float(step_fraction)
        self._cpp_config = None
        self._idx_cu = -1
        self._idx_cuco = -1
        self._target_atoms = 0.0

    def setup(self, step, time, configuration):
        cpp_config = configuration._backend()
        self._cpp_config = (
            cpp_config if isinstance(cpp_config, _ExtConfiguration) else None
        )
        possible = configuration.possibleTypes()
        self._idx_cu = int(possible["Cu"])
        self._idx_cuco = int(possible["CuCO"])
        self._target_atoms = self.step_fraction * len(configuration)

    def evaluate(self, step, time, configuration):
        if self._cpp_config is not None:
            counts = _ExtConfiguration.particlesPerType(self._cpp_config)
            adatoms = counts[self._idx_cu] + counts[self._idx_cuco]
        else:
            counts = configuration.type_counts()
            adatoms = counts["Cu"] + counts["CuCO"]
        return adatoms >= self._target_atoms

    def interval(self):
        return 10


def label_clusters(grid):
    """Label connected clusters of neighbouring adatoms on the periodic lattice.

    All nearest-neighbour adatom pairs (Cu-Cu, Cu-CuCO and CuCO-CuCO) are
    attractively bound in the reduced Table S2 Hamiltonian, matching the
    coordination definition used by :func:`describe`.

    Uses an O(N_occ) periodic breadth-first search over occupied sites.

    :param grid: a ``rows`` x ``cols`` array of types.
    :returns: an integer array with one label per cluster and -1 elsewhere.
    """
    rows, cols = grid.shape
    occupied = grid != "E"
    labels = np.full((rows, cols), -1, dtype=np.int32)
    occ_i, occ_j = np.nonzero(occupied)
    next_label = 0
    for start_i, start_j in zip(occ_i.tolist(), occ_j.tolist(), strict=True):
        if labels[start_i, start_j] >= 0:
            continue
        labels[start_i, start_j] = next_label
        stack = [(start_i, start_j)]
        while stack:
            ci, cj = stack.pop()
            for di, dj in NEIGHBOURS:
                ni = (ci + di) % rows
                nj = (cj + dj) % cols
                if occupied[ni, nj] and labels[ni, nj] < 0:
                    labels[ni, nj] = next_label
                    stack.append((ni, nj))
        next_label += 1
    return labels


class ClusterStatistics(KMCAnalysisPlugin):
    """Follow the ejected atoms, the clusters they form and the CO on them.

    :param interval: look at the configuration every this many steps.
    :param time_offset: added to the simulation time (for a continued run).
    """

    def __init__(self, interval=200, time_offset=0.0):
        super().__init__()
        self.interval = max(1, int(interval))
        self.time_offset = float(time_offset)
        self.times = []
        self.ejected = []  # per terrace atom
        self.co_per_adatom = []  # theta_CO*,clusters of the paper
        self.clusters = []
        self.largest = []
        self.trimers = []
        self.snapshots = []  # (time, grid of types)

    @staticmethod
    def grid(configuration):
        if hasattr(configuration, "types_grid"):
            return configuration.types_grid()[..., 0, 0]
        na, nb, _ = configuration.cellRepetitions()
        return np.array(configuration.types()).reshape(na, nb)

    def record(self, time, configuration):
        """Force recording one sample regardless of ``self.interval``."""
        grid = self.grid(configuration)
        occupied = grid != "E"
        ejected = int(occupied.sum())
        labels = label_clusters(grid)
        self.sizes = np.unique(labels[labels >= 0], return_counts=True)[1]

        self.times.append(time + self.time_offset)
        self.ejected.append(ejected / grid.size)
        self.co_per_adatom.append(
            np.sum(grid == "CuCO") / ejected if ejected else float("nan")
        )
        self.clusters.append(len(self.sizes))
        self.largest.append(int(self.sizes.max()) if len(self.sizes) else 0)
        self.trimers.append(int(np.sum(self.sizes == 3)))
        self.last_grid = grid

    def setup(self, step, time, configuration):
        current_time = time + self.time_offset
        if self.times and self.times[-1] == current_time:
            return
        self.record(time, configuration)

    def registerStep(self, step, time, configuration):
        if step % self.interval:
            return
        self.record(time, configuration)

    def printResults(self, stream=sys.stdout):
        if not MPICommons.isMaster():
            return
        names = (
            "time (s)",
            "ejected (ML)",
            "CO per adatom",
            "clusters",
            "largest",
            "trimers",
        )
        stream.write(" ".join(f"{name:>15s}" for name in names) + "\n")
        rows = zip(
            self.times,
            self.ejected,
            self.co_per_adatom,
            self.clusters,
            self.largest,
            self.trimers,
            strict=True,
        )
        for time, ejected, co, clusters, largest, trimers in rows:
            stream.write(
                f"{time:15.6e} {ejected:15.4f} {co:15.4f}"
                f" {clusters:15d} {largest:15d} {trimers:15d}\n"
            )


def simulate(
    size=30,
    ejection_barrier=EJECTION_BARRIER_FITTED,
    relaxation=1.0,
    seed=1,
    interval=200,
    quiet=True,
):
    """Eject the step atoms, then let the surface relax.

    The relaxation lasts ``relaxation`` times as long as the ejection.

    :returns: the ``ClusterStatistics`` of the whole simulation and the
              snapshots ``[(time, grid), ...]`` taken when a third and two
              thirds of the step atoms were ejected, at the end of the
              ejection and at the end of the relaxation.
    """
    if float(relaxation) < 0.0:
        raise ValueError(f"relaxation must be non-negative, got {relaxation}")
    configuration = build_configuration(size)
    statistics = ClusterStatistics(interval=interval)
    snapshots = []

    class Snapshots(KMCBreakerPlugin):
        """Not a breaker: a cheap way to look at the configuration regularly."""

        def __init__(self, thresholds):
            super().__init__()
            self.thresholds = list(thresholds)
            self._cpp_config = None
            self._idx_cu = -1
            self._idx_cuco = -1
            self._n_sites = 1

        def setup(self, step, time, configuration):
            cpp_config = configuration._backend()
            self._cpp_config = (
                cpp_config
                if isinstance(cpp_config, _ExtConfiguration)
                else None
            )
            possible = configuration.possibleTypes()
            self._idx_cu = int(possible["Cu"])
            self._idx_cuco = int(possible["CuCO"])
            self._n_sites = len(configuration)

        def evaluate(self, step, time, configuration):
            if self._cpp_config is not None:
                counts = _ExtConfiguration.particlesPerType(self._cpp_config)
                adatoms = counts[self._idx_cu] + counts[self._idx_cuco]
            else:
                counts = configuration.type_counts()
                adatoms = counts["Cu"] + counts["CuCO"]
            ejected = adatoms / float(self._n_sites)
            while self.thresholds and ejected >= self.thresholds[0]:
                self.thresholds.pop(0)
                snapshots.append(
                    (
                        time + statistics.time_offset,
                        ClusterStatistics.grid(configuration),
                    )
                )
            return False

        def interval(self):
            return 10

    def run(model, breakers, seed):
        # A breaker ends the run; the number of steps is only an upper bound.
        control = KMCControlParameters(
            number_of_steps=50_000_000,
            dump_interval=50_000_000,
            analysis_interval=max(1, int(interval)),
            seed=seed,
        )
        model.run(
            control_parameters=control,
            analysis=[statistics],
            breakers=breakers,
            quiet=quiet,
        )

    # Stage 1: ejection until the step edge is exhausted. Place Snapshots
    # before ReservoirEmpty so thresholds crossed on the final step are always
    # captured before the breaker stops the loop.
    interactions = build_interactions(ejection=True)
    interactions.setRateCalculator(
        ClusteringRateCalculator,
        ejection=True,
        ejection_barrier=ejection_barrier,
    )
    model = KMCLatticeModel(
        configuration=configuration, interactions=interactions
    )
    thresholds = [STEP_FRACTION / 3.0, 2.0 * STEP_FRACTION / 3.0]
    snapshot_plugin = Snapshots(thresholds)
    run(model, breakers=[snapshot_plugin, ReservoirEmpty()], seed=seed)
    ejection_time = model.simulation_time
    statistics.record(ejection_time, configuration)
    ejection_grid = ClusterStatistics.grid(configuration)
    while len(snapshots) < 2:
        snapshots.append((ejection_time, ejection_grid))
    snapshots.append((ejection_time, ejection_grid))

    # Stage 2: the same configuration continues under a model without ejection.
    # A new model starts its clock at zero, hence the offset of the statistics.
    if float(relaxation) > 0.0 and ejection_time > 0.0:
        statistics.time_offset = ejection_time
        interactions = build_interactions(ejection=False)
        interactions.setRateCalculator(
            ClusteringRateCalculator,
            ejection=False,
            ejection_barrier=ejection_barrier,
        )
        model = KMCLatticeModel(
            configuration=configuration, interactions=interactions
        )
        relax_time = float(relaxation) * ejection_time
        run(
            model,
            breakers=[TimeLimitBreaker(relax_time, interval=10)],
            seed=seed + 1,
        )
        statistics.record(model.simulation_time, configuration)
        final_time = ejection_time + model.simulation_time
        snapshots.append((final_time, ClusterStatistics.grid(configuration)))
    else:
        snapshots.append((ejection_time, ejection_grid))
    return statistics, snapshots


def describe(grid):
    """Numbers about the clusters on a grid of types, for the report."""
    occupied = grid != "E"
    labels = label_clusters(grid)
    sizes = np.unique(labels[labels >= 0], return_counts=True)[1]
    size = grid.shape[0]
    coordination = sum(
        np.roll(occupied, shift=(di, dj), axis=(0, 1)) for di, dj in NEIGHBOURS
    )
    interior = occupied & (coordination == 6)
    periphery = occupied & ~interior
    with_co = grid == "CuCO"
    return {
        "atoms": int(occupied.sum()),
        "clusters": len(sizes),
        "sizes": np.sort(sizes)[::-1],
        "trimers": int(np.sum(sizes == 3)),
        "co_per_adatom": float(with_co.sum() / max(1, occupied.sum())),
        "co_on_periphery": float(
            np.sum(with_co & periphery) / max(1, periphery.sum())
        ),
        "co_on_interior": float(
            np.sum(with_co & interior) / max(1, interior.sum())
        ),
        "interior_fraction": float(interior.sum() / max(1, occupied.sum())),
        "size": size,
    }


def plot(statistics, snapshots, filename):
    try:
        import matplotlib
    except ImportError:
        print("matplotlib is not installed, no figure was written.")
        return
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(
        2, len(snapshots), figsize=(2.9 * len(snapshots), 6.0), dpi=110
    )
    max_t = max((t for t, _ in snapshots), default=0.0)
    if max_t >= 1.0e-3:
        time_scale, time_unit = 1.0e3, "ms"
    else:
        time_scale, time_unit = 1.0e6, "us"

    a1, a2 = np.array([1.0, 0.0]), np.array([0.5, math.sqrt(3.0) / 2.0])
    for axis, (time, grid) in zip(axes[0], snapshots, strict=True):
        n = grid.shape[0]
        i, j = np.indices((n, n))
        x = i * a1[0] + j * a2[0]
        y = i * a1[1] + j * a2[1]
        # Wrap the parallelogram into a rectangle: the picture is not skewed.
        x = np.mod(x, n)
        axis.scatter(x, y, s=4, color="0.9", marker="h", linewidths=0)
        for species, colour, label in (
            ("Cu", "tab:green", "Cu adatom"),
            ("CuCO", "tab:red", "CO-covered adatom"),
        ):
            chosen = grid == species
            axis.scatter(
                x[chosen],
                y[chosen],
                s=14,
                color=colour,
                marker="h",
                linewidths=0,
                label=label,
            )
        axis.set_aspect("equal")
        axis.set_xticks([])
        axis.set_yticks([])
        fmt = ".2f" if time_unit == "ms" else ".0f"
        axis.set_title(
            f"t = {time * time_scale:{fmt}} {time_unit}", fontsize=10
        )
    axes[0, 0].legend(
        frameon=False,
        fontsize=7,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.02),
        ncols=2,
    )

    for axis in axes[1]:
        axis.remove()
    axis = figure.add_subplot(2, 1, 2)
    times = np.array(statistics.times) * time_scale
    axis.plot(
        times,
        np.array(statistics.ejected) / STEP_FRACTION,
        label="fraction of the step atoms ejected",
    )
    axis.plot(times, statistics.co_per_adatom, label="CO per ejected atom")
    max_ejected = max(1, round(STEP_FRACTION * snapshots[-1][1].size))
    axis.plot(
        times,
        np.array(statistics.largest) / max_ejected,
        label="largest cluster / ejected atoms",
    )
    axis.axvline(snapshots[-2][0] * time_scale, color="k", ls="--", lw=0.8)
    axis.text(
        snapshots[-2][0] * time_scale,
        1.0,
        " step edge exhausted",
        fontsize=8,
        va="top",
    )
    axis.set_xlabel(
        f"time ({time_unit}, with the reduced attempt frequency of the model)"
    )
    axis.set_ylim(0.0, 1.05)
    axis.legend(frameon=False, fontsize=8, loc="center right")
    figure.tight_layout()
    figure.savefig(filename)
    plt.close(figure)
    print(f"Figure written to {filename}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--size",
        type=int,
        default=30,
        help="the terrace has size x size sites (default: %(default)s)",
    )
    parser.add_argument(
        "--ejection-barrier",
        type=float,
        default=EJECTION_BARRIER_FITTED,
        help="in eV (default: %(default)s, the value fitted in the paper; "
        f"DFT: {EJECTION_BARRIER_DFT})",
    )
    parser.add_argument(
        "--relaxation",
        type=float,
        default=1.0,
        help="after the ejection, run for this many times as long again "
        "(default: %(default)s)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=2023,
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
        help="write a figure with snapshots (needs matplotlib)",
    )
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    statistics, snapshots = simulate(
        size=args.size,
        ejection_barrier=args.ejection_barrier,
        relaxation=args.relaxation,
        seed=args.seed,
    )
    with (args.output_dir / "clusters.data").open(
        "w", encoding="utf-8"
    ) as stream:
        statistics.printResults(stream)
    np.savetxt(args.output_dir / "final.txt", snapshots[-1][1], fmt="%4s")

    print()
    print(f"Results written to {args.output_dir}")
    print(
        f"{args.size} x {args.size} sites,"
        f" ejection barrier {args.ejection_barrier} eV"
    )
    print(
        "                                   a third ejected"
        "   ejection done   relaxed"
    )
    rows = [
        describe(grid) for _, grid in (snapshots[0], snapshots[2], snapshots[3])
    ]
    for label, key, fmt in (
        ("ejected atoms", "atoms", "d"),
        ("clusters", "clusters", "d"),
        ("largest cluster", None, "d"),
        ("trimers", "trimers", "d"),
        ("CO per ejected atom", "co_per_adatom", ".2f"),
        ("CO on periphery atoms", "co_on_periphery", ".2f"),
        ("CO on interior atoms", "co_on_interior", ".2f"),
        ("interior atoms per atom", "interior_fraction", ".2f"),
    ):
        values = [
            (int(row["sizes"][0]) if len(row["sizes"]) else 0)
            if key is None
            else row[key]
            for row in rows
        ]
        print(
            f"  {label:32s}" + "".join(f"{value:>16{fmt}}" for value in values)
        )
    print(
        "  cluster sizes at the end: "
        + " ".join(str(s) for s in rows[-1]["sizes"][:12])
        + (" ..." if len(rows[-1]["sizes"]) > 12 else "")
    )
    print(
        "Paper: CO per ejected atom from 1.0 (small clusters) to 0.33 (large"
        " ones, CO on the periphery);"
    )
    print("       clusters of 20-50 atoms at the end, Cu3 present throughout.")

    if args.plot:
        plot(
            statistics, snapshots, args.output_dir / "co_induced_clustering.png"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
