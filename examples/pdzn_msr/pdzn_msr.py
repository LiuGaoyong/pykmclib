"""Methanol steam reforming (MSR) on PdZn(111): MF-MKM and pykmclib ads-kMC.

Reproduces the comparative kinetic study of methanol steam reforming on the
periodic hexagonal PdZn(111) surface from:

    Y. Jiang, Y. Huang, H. Guo, H. Zhu, and Z.-X. Chen,
    "Comparative simulations of methanol steam reforming on PdZn alloy using
    kinetic Monte Carlo and mean-field microkinetic model,"
    J. Chem. Phys. 161, 024701 (2024).
    DOI: https://doi.org/10.1063/5.0206139

Included capabilities
---------------------
1. Exact 28-step MSR reaction network (23 reversible surface reactions R1-R23
   and 5 adsorption/desorption steps R24-R28) on 16 surface states ("E" for
   vacancy ``*`` plus 15 adsorbates), with Hertz-Knudsen adsorption (Eq. 4)
   and TST desorption (Eq. 5).
2. Mean-field microkinetic model (MF-MKM) steady-state solver and analytical
   implicit-function Degree of Rate Control (DRC, Campbell 2017) calculator
   using pure NumPy (zero SciPy dependency).
3. ``pykmclib`` lattice kMC implementation supporting:
   - ``ads-kMC`` with equilibrium-preserving quasi-equilibrium scaling
     (preserving exact ``K = k_f / k_b`` for ``H2O*``, ``CH3OH*``, and ``R2``),
   - ``log-kMC`` logarithmic rate compression (Eq. 7, Guerrero & Wolf 2009),
   - ``--diffusion-mode hop`` (default): 100% native ``pykmclib`` C++ engine
     with explicit ``KMCProcess.hop`` diffusion and C++-fused
     ``TimeAveragedComposition`` / ``EventCounter``,
   - ``--diffusion-mode redistribute``: chunked 5% surface-species
     redistribution protocol matching Section II.C of Jiang et al. (2024).
4. Three-step ``ads-kMC`` scaling benchmark reproducing SI Table SI
   (``A + * <-> A* <-> B* -> B + *``).

Run from ``examples/pdzn_msr/``::

    python pdzn_msr.py --plot
    pykmclib --config-dir conf model=pdzn_msr
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from pykmclib import (
    EventCounter,
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    TimeAveragedComposition,
)

# Physical constants (SI).
KB = 1.380649e-23
PLANCK_H = 6.62607015e-34
EV_TO_J = 1.602176634e-19
AMU_TO_KG = 1.66053906660e-27
ATM_TO_PA = 101325.0

# Reaction conditions (Jiang et al. 2024, Section III.B: P = 1 atm, CH3OH:H2O = 1:2).
TOTAL_PRESSURE_ATM = 1.0
SITE_AREA_M2 = 1.0e-19
DEFAULT_TEMPERATURES: tuple[float, ...] = (423.0, 473.0, 523.0, 573.0, 623.0)

# 16 lattice states ("E" denotes an empty site "*" because "*" is KMCLib's wildcard).
SPECIES: tuple[str, ...] = (
    "E",
    "CH3OH",
    "CH3O",
    "CH2O",
    "CHO",
    "CO",
    "H2COOH",
    "H2COO",
    "HCOOH",
    "HCOO",
    "CO2",
    "H2O",
    "OH",
    "O",
    "H",
    "H2",
)
SPECIES_INDEX: dict[str, int] = {s: i for i, s in enumerate(SPECIES)}

# Six nearest-neighbor fractional vectors on a 2D hexagonal PdZn(111) lattice.
HEX_NEIGHBORS: tuple[tuple[float, float, float], ...] = (
    (1.0, 0.0, 0.0),
    (-1.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, -1.0, 0.0),
    (1.0, -1.0, 0.0),
    (-1.0, 1.0, 0.0),
)


@dataclass(frozen=True)
class SurfaceReaction:
    """One reversible bimolecular elementary step from Table I (JCP 2024)."""

    name: str
    reactants: tuple[str, str]
    products: tuple[str, str]
    dh_raw: float
    dh_zpe: float
    ea_raw: float
    ea_zpe: float
    a_fwd: float
    a_rev: float

    @property
    def eb_zpe(self) -> float:
        """ZPE-corrected reverse activation barrier (eV)."""
        return self.ea_zpe - self.dh_zpe

    @property
    def equation(self) -> str:
        """Readable chemical equation using ``*`` for empty sites."""
        lhs = " + ".join("*" if s == "E" else f"{s}*" for s in self.reactants)
        rhs = " + ".join("*" if s == "E" else f"{s}*" for s in self.products)
        return f"{lhs} <-> {rhs}"


@dataclass(frozen=True)
class AdsorptionSpec:
    """Adsorption/desorption parameters from Table I (R24-R28, JCP 2024)."""

    rxn_id: str
    species: str
    pressure_atm: float
    mass_amu: float
    e_ads_raw: float
    e_ads_sim: float
    e_ads_zpe: float
    theta_rot: float
    sigma: int
    site_area: float = SITE_AREA_M2


# Complete Table I of Jiang et al., J. Chem. Phys. 161, 024701 (2024).
SURFACE_REACTIONS: tuple[SurfaceReaction, ...] = (
    SurfaceReaction(
        "R1",
        ("CH3OH", "E"),
        ("CH3O", "H"),
        0.28,
        0.19,
        1.08,
        0.85,
        8.1e13,
        1.4e14,
    ),
    SurfaceReaction(
        "R2",
        ("CH3OH", "OH"),
        ("CH3O", "H2O"),
        0.05,
        0.04,
        0.09,
        0.01,
        8.9e13,
        7.9e10,
    ),
    SurfaceReaction(
        "R3",
        ("CH3O", "E"),
        ("CH2O", "H"),
        0.71,
        0.71,
        1.39,
        1.21,
        1.3e14,
        6.1e13,
    ),
    SurfaceReaction(
        "R4",
        ("CH3O", "OH"),
        ("CH2O", "H2O"),
        0.63,
        0.48,
        1.75,
        0.98,
        1.9e13,
        4.7e11,
    ),
    SurfaceReaction(
        "R5",
        ("CH2O", "E"),
        ("CHO", "H"),
        0.16,
        0.14,
        0.75,
        0.59,
        2.3e12,
        1.4e13,
    ),
    SurfaceReaction(
        "R6",
        ("CH2O", "OH"),
        ("CHO", "H2O"),
        0.05,
        -0.08,
        0.82,
        0.69,
        4.9e13,
        2.5e12,
    ),
    SurfaceReaction(
        "R7",
        ("CH2O", "OH"),
        ("H2COOH", "E"),
        -0.28,
        -0.11,
        0.02,
        0.08,
        8.7e11,
        2.8e13,
    ),
    SurfaceReaction(
        "R8",
        ("H2COOH", "E"),
        ("H2COO", "H"),
        0.41,
        0.33,
        1.28,
        1.06,
        1.6e13,
        4.9e13,
    ),
    SurfaceReaction(
        "R9",
        ("H2COOH", "OH"),
        ("H2COO", "H2O"),
        -0.24,
        -0.31,
        0.25,
        0.14,
        5.5e13,
        4.9e13,
    ),
    SurfaceReaction(
        "R10",
        ("H2COO", "E"),
        ("HCOO", "H"),
        -0.79,
        -0.80,
        0.46,
        0.29,
        3.6e13,
        4.8e11,
    ),
    SurfaceReaction(
        "R11",
        ("H2COO", "OH"),
        ("HCOO", "H2O"),
        -1.17,
        -1.34,
        1.14,
        0.98,
        1.7e14,
        3.0e12,
    ),
    SurfaceReaction(
        "R12",
        ("H2COOH", "E"),
        ("HCOOH", "H"),
        -0.24,
        -0.43,
        0.57,
        0.38,
        1.2e13,
        1.4e12,
    ),
    SurfaceReaction(
        "R13",
        ("H2COOH", "OH"),
        ("HCOOH", "H2O"),
        -0.25,
        -0.30,
        1.45,
        1.28,
        2.9e13,
        8.8e11,
    ),
    SurfaceReaction(
        "R14",
        ("HCOOH", "E"),
        ("HCOO", "H"),
        -0.22,
        -0.34,
        0.59,
        0.42,
        3.7e11,
        5.9e12,
    ),
    SurfaceReaction(
        "R15",
        ("HCOOH", "OH"),
        ("HCOO", "H2O"),
        -0.54,
        -0.49,
        0.11,
        0.11,
        5.3e13,
        1.9e14,
    ),
    SurfaceReaction(
        "R16",
        ("CHO", "OH"),
        ("HCOOH", "E"),
        -0.79,
        -0.70,
        0.48,
        0.50,
        1.7e12,
        1.6e11,
    ),
    SurfaceReaction(
        "R17",
        ("CHO", "O"),
        ("HCOO", "E"),
        -1.79,
        -1.78,
        0.71,
        0.62,
        4.1e12,
        2.9e13,
    ),
    SurfaceReaction(
        "R18",
        ("CHO", "E"),
        ("CO", "H"),
        -0.61,
        -0.74,
        0.43,
        0.25,
        2.6e13,
        1.7e13,
    ),
    SurfaceReaction(
        "R19",
        ("HCOO", "E"),
        ("CO2", "H"),
        0.22,
        0.17,
        1.16,
        0.96,
        3.6e15,
        6.5e12,
    ),
    SurfaceReaction(
        "R20",
        ("HCOO", "OH"),
        ("CO2", "H2O"),
        1.94,
        1.79,
        3.00,
        2.80,
        2.2e13,
        9.2e12,
    ),
    SurfaceReaction(
        "R21",
        ("H2O", "E"),
        ("OH", "H"),
        0.09,
        -0.04,
        1.07,
        0.87,
        1.1e12,
        3.6e13,
    ),
    SurfaceReaction(
        "R22", ("OH", "E"), ("O", "H"), 0.77, 0.65, 1.51, 1.34, 3.9e12, 7.0e12
    ),
    SurfaceReaction(
        "R23", ("H", "H"), ("H2", "E"), 0.42, 0.44, 0.68, 0.63, 2.0e13, 2.2e12
    ),
)

ADSORPTION_SPECS: tuple[AdsorptionSpec, ...] = (
    AdsorptionSpec("R24", "CH3OH", 1.0 / 3.0, 32.04, 0.30, 0.30, 0.27, 6.10, 1),
    AdsorptionSpec("R25", "H2O", 2.0 / 3.0, 18.02, 0.39, 0.53, 0.53, 22.0, 2),
    AdsorptionSpec("R26", "CO2", 0.0, 44.01, 0.14, 0.14, 0.15, 0.56, 2),
    AdsorptionSpec("R27", "CO", 0.0, 28.01, 1.03, 1.03, 0.98, 2.80, 1),
    AdsorptionSpec("R28", "H2", 0.0, 2.016, 0.09, 0.09, 0.03, 88.0, 2),
)

# Reference data from Jiang et al. (2024) Table II (% coverages, MKM / ads-kMC).
PAPER_TABLE_II: dict[float, dict[str, tuple[float, float]]] = {
    423.0: {
        "E": (88.81, 77.40),
        "OH": (9.25, 20.90),
        "H2O": (1.72, 1.53),
        "CH3O": (0.19, 0.11),
    },
    473.0: {
        "E": (97.71, 93.00),
        "OH": (1.92, 6.61),
        "H2O": (0.28, 0.27),
        "CH3O": (0.09, 0.06),
    },
    523.0: {
        "E": (99.51, 99.00),
        "OH": (0.39, 0.92),
        "H2O": (0.06, 0.06),
        "CH3O": (0.03, 0.03),
    },
    573.0: {
        "E": (99.87, 99.80),
        "OH": (0.09, 0.14),
        "H2O": (0.01, 0.01),
        "CH3O": (0.01, 0.01),
    },
    623.0: {
        "E": (99.95, 99.90),
        "OH": (0.02, 0.03),
        "H2O": (0.00, 0.01),
        "CH3O": (0.01, 0.01),
    },
}

# Reference CO2 selectivity (%) from Fig. 4 of Jiang et al. (2024) and Rameshan et al. (2010).
PAPER_FIG4_SELECTIVITY: dict[str, dict[float, float]] = {
    "mkm": {423.0: 100.0, 473.0: 99.6, 523.0: 63.6, 573.0: 9.0, 623.0: 0.9},
    "ads_kmc": {
        423.0: 100.0,
        473.0: 99.5,
        523.0: 70.1,
        573.0: 10.0,
        623.0: 0.4,
    },
    "log_kmc": {423.0: 16.0, 473.0: 6.0, 523.0: 2.5, 573.0: 1.5, 623.0: 1.0},
    "exp": {423.0: 100.0, 473.0: 100.0, 523.0: 97.0, 573.0: 72.0, 623.0: 24.7},
}

# Reference SI Table SI values (Jiang et al. 2024 SI Section S2).
# Sweeps k1 from 1e10 down to 1e3 (k_{-1} = 10 * k1, k2 = 1e4, k_{-2} = 1e5, k3 = 1e10).
PAPER_SI_TABLE_S1: tuple[tuple[float, float, float, float], ...] = (
    # (k1, k_minus1, paper_theta_A_pct, paper_error_pct)
    (1e10, 1e11, 9.10, 0.0),
    (1e9, 1e10, 9.10, 0.0),
    (1e8, 1e9, 9.10, 0.0),
    (1e7, 1e8, 9.10, 0.0),
    (1e6, 1e7, 9.09, 0.1),
    (1e5, 1e6, 9.02, 0.9),
    (1e4, 1e5, 8.34, 8.3),
    (1e3, 1e4, 4.76, 47.7),
)


def adsorption_desorption_rates(
    temperature: float,
) -> dict[str, tuple[float, float]]:
    """Compute Hertz-Knudsen adsorption (Eq. 4) and TST desorption (Eq. 5) rates."""
    if temperature <= 0.0:
        raise ValueError(f"temperature must be positive, got {temperature}")
    rates: dict[str, tuple[float, float]] = {}
    for spec in ADSORPTION_SPECS:
        mass = spec.mass_amu * AMU_TO_KG
        pressure_pa = spec.pressure_atm * ATM_TO_PA
        k_ads = (
            pressure_pa
            * spec.site_area
            / math.sqrt(2.0 * math.pi * mass * KB * temperature)
        )
        k_des = (
            (KB * temperature**3 / PLANCK_H**3)
            * (spec.site_area * 2.0 * math.pi * mass * KB)
            / (spec.sigma * spec.theta_rot)
            * math.exp(-spec.e_ads_sim * EV_TO_J / (KB * temperature))
        )
        rates[spec.species] = (k_ads, k_des)
    return rates


def surface_rate_constants(
    temperature: float,
) -> dict[str, tuple[float, float]]:
    """Compute forward and reverse Arrhenius rate constants for R1-R23."""
    if temperature <= 0.0:
        raise ValueError(f"temperature must be positive, got {temperature}")
    kbt = KB * temperature
    rates: dict[str, tuple[float, float]] = {}
    for rxn in SURFACE_REACTIONS:
        kf = rxn.a_fwd * math.exp(-rxn.ea_zpe * EV_TO_J / kbt)
        kb = rxn.a_rev * math.exp(-rxn.eb_zpe * EV_TO_J / kbt)
        rates[rxn.name] = (kf, kb)
    return rates


def _mkm_residual_and_jacobian(
    y: np.ndarray,
    surf_rates: list[tuple[str, int, int, int, int, float, float]],
    ads_rates: list[tuple[str, int, float, float]],
) -> tuple[np.ndarray, np.ndarray]:
    """Assemble MF-MKM steady-state residual f(y) and exact Jacobian df/dy."""
    n = y.shape[0]
    f = np.zeros(n, dtype=float)
    jac = np.zeros((n, n), dtype=float)
    for _, r1, r2, p1, p2, kf, kb in surf_rates:
        net = kf * y[r1] * y[r2] - kb * y[p1] * y[p2]
        f[r1] -= net
        f[r2] -= net
        f[p1] += net
        f[p2] += net

        dr_r1 = kf * y[r2]
        dr_r2 = kf * y[r1]
        dr_p1 = kb * y[p2]
        dr_p2 = kb * y[p1]

        jac[r1, r1] -= dr_r1
        jac[r1, r2] -= dr_r2
        jac[r2, r1] -= dr_r1
        jac[r2, r2] -= dr_r2
        jac[p1, r1] += dr_r1
        jac[p1, r2] += dr_r2
        jac[p2, r1] += dr_r1
        jac[p2, r2] += dr_r2

        jac[r1, p1] += dr_p1
        jac[r1, p2] += dr_p2
        jac[r2, p1] += dr_p1
        jac[r2, p2] += dr_p2
        jac[p1, p1] -= dr_p1
        jac[p1, p2] -= dr_p2
        jac[p2, p1] -= dr_p1
        jac[p2, p2] -= dr_p2

    for _, idx, ka, kd in ads_rates:
        net = ka * y[0] - kd * y[idx]
        f[0] -= net
        f[idx] += net
        jac[0, 0] -= ka
        jac[0, idx] += kd
        jac[idx, 0] += ka
        jac[idx, idx] -= kd

    return f, jac


def solve_mf_mkm(
    temperature: float,
    *,
    rate_scales: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Solve steady-state MF-MKM coverages, TOFs, selectivity, and fluxes."""
    scales = rate_scales or {}
    s_rates = surface_rate_constants(temperature)
    a_rates = adsorption_desorption_rates(temperature)

    surf_list: list[tuple[str, int, int, int, int, float, float]] = []
    for rxn in SURFACE_REACTIONS:
        sc = scales.get(rxn.name, 1.0)
        kf, kb = s_rates[rxn.name]
        surf_list.append(
            (
                rxn.name,
                SPECIES_INDEX[rxn.reactants[0]],
                SPECIES_INDEX[rxn.reactants[1]],
                SPECIES_INDEX[rxn.products[0]],
                SPECIES_INDEX[rxn.products[1]],
                sc * kf,
                sc * kb,
            )
        )
    ads_list: list[tuple[str, int, float, float]] = []
    for spec in ADSORPTION_SPECS:
        sc = scales.get(f"ads_{spec.species}", 1.0)
        ka, kd = a_rates[spec.species]
        ads_list.append(
            (spec.species, SPECIES_INDEX[spec.species], sc * ka, sc * kd)
        )

    n = len(SPECIES)
    y = np.zeros(n, dtype=float)
    y[0] = 0.90
    y[SPECIES_INDEX["OH"]] = 0.08
    y[SPECIES_INDEX["H2O"]] = 0.02
    dt = 1e-12
    eye = np.eye(n, dtype=float)

    for _ in range(5000):
        f, jac = _mkm_residual_and_jacobian(y, surf_list, ads_list)
        try:
            dy = np.linalg.solve(eye / dt - jac, f)
        except np.linalg.LinAlgError:
            dt *= 0.2
            continue
        y_next = y + dy
        if np.any(y_next < -1e-15):
            dt *= 0.5
            continue
        y = np.maximum(y_next, 0.0)
        y /= float(np.sum(y))
        step_norm = float(np.max(np.abs(dy)))
        if step_norm < 1e-14 and dt > 1e8:
            break
        dt = min(dt * 1.5, 1e15) if step_norm < 1e-3 else dt * 0.5

    # Exact Newton polish with site-conservation replacement on row 0.
    for _ in range(15):
        f, jac = _mkm_residual_and_jacobian(y, surf_list, ads_list)
        if float(np.max(np.abs(f))) < 1e-15:
            break
        jac_pol = jac.copy()
        rhs_pol = -f.copy()
        jac_pol[0, :] = 1.0
        rhs_pol[0] = 1.0 - float(np.sum(y))
        try:
            dy = np.linalg.solve(jac_pol, rhs_pol)
        except np.linalg.LinAlgError:
            break
        if np.any(y + dy < -1e-18):
            break
        y = np.maximum(y + dy, 0.0)
        y /= float(np.sum(y))

    coverages = {sp: float(y[i]) for i, sp in enumerate(SPECIES)}
    rxn_rates: dict[str, tuple[float, float, float]] = {}
    for name, r1, r2, p1, p2, kf, kb in surf_list:
        rf = kf * y[r1] * y[r2]
        rb = kb * y[p1] * y[p2]
        rxn_rates[name] = (float(rf), float(rb), float(rf - rb))

    ads_fluxes: dict[str, tuple[float, float, float]] = {}
    for sp, idx, ka, kd in ads_list:
        rf = ka * y[0]
        rb = kd * y[idx]
        ads_fluxes[sp] = (float(rf), float(rb), float(rf - rb))

    tof_co2 = -ads_fluxes["CO2"][2]
    tof_co = -ads_fluxes["CO"][2]
    tof_total = tof_co2 + tof_co
    sel_co2 = 100.0 * tof_co2 / tof_total if tof_total > 0.0 else 0.0

    # Normalized carbon fluxes relative to CH3OH -> CH3O = 100 (Fig. 3).
    norm_flux: dict[str, float] = {}
    if tof_total > 0.0:
        for name, (_, _, net) in rxn_rates.items():
            norm_flux[name] = 100.0 * net / tof_total
        norm_flux["CO2_des"] = 100.0 * tof_co2 / tof_total
        norm_flux["CO_des"] = 100.0 * tof_co / tof_total

    return {
        "temperature": float(temperature),
        "coverages": coverages,
        "y_vector": y,
        "rxn_rates": rxn_rates,
        "ads_fluxes": ads_fluxes,
        "tof_co2": float(tof_co2),
        "tof_co": float(tof_co),
        "tof_total": float(tof_total),
        "co2_selectivity_pct": float(sel_co2),
        "norm_flux": norm_flux,
        "_surf_list": surf_list,
        "_ads_list": ads_list,
    }


def compute_drc(temperature: float) -> dict[str, float]:
    """Compute exact Campbell Degree of Rate Control (DRC) for CO2 formation.

    Uses the implicit-function theorem at steady state:
    ``J (dy / d ln k_i) = -df / d ln k_i`` with ``sum(dy) = 0``, holding all
    equilibrium constants ``K_i = k_fi / k_bi`` fixed.
    """
    sol = solve_mf_mkm(temperature)
    y = sol["y_vector"]
    surf_list = sol["_surf_list"]
    ads_list = sol["_ads_list"]
    tof_co2 = sol["tof_co2"]

    _, jac = _mkm_residual_and_jacobian(y, surf_list, ads_list)
    mat = jac.copy()
    mat[0, :] = 1.0  # sum_j (dy_j / d ln k_i) = 0

    idx_co2 = SPECIES_INDEX["CO2"]
    kd_co2 = next(kd for sp, _, _, kd in ads_list if sp == "CO2")

    drc: dict[str, float] = {}
    for name, r1, r2, p1, p2, kf, kb in surf_list:
        net = kf * y[r1] * y[r2] - kb * y[p1] * y[p2]
        df_dlnk = np.zeros_like(y)
        df_dlnk[r1] -= net
        df_dlnk[r2] -= net
        df_dlnk[p1] += net
        df_dlnk[p2] += net
        rhs = -df_dlnk
        rhs[0] = 0.0
        dy_dlnk = np.linalg.solve(mat, rhs)
        dr_dlnk = kd_co2 * dy_dlnk[idx_co2]
        drc[name] = float(dr_dlnk / tof_co2) if tof_co2 > 0.0 else 0.0

    for sp, idx, ka, kd in ads_list:
        net = ka * y[0] - kd * y[idx]
        df_dlnk = np.zeros_like(y)
        df_dlnk[0] -= net
        df_dlnk[idx] += net
        rhs = -df_dlnk
        rhs[0] = 0.0
        dy_dlnk = np.linalg.solve(mat, rhs)
        dr_dlnk = kd_co2 * dy_dlnk[idx_co2] + (
            kd * y[idx] if sp == "CO2" else 0.0
        )
        drc[f"ads_{sp}"] = float(dr_dlnk / tof_co2) if tof_co2 > 0.0 else 0.0

    return drc


def compute_ads_kmc_scales(
    temperature: float,
    *,
    qe_factor: float = 15.0,
) -> tuple[dict[str, float], float, np.ndarray]:
    """Compute equilibrium-preserving scaling factors for stiff QE steps.

    Identifies quasi-equilibrated steps (partial equilibrium ``PE >= 0.95``)
    whose forward/reverse fluxes exceed ``qe_factor * r_non_qe_max`` (here
    ``ads_H2O``, ``ads_CH3OH``, and ``R2``) and scales both forward and reverse
    rate constants by the identical factor so ``K = k_f / k_b`` is strictly
    conserved.
    """
    if qe_factor <= 0.0:
        raise ValueError(f"qe_factor must be positive, got {qe_factor}")
    sol = solve_mf_mkm(temperature)
    rxn_rates = sol["rxn_rates"]
    ads_fluxes = sol["ads_fluxes"]

    r_non_qe = 0.0
    for rf, rb, _ in rxn_rates.values():
        rmax = max(rf, rb)
        if rmax > 0.0 and min(rf, rb) / rmax < 0.95:
            r_non_qe = max(r_non_qe, rmax)
    r_ref = max(r_non_qe, 1e-3)
    target = qe_factor * r_ref

    scales: dict[str, float] = {}
    for name, (rf, rb, _) in rxn_rates.items():
        rmax = max(rf, rb)
        pe = min(rf, rb) / rmax if rmax > 0.0 else 0.0
        scales[name] = target / rmax if (pe >= 0.95 and rmax > target) else 1.0

    for sp, (rf, rb, _) in ads_fluxes.items():
        rmax = max(rf, rb)
        pe = min(rf, rb) / rmax if rmax > 0.0 else 0.0
        scales[f"ads_{sp}"] = (
            target / rmax if (pe >= 0.95 and rmax > target) else 1.0
        )

    return scales, r_ref, sol["y_vector"]


def build_configuration(
    size: int = 30,
    *,
    initial_coverages: np.ndarray | None = None,
    seed: int = 2024,
) -> KMCConfiguration:
    """Create a periodic 2D hexagonal PdZn(111) ``size x size`` lattice."""
    if size < 3:
        raise ValueError(
            f"size must be >= 3 for periodic PdZn(111), got {size}"
        )
    unit_cell = KMCUnitCell(
        cell_vectors=[
            [1.0, 0.0, 0.0],
            [0.5, math.sqrt(3.0) / 2.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=unit_cell,
        repetitions=(size, size, 1),
        periodic=(True, True, False),
    )
    n_sites = size * size
    if initial_coverages is None:
        types = ["E"] * n_sites
    else:
        probs = np.asarray(initial_coverages, dtype=float)
        probs = np.maximum(probs, 0.0)
        probs /= float(np.sum(probs))
        rng = np.random.default_rng(seed)
        types = rng.choice(SPECIES, size=n_sites, p=probs).tolist()

    return KMCConfiguration(
        lattice=lattice,
        types=types,
        possible_types=list(SPECIES),
    )


def _log_kmc_rate(rate: float) -> float:
    """Guerrero & Wolf (2009) logarithmic rate transform (Paper 1 Eq. 7)."""
    return math.log(rate + 1.0) if rate > 0.0 else 0.0


def build_interactions_with_map(
    temperature: float = 523.0,
    *,
    mode: str = "ads-kmc",
    diffusion_mode: str = "hop",
    qe_factor: float = 15.0,
) -> tuple[KMCInteractions, dict[str, list[int]], dict[str, float]]:
    """Build ``KMCInteractions`` plus process-index map and QE scaling factors."""
    if mode not in ("ads-kmc", "log-kmc"):
        raise ValueError(f"mode must be 'ads-kmc' or 'log-kmc', got {mode!r}")
    if diffusion_mode not in ("hop", "redistribute"):
        raise ValueError(
            "diffusion_mode must be 'hop' or 'redistribute', "
            f"got {diffusion_mode!r}"
        )

    scales, r_ref, y_mkm = compute_ads_kmc_scales(
        temperature, qe_factor=qe_factor
    )
    a_rates = adsorption_desorption_rates(temperature)
    s_rates = surface_rate_constants(temperature)

    processes: list[KMCProcess] = []
    proc_map: dict[str, list[int]] = {}
    z = float(len(HEX_NEIGHBORS))

    # R24-R28: adsorption and desorption.
    for spec in ADSORPTION_SPECS:
        ka, kd = a_rates[spec.species]
        if mode == "ads-kmc":
            sc = scales[f"ads_{spec.species}"]
            ka_eff, kd_eff = ka * sc, kd * sc
        else:
            ka_eff, kd_eff = _log_kmc_rate(ka), _log_kmc_rate(kd)
        if ka_eff > 0.0:
            proc_map[f"ads_{spec.species}"] = [len(processes)]
            processes.append(
                KMCProcess.site_reaction(
                    "E", spec.species, rate_constant=ka_eff
                )
            )
        proc_map[f"des_{spec.species}"] = [len(processes)]
        processes.append(
            KMCProcess.site_reaction(spec.species, "E", rate_constant=kd_eff)
        )

    # R1-R23: bimolecular surface reactions on all 6 hexagonal neighbor vectors.
    kf_eff_map: dict[str, float] = {}
    for rxn in SURFACE_REACTIONS:
        kf, kb = s_rates[rxn.name]
        if mode == "ads-kmc":
            sc = scales[rxn.name]
            kf_eff, kb_eff = kf * sc, kb * sc
        else:
            kf_eff, kb_eff = _log_kmc_rate(kf), _log_kmc_rate(kb)
        kf_eff_map[rxn.name] = kf_eff

        fwd_ids: list[int] = []
        rev_ids: list[int] = []
        r1, r2 = rxn.reactants
        p1, p2 = rxn.products
        for disp in HEX_NEIGHBORS:
            fwd_ids.append(len(processes))
            processes.append(
                KMCProcess.pair_reaction(
                    disp, [r1, r2], [p1, p2], rate_constant=kf_eff / z
                )
            )
            rev_ids.append(len(processes))
            processes.append(
                KMCProcess.pair_reaction(
                    disp, [p1, p2], [r1, r2], rate_constant=kb_eff / z
                )
            )
        proc_map[f"{rxn.name}_f"] = fwd_ids
        proc_map[f"{rxn.name}_b"] = rev_ids

    # Explicit native pykmclib surface diffusion hops (KMCProcess.hop).
    if diffusion_mode == "hop":
        if mode == "ads-kmc":
            diff_rates = {
                "OH": 30.0
                * r_ref
                / max(float(y_mkm[SPECIES_INDEX["OH"]]), 1e-4),
                "H2O": 20.0
                * r_ref
                / max(float(y_mkm[SPECIES_INDEX["H2O"]]), 1e-4),
                "CH3O": 20.0
                * r_ref
                / max(float(y_mkm[SPECIES_INDEX["CH3O"]]), 1e-4),
                "CH2O": max(80.0 * kf_eff_map["R5"], 1e6),
                "H2COOH": max(50.0 * kf_eff_map["R12"], 1e7),
                "HCOOH": max(50.0 * kf_eff_map["R12"], 1e7),
                "CHO": max(50.0 * kf_eff_map["R18"], 1e8),
                "H": min(max(50.0 * kf_eff_map["R23"], 1e5), 1e5 * r_ref),
            }
        else:
            # In log-kMC, compressed surface rates are O(10-25) while diffusion
            # stays O(1), so abundant empty sites strongly favor CH2O + * -> CHO
            # over CH2O + OH -> H2COOH (reproducing <20% CO2 selectivity in Fig. 4).
            diff_rates = {
                sp: 1.0
                for sp in (
                    "OH",
                    "H2O",
                    "CH3O",
                    "CH2O",
                    "H2COOH",
                    "HCOOH",
                    "CHO",
                    "H",
                )
            }

        hop_ids: list[int] = []
        for sp, rate in diff_rates.items():
            for disp in HEX_NEIGHBORS:
                hop_ids.append(len(processes))
                processes.append(
                    KMCProcess.hop(
                        disp,
                        sp,
                        "E",
                        rate_constant=rate / z,
                        track_move=False,
                    )
                )
        proc_map["hop"] = hop_ids

    interactions = KMCInteractions(processes=processes)
    return interactions, proc_map, scales


def build_interactions(
    temperature: float = 523.0,
    *,
    mode: str = "ads-kmc",
    diffusion_mode: str = "hop",
    qe_factor: float = 15.0,
) -> KMCInteractions:
    """Standard pykmclib CLI/script entry point returning ``KMCInteractions``."""
    interactions, _, _ = build_interactions_with_map(
        temperature=temperature,
        mode=mode,
        diffusion_mode=diffusion_mode,
        qe_factor=qe_factor,
    )
    return interactions


class ProductCounter(EventCounter):
    """CLI-compatible EventCounter tracking CO2 and CO desorption events."""

    def __init__(
        self,
        temperature: float = 523.0,
        mode: str = "ads-kmc",
        diffusion_mode: str = "hop",
        qe_factor: float = 15.0,
        skip_steps: int = 0,
    ) -> None:
        _, proc_map, _ = build_interactions_with_map(
            temperature=temperature,
            mode=mode,
            diffusion_mode=diffusion_mode,
            qe_factor=qe_factor,
        )
        super().__init__(
            processes=[*proc_map["des_CO2"], *proc_map["des_CO"]],
            skip_steps=skip_steps,
        )


def _redistribute_surface_species(
    types: list[str],
    fraction: float,
    rng: np.random.Generator,
) -> list[str]:
    """Randomly relocate ``fraction`` of occupied sites onto empty sites."""
    arr = np.array(types, dtype=object)
    occ = np.flatnonzero(arr != "E")
    empty = np.flatnonzero(arr == "E")
    if occ.size == 0 or empty.size == 0:
        return types
    n_move = max(1, round(fraction * occ.size))
    n_move = min(n_move, occ.size, empty.size)
    src = rng.choice(occ, size=n_move, replace=False)
    dst = rng.choice(empty, size=n_move, replace=False)
    moved_species = arr[src].copy()
    arr[src] = "E"
    arr[dst] = moved_species
    return arr.tolist()


def run_kmc_temperature(
    temperature: float,
    *,
    size: int = 30,
    steps: int = 400_000,
    mode: str = "ads-kmc",
    diffusion_mode: str = "hop",
    qe_factor: float = 15.0,
    seed: int = 2024,
    redistribute_interval: int = 25,
) -> dict[str, Any]:
    """Run one pykmclib simulation at ``temperature`` and extract observables."""
    _, _, y_mkm = compute_ads_kmc_scales(temperature, qe_factor=qe_factor)
    interactions, proc_map, scales = build_interactions_with_map(
        temperature=temperature,
        mode=mode,
        diffusion_mode=diffusion_mode,
        qe_factor=qe_factor,
    )
    init_probs = y_mkm if mode == "ads-kmc" else None
    config = build_configuration(
        size=size, initial_coverages=init_probs, seed=seed
    )
    n_sites = size * size
    n_procs = sum(len(v) for v in proc_map.values())
    skip_steps = steps // 5

    if diffusion_mode == "hop":
        model = KMCLatticeModel(config, interactions)
        comp = TimeAveragedComposition(time_interval=1e12)
        counter = EventCounter(list(range(n_procs)), skip_steps=skip_steps)
        model.run(
            KMCControlParameters(
                number_of_steps=steps,
                dump_interval=steps,
                analysis_interval=1,
                seed=seed,
            ),
            analysis=[comp, counter],
            quiet=True,
        )
        coverages = comp.mean_coverages()
        per_proc = counter.per_process
        elapsed_time = counter.elapsed_time
    else:
        # Chunked 5% redistribution protocol matching Section II.C of Jiang et al.
        rng = np.random.default_rng(seed + 17)
        n_chunks = max(1, steps // max(1, redistribute_interval))
        chunk_steps = max(1, steps // n_chunks)
        weighted_counts = np.zeros(len(SPECIES), dtype=float)
        total_time = 0.0
        meas_time = 0.0
        per_proc = dict.fromkeys(range(n_procs), 0)
        done_steps = 0
        types_now = list(config.types())

        for c_idx in range(n_chunks):
            cfg_chunk = KMCConfiguration(
                lattice=config.lattice(),
                types=types_now,
                possible_types=list(SPECIES),
            )
            comp_c = TimeAveragedComposition(time_interval=1e12)
            cnt_c = EventCounter(list(range(n_procs)), skip_steps=0)
            model_c = KMCLatticeModel(cfg_chunk, interactions)
            model_c.run(
                KMCControlParameters(
                    number_of_steps=chunk_steps,
                    dump_interval=chunk_steps,
                    analysis_interval=1,
                    seed=seed + c_idx + 1,
                ),
                analysis=[comp_c, cnt_c],
                quiet=True,
            )
            dt_c = model_c.simulation_time
            if done_steps >= skip_steps and dt_c > 0.0:
                mc = comp_c.mean_counts()
                for i, sp in enumerate(SPECIES):
                    weighted_counts[i] += mc.get(sp, 0.0) * dt_c
                meas_time += dt_c
                for pid, val in cnt_c.per_process.items():
                    per_proc[pid] += val
            total_time += dt_c
            done_steps += chunk_steps
            types_now = _redistribute_surface_species(
                list(cfg_chunk.types()), 0.05, rng
            )

        if meas_time > 0.0:
            coverages = {
                sp: float(weighted_counts[i] / (meas_time * n_sites))
                for i, sp in enumerate(SPECIES)
            }
        else:
            coverages = dict.fromkeys(SPECIES, 0.0)
        elapsed_time = meas_time

    def _count(key: str) -> int:
        return sum(per_proc.get(i, 0) for i in proc_map.get(key, ()))

    n_co2 = _count("des_CO2")
    n_co = _count("des_CO")
    n_prod = n_co2 + n_co
    sel_co2 = 100.0 * n_co2 / n_prod if n_prod > 0 else float("nan")
    tof_co2 = n_co2 / (n_sites * elapsed_time) if elapsed_time > 0.0 else 0.0
    tof_co = n_co / (n_sites * elapsed_time) if elapsed_time > 0.0 else 0.0

    # Normalized carbon fluxes relative to total C product (CO2 + CO = 100).
    net_counts: dict[str, int] = {}
    norm_flux: dict[str, float] = {}
    for rxn in SURFACE_REACTIONS:
        net = _count(f"{rxn.name}_f") - _count(f"{rxn.name}_b")
        net_counts[rxn.name] = net
        norm_flux[rxn.name] = 100.0 * net / n_prod if n_prod > 0 else 0.0
    norm_flux["CO2_des"] = 100.0 * n_co2 / n_prod if n_prod > 0 else 0.0
    norm_flux["CO_des"] = 100.0 * n_co / n_prod if n_prod > 0 else 0.0

    return {
        "temperature": float(temperature),
        "mode": mode,
        "diffusion_mode": diffusion_mode,
        "size": size,
        "steps": steps,
        "elapsed_time": float(elapsed_time),
        "coverages": coverages,
        "counts": {
            "CO2": n_co2,
            "CO": n_co,
            "H2": _count("des_H2"),
            **net_counts,
        },
        "tof_co2": float(tof_co2),
        "tof_co": float(tof_co),
        "co2_selectivity_pct": float(sel_co2),
        "norm_flux": norm_flux,
        "scales": {k: float(v) for k, v in scales.items() if v < 1.0},
    }


def run_simple_ads_kmc_benchmark(
    *,
    size: int = 20,
    steps: int = 80_000,
    seed: int = 2024,
) -> list[dict[str, float]]:
    """Reproduce SI Section S2 / Table SI three-step ``ads-kMC`` benchmark.

    Model: ``A + * <-> A* <-> B* -> B + *`` with ``k2 = 1e4``, ``k_{-2} = 1e5``,
    ``k3 = 1e10``, ``k_{-3} = 0``, sweeping ``k1`` from ``1e9`` to ``1e2`` with
    constant equilibrium ratio ``k1 / k_{-1} = 0.1``.
    Exact steady-state coverage for unimolecular conversion:
    ``theta_A = k1 / (k1 + k_{-1} + k2_eff)`` where
    ``k2_eff = k2 * k3 / (k_{-2} + k3)``.
    """
    k2, k_m2, k3 = 1.0e4, 1.0e5, 1.0e10
    k2_eff = k2 * k3 / (k_m2 + k3)
    theta_inf = 0.1 / 1.1  # Exact limit as k1, k_{-1} -> infinity (~9.0909%).

    uc = KMCUnitCell(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lat = KMCLattice(
        unit_cell=uc, repetitions=(size, size, 1), periodic=(True, True, False)
    )

    results: list[dict[str, float]] = []
    for idx, (k1, k_m1, ref_cov, ref_err) in enumerate(PAPER_SI_TABLE_S1):
        procs = [
            KMCProcess.site_reaction("E", "A", rate_constant=k1),
            KMCProcess.site_reaction("A", "E", rate_constant=k_m1),
            KMCProcess.site_reaction("A", "B", rate_constant=k2),
            KMCProcess.site_reaction("B", "A", rate_constant=k_m2),
            KMCProcess.site_reaction("B", "E", rate_constant=k3),
        ]
        cfg = KMCConfiguration(
            lattice=lat,
            types=["E"] * (size * size),
            possible_types=["E", "A", "B"],
        )
        model = KMCLatticeModel(cfg, KMCInteractions(processes=procs))
        comp = TimeAveragedComposition(time_interval=1e12)
        # Warm-up 10% of steps, then sample.
        warm = max(1000, steps // 10)
        model.run(
            KMCControlParameters(
                number_of_steps=warm,
                dump_interval=warm,
                analysis_interval=1,
                seed=seed + idx,
            ),
            quiet=True,
        )
        model.run(
            KMCControlParameters(
                number_of_steps=steps,
                dump_interval=steps,
                analysis_interval=1,
                seed=seed + 100 + idx,
            ),
            analysis=[comp],
            quiet=True,
        )
        kmc_theta_a = 100.0 * comp.mean_coverages()["A"]
        exact_theta_a = 100.0 * k1 / (k1 + k_m1 + k2_eff)
        rel_err_kmc = (
            100.0 * abs(kmc_theta_a - 100.0 * theta_inf) / (100.0 * theta_inf)
        )
        rel_err_exact = (
            100.0 * abs(exact_theta_a - 100.0 * theta_inf) / (100.0 * theta_inf)
        )
        r_ratio = (k1 + k_m1) / k2
        results.append(
            {
                "k1": k1,
                "k_minus1": k_m1,
                "rate_ratio": r_ratio,
                "kmc_theta_A_pct": kmc_theta_a,
                "analytical_theta_A_pct": exact_theta_a,
                "paper_theta_A_pct": ref_cov,
                "kmc_error_pct": rel_err_kmc,
                "analytical_error_pct": rel_err_exact,
                "paper_error_pct": ref_err,
            }
        )
    return results


def make_plots(summary: dict[str, Any], output_dir: Path) -> list[Path]:
    """Generate publication-quality reproduction figures for Jiang et al. (2024)."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed; skipping figure generation.")
        return []

    plt.rcParams.update(
        {
            "font.size": 10.5,
            "axes.labelsize": 11.5,
            "axes.titlesize": 12.0,
            "legend.fontsize": 9.0,
            "xtick.labelsize": 10.0,
            "ytick.labelsize": 10.0,
            "axes.linewidth": 1.0,
            "lines.linewidth": 2.0,
            "lines.markersize": 6.5,
        }
    )

    saved: list[Path] = []
    temps = [row["temperature"] for row in summary["mkm"]]
    mkm_by_t = {row["temperature"]: row for row in summary["mkm"]}
    kmc_by_t = {row["temperature"]: row for row in summary["ads_kmc"]}
    log_by_t = {row["temperature"]: row for row in summary.get("log_kmc", [])}

    # 1. SI Table SI: Three-step ads-kMC benchmark.
    if summary.get("si_benchmark"):
        bench = summary["si_benchmark"]
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
        ratios = [b["rate_ratio"] for b in bench]
        ax1.semilogx(
            ratios,
            [b["kmc_theta_A_pct"] for b in bench],
            "o-",
            color="#1f77b4",
            label="pykmclib ads-kMC",
        )
        ax1.semilogx(
            ratios,
            [b["analytical_theta_A_pct"] for b in bench],
            "--",
            color="#2ca02c",
            label="Exact analytical",
        )
        ax1.semilogx(
            ratios,
            [b["paper_theta_A_pct"] for b in bench],
            "s",
            color="#d62728",
            fillstyle="none",
            markersize=8,
            label="Jiang et al. SI Table SI",
        )
        ax1.axhline(
            100.0 / 11.0,
            color="0.4",
            linestyle=":",
            linewidth=1.2,
            label="Unscaled limit (9.09%)",
        )
        ax1.axvline(
            100.0,
            color="#ff7f0e",
            linestyle="-.",
            linewidth=1.2,
            label=r"$r_{\mathrm{ads}}/r_{\mathrm{react}} = 100$",
        )
        ax1.set_xlabel(r"Scaling ratio $(k_1 + k_{-1}) / k_2$")
        ax1.set_ylabel(r"Steady-state $\theta_{A^*}$ (%)")
        ax1.set_title("SI Table SI: Coverage vs. Scaling Ratio")
        ax1.legend(frameon=False, loc="lower right")
        ax1.grid(True, alpha=0.25)

        ax2.loglog(
            ratios,
            [max(b["kmc_error_pct"], 1e-2) for b in bench],
            "o-",
            color="#1f77b4",
            label="pykmclib error",
        )
        ax2.loglog(
            ratios,
            [max(b["analytical_error_pct"], 1e-2) for b in bench],
            "--",
            color="#2ca02c",
            label="Exact error",
        )
        ax2.axhline(
            1.0, color="0.4", linestyle=":", linewidth=1.2, label="1% tolerance"
        )
        ax2.axvline(100.0, color="#ff7f0e", linestyle="-.", linewidth=1.2)
        ax2.set_xlabel(r"Scaling ratio $(k_1 + k_{-1}) / k_2$")
        ax2.set_ylabel("Relative error (%)")
        ax2.set_title("SI Table SI: Error Breakdown Below 100x")
        ax2.legend(frameon=False, loc="upper right")
        ax2.grid(True, which="both", alpha=0.25)

        fig.tight_layout()
        p = output_dir / "si_table_s1_ads_kmc.png"
        fig.savefig(p, dpi=220, bbox_inches="tight")
        plt.close(fig)
        saved.append(p)

    # 2. Fig. 2 & Table II: Surface species & vacancy coverages.
    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax_l.plot(
        temps,
        [100.0 * mkm_by_t[t]["coverages"]["E"] for t in temps],
        "o--",
        color="#1f77b4",
        label="* (MF-MKM)",
    )
    ax_l.plot(
        temps,
        [100.0 * kmc_by_t[t]["coverages"]["E"] for t in temps],
        "s-",
        color="#d62728",
        label="* (pykmclib ads-kMC)",
    )
    ax_l.plot(
        temps,
        [PAPER_TABLE_II[t]["E"][1] for t in temps if t in PAPER_TABLE_II],
        "^:",
        color="#7f0000",
        fillstyle="none",
        label="* (Paper Table II ads-kMC)",
    )
    ax_l.set_xlabel("Temperature (K)")
    ax_l.set_ylabel("Vacancy coverage (%)")
    ax_l.set_title("Fig. 2a: Surface Vacancy Coverage on PdZn(111)")
    ax_l.set_ylim(70.0, 102.0)
    ax_l.legend(frameon=False, loc="lower right")
    ax_l.grid(True, alpha=0.25)

    for sp, col, mk in (
        ("OH", "#d62728", "s"),
        ("H2O", "#2ca02c", "o"),
        ("CH3O", "#9467bd", "^"),
    ):
        ax_r.plot(
            temps,
            [100.0 * mkm_by_t[t]["coverages"][sp] for t in temps],
            f"{mk}--",
            color=col,
            alpha=0.75,
            label=f"{sp}* (MF-MKM)",
        )
        ax_r.plot(
            temps,
            [100.0 * kmc_by_t[t]["coverages"][sp] for t in temps],
            f"{mk}-",
            color=col,
            label=f"{sp}* (pykmclib ads-kMC)",
        )
    ax_r.set_xlabel("Temperature (K)")
    ax_r.set_ylabel("Adsorbate coverage (%)")
    ax_r.set_title("Fig. 2b: Dominant Surface Intermediates (OH*, H2O*, CH3O*)")
    ax_r.legend(frameon=False, ncol=2, fontsize=8.5, loc="upper right")
    ax_r.grid(True, alpha=0.25)

    fig.tight_layout()
    p = output_dir / "fig2_coverages.png"
    fig.savefig(p, dpi=220, bbox_inches="tight")
    plt.close(fig)
    saved.append(p)

    # 3. Fig. 4: CO2 selectivity comparison (MF-MKM, ads-kMC, log-kMC, Exp).
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    ax.plot(
        temps,
        [mkm_by_t[t]["co2_selectivity_pct"] for t in temps],
        "s-",
        color="#1f1f1f",
        label="MF-MKM (this work)",
    )
    ax.plot(
        temps,
        [kmc_by_t[t]["co2_selectivity_pct"] for t in temps],
        "o-",
        color="#d62728",
        label="pykmclib ads-kMC (hop)",
    )
    if log_by_t:
        ax.plot(
            temps,
            [log_by_t[t]["co2_selectivity_pct"] for t in temps],
            "^-",
            color="#1f77b4",
            label="pykmclib log-kMC",
        )
    ref_t = [t for t in temps if t in PAPER_FIG4_SELECTIVITY["exp"]]
    ax.plot(
        ref_t,
        [PAPER_FIG4_SELECTIVITY["ads_kmc"][t] for t in ref_t],
        "o--",
        color="#d62728",
        fillstyle="none",
        alpha=0.7,
        label="Jiang et al. ads-kMC (Fig. 4)",
    )
    ax.plot(
        ref_t,
        [PAPER_FIG4_SELECTIVITY["exp"][t] for t in ref_t],
        "v:",
        color="#2ca02c",
        markersize=7.5,
        label="Exp. PdZn(111) (Rameshan 2010)",
    )
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel(r"$\mathrm{CO}_2$ Selectivity (%)")
    ax.set_title(
        r"Fig. 4: $\mathrm{CO}_2$ Selectivity — MF-MKM, ads-kMC, log-kMC & Exp."
    )
    ax.set_ylim(-3.0, 105.0)
    ax.legend(frameon=False, loc="lower left")
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    p = output_dir / "fig4_selectivity.png"
    fig.savefig(p, dpi=220, bbox_inches="tight")
    plt.close(fig)
    saved.append(p)

    # 4. Fig. 5 (TOF) & Fig. S3 (DRC for CO2).
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5))
    ax1.semilogy(
        temps,
        [max(mkm_by_t[t]["tof_co2"], 1e-12) for t in temps],
        "s-",
        color="#1f1f1f",
        label=r"$\mathrm{CO}_2$ (MF-MKM)",
    )
    ax1.semilogy(
        temps,
        [max(mkm_by_t[t]["tof_co"], 1e-12) for t in temps],
        "o-",
        color="#d62728",
        label=r"$\mathrm{CO}$ (MF-MKM)",
    )
    kmc_co2_t = [t for t in temps if kmc_by_t[t]["tof_co2"] > 0.0]
    kmc_co_t = [t for t in temps if kmc_by_t[t]["tof_co"] > 0.0]
    if kmc_co2_t:
        ax1.semilogy(
            kmc_co2_t,
            [kmc_by_t[t]["tof_co2"] for t in kmc_co2_t],
            "s--",
            color="#555555",
            fillstyle="none",
            label=r"$\mathrm{CO}_2$ (pykmclib ads-kMC)",
        )
    if kmc_co_t:
        ax1.semilogy(
            kmc_co_t,
            [kmc_by_t[t]["tof_co"] for t in kmc_co_t],
            "o--",
            color="#ff7f0e",
            fillstyle="none",
            label=r"$\mathrm{CO}$ (pykmclib ads-kMC)",
        )
    ax1.set_xlabel("Temperature (K)")
    ax1.set_ylabel(r"TOF ($\mathrm{s}^{-1}\,\mathrm{site}^{-1}$)")
    ax1.set_title(
        r"Fig. 5: Turnover Frequencies of $\mathrm{CO}_2$ and $\mathrm{CO}$"
    )
    ax1.set_ylim(1e-7, 5.0)
    ax1.legend(frameon=False, loc="lower right")
    ax1.grid(True, which="both", alpha=0.25)

    # Fig. S3: Top DRC steps across temperature.
    drc_by_t = {row["temperature"]: row["drc"] for row in summary["mkm"]}
    key_steps = ["R21", "R1", "R3", "R4", "R5", "R12", "R23"]
    labels = {
        "R21": "R21 (H2O* -> OH*+H*)",
        "R1": "R1 (CH3OH* -> CH3O*+H*)",
        "R3": "R3 (CH3O* -> CH2O*+H*)",
        "R4": "R4 (CH3O*+OH* -> CH2O*)",
        "R5": "R5 (CH2O* -> CHO*+H*)",
        "R12": "R12 (H2COOH* -> HCOOH*)",
        "R23": "R23 (2H* -> H2*)",
    }
    x = np.arange(len(temps))
    width = 0.11
    colors = [
        "#1f77b4",
        "#d62728",
        "#2ca02c",
        "#ff7f0e",
        "#9467bd",
        "#8c564b",
        "#17becf",
    ]
    for idx_s, step in enumerate(key_steps):
        vals = [drc_by_t[t].get(step, 0.0) for t in temps]
        ax2.bar(
            x + (idx_s - 3.0) * width,
            vals,
            width=width,
            color=colors[idx_s],
            label=labels[step],
        )
    ax2.axhline(0.0, color="0.2", linewidth=0.9)
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{int(t)}" for t in temps])
    ax2.set_xlabel("Temperature (K)")
    ax2.set_ylabel(r"DRC for $\mathrm{CO}_2$ ($X_{\mathrm{RC}}$)")
    ax2.set_title(r"Fig. S3: Degree of Rate Control for $\mathrm{CO}_2$")
    ax2.set_ylim(-1.35, 2.05)
    ax2.legend(frameon=False, fontsize=7.8, ncol=2, loc="upper left")
    ax2.grid(True, axis="y", alpha=0.25)

    fig.tight_layout()
    p = output_dir / "fig5_tof_drc.png"
    fig.savefig(p, dpi=220, bbox_inches="tight")
    plt.close(fig)
    saved.append(p)

    # 5. Fig. 3 & Fig. 6: Normalized carbon fluxes at 423, 523, 623 K.
    panel_temps = [
        t for t in (423.0, 523.0, 623.0) if t in mkm_by_t and t in kmc_by_t
    ]
    if panel_temps:
        fig, axes = plt.subplots(
            1,
            len(panel_temps),
            figsize=(4.2 * len(panel_temps), 4.4),
            sharey=True,
        )
        if len(panel_temps) == 1:
            axes = [axes]
        steps_flux = [
            ("R3", "CH3O->CH2O\n(R3, direct)"),
            ("R4", "CH3O->CH2O\n(R4, OH)"),
            ("R7", "CH2O->H2COOH\n(R7)"),
            ("R9", "H2COOH->H2COO\n(R9, OH)"),
            ("R12", "H2COOH->HCOOH\n(R12, direct)"),
            ("R5", "CH2O->CHO\n(R5, ->CO)"),
        ]
        y_pos = np.arange(len(steps_flux))
        h_bar = 0.36
        for ax, t in zip(axes, panel_temps, strict=True):
            m_vals = [
                mkm_by_t[t]["norm_flux"].get(k, 0.0) for k, _ in steps_flux
            ]
            k_vals = [
                kmc_by_t[t]["norm_flux"].get(k, 0.0) for k, _ in steps_flux
            ]
            ax.barh(
                y_pos + h_bar / 2,
                m_vals,
                height=h_bar,
                color="#1f77b4",
                alpha=0.85,
                label="MF-MKM",
            )
            ax.barh(
                y_pos - h_bar / 2,
                k_vals,
                height=h_bar,
                color="#d62728",
                alpha=0.85,
                label="pykmclib ads-kMC",
            )
            ax.set_yticks(y_pos)
            ax.set_yticklabels([lbl for _, lbl in steps_flux], fontsize=8.8)
            ax.set_xlabel("Normalized C flux (%)")
            ax.set_xlim(0.0, 112.0)
            ax.set_title(f"T = {int(t)} K")
            ax.grid(True, axis="x", alpha=0.25)
            if t == panel_temps[0]:
                ax.legend(frameon=False, loc="lower right")
        fig.suptitle(
            "Figs. 3 & 6: Normalized Carbon Flux Pathways (MF-MKM vs. pykmclib ads-kMC)",
            y=1.02,
            fontsize=12.0,
        )
        fig.tight_layout()
        p = output_dir / "fig3_6_flux_pathways.png"
        fig.savefig(p, dpi=220, bbox_inches="tight")
        plt.close(fig)
        saved.append(p)

    return saved


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Methanol steam reforming on PdZn(111) (Jiang et al. 2024)."
    )
    parser.add_argument(
        "--size",
        type=int,
        default=30,
        help="Lattice width N (N x N hexagonal).",
    )
    parser.add_argument(
        "--steps", type=int, default=400_000, help="kMC steps per temperature."
    )
    parser.add_argument(
        "--seed", type=int, default=2024, help="Base PRNG seed."
    )
    parser.add_argument(
        "--diffusion-mode",
        choices=("hop", "redistribute"),
        default="hop",
        help="Diffusion implementation: native KMCProcess.hop or 5%% redistribution.",
    )
    parser.add_argument(
        "--temperatures",
        type=float,
        nargs="+",
        default=list(DEFAULT_TEMPERATURES),
        help="Temperatures in K.",
    )
    parser.add_argument(
        "--qe-factor",
        type=float,
        default=15.0,
        help="Quasi-equilibrium scaling cap multiple over fastest non-QE surface step.",
    )
    parser.add_argument(
        "--skip-simple-model",
        action="store_true",
        help="Skip SI Table SI three-step benchmark.",
    )
    parser.add_argument(
        "--skip-log-kmc",
        action="store_true",
        help="Skip log-kMC comparison runs.",
    )
    parser.add_argument(
        "--compare-redistribute",
        action="store_true",
        help="Additionally run a 523 K 5%% redistribution comparison run.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "output",
        help="Directory where results.json and figures are written.",
    )
    parser.add_argument(
        "--plot", action="store_true", help="Write PNG figures."
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    print(
        "Methanol steam reforming on PdZn(111) — Jiang et al., J. Chem. Phys. 161, 024701 (2024)"
    )
    print(
        f"Lattice: {args.size}x{args.size} hexagonal | steps={args.steps} | diffusion={args.diffusion_mode}"
    )
    print("-" * 92)

    mkm_rows: list[dict[str, Any]] = []
    ads_kmc_rows: list[dict[str, Any]] = []
    log_kmc_rows: list[dict[str, Any]] = []

    print(
        f"{'T(K)':>5} | {'*(MKM/kMC)%':>13} | {'OH(MKM/kMC)%':>13} | "
        f"{'H2O(MKM/kMC)%':>13} | {'Sel CO2(MKM/kMC)%':>18} | {'R9/R12(kMC)':>11}"
    )
    print("-" * 92)

    for i, temp in enumerate(args.temperatures):
        sol = solve_mf_mkm(temp)
        drc = compute_drc(temp)
        mkm_entry = {
            "temperature": sol["temperature"],
            "coverages": sol["coverages"],
            "tof_co2": sol["tof_co2"],
            "tof_co": sol["tof_co"],
            "tof_total": sol["tof_total"],
            "co2_selectivity_pct": sol["co2_selectivity_pct"],
            "norm_flux": sol["norm_flux"],
            "drc": drc,
        }
        mkm_rows.append(mkm_entry)

        kmc_res = run_kmc_temperature(
            temp,
            size=args.size,
            steps=args.steps,
            mode="ads-kmc",
            diffusion_mode=args.diffusion_mode,
            qe_factor=args.qe_factor,
            seed=args.seed + i,
        )
        ads_kmc_rows.append(kmc_res)

        if not args.skip_log_kmc:
            log_steps = min(args.steps, 80_000)
            log_res = run_kmc_temperature(
                temp,
                size=min(args.size, 25),
                steps=log_steps,
                mode="log-kmc",
                diffusion_mode="hop",
                qe_factor=args.qe_factor,
                seed=args.seed + 50 + i,
            )
            log_kmc_rows.append(log_res)

        mc, kc = sol["coverages"], kmc_res["coverages"]
        r9_k = kmc_res["norm_flux"].get("R9", 0.0)
        r12_k = kmc_res["norm_flux"].get("R12", 0.0)
        print(
            f"{temp:5.0f} | "
            f"{100 * mc['E']:6.2f}/{100 * kc['E']:6.2f} | "
            f"{100 * mc['OH']:6.2f}/{100 * kc['OH']:6.2f} | "
            f"{100 * mc['H2O']:6.2f}/{100 * kc['H2O']:6.2f} | "
            f"{sol['co2_selectivity_pct']:8.2f}/{kmc_res['co2_selectivity_pct']:8.2f} | "
            f"{r9_k:5.1f}/{r12_k:5.1f}"
        )

    si_bench: list[dict[str, float]] = []
    if not args.skip_simple_model:
        print(
            "\nSI Table SI three-step ads-kMC benchmark (A + * <-> A* <-> B* -> B):"
        )
        si_bench = run_simple_ads_kmc_benchmark(
            size=min(args.size, 20),
            steps=min(args.steps, 80_000),
            seed=args.seed + 200,
        )
        for row in si_bench:
            print(
                f"  k1={row['k1']:.0e} (ratio={row['rate_ratio']:8.1e}): "
                f"kMC={row['kmc_theta_A_pct']:5.2f}% | exact={row['analytical_theta_A_pct']:5.2f}% | "
                f"paper={row['paper_theta_A_pct']:5.2f}% | err={row['kmc_error_pct']:5.2f}%"
            )

    redistribute_check: dict[str, Any] | None = None
    if args.compare_redistribute:
        print(
            "\nRunning 523 K 5% surface-redistribution comparison (--diffusion-mode redistribute)..."
        )
        redistribute_check = run_kmc_temperature(
            523.0,
            size=min(args.size, 25),
            steps=min(args.steps, 120_000),
            mode="ads-kmc",
            diffusion_mode="redistribute",
            qe_factor=args.qe_factor,
            seed=args.seed + 500,
            redistribute_interval=50,
        )
        print(
            f"  523 K redistribute: *={100 * redistribute_check['coverages']['E']:.2f}%, "
            f"OH*={100 * redistribute_check['coverages']['OH']:.2f}%, "
            f"Sel_CO2={redistribute_check['co2_selectivity_pct']:.1f}%"
        )

    summary = {
        "paper": {
            "citation": (
                "Y. Jiang, Y. Huang, H. Guo, H. Zhu, Z.-X. Chen, "
                "J. Chem. Phys. 161, 024701 (2024)"
            ),
            "doi": "https://doi.org/10.1063/5.0206139",
        },
        "parameters": {
            "size": args.size,
            "steps": args.steps,
            "seed": args.seed,
            "diffusion_mode": args.diffusion_mode,
            "qe_factor": args.qe_factor,
            "pressure_atm": TOTAL_PRESSURE_ATM,
            "feed_ratio": "CH3OH:H2O = 1:2",
            "site_area_m2": SITE_AREA_M2,
        },
        "mkm": mkm_rows,
        "ads_kmc": ads_kmc_rows,
        "log_kmc": log_kmc_rows,
        "si_benchmark": si_bench,
        "redistribute_comparison_523K": redistribute_check,
    }

    out_json = args.output_dir / "results.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved numerical summary to {out_json}")

    if args.plot:
        figs = make_plots(summary, args.output_dir)
        for fig_path in figs:
            print(f"Saved figure to {fig_path}")


if __name__ == "__main__":
    main()
