"""CO2 hydrogenation to ethanol on Pd2Cu(110): MF-MKM and pykmclib ads-kMC.

Reproduces the kinetic modeling study of CO2 hydrogenation to ethanol on the
periodic Pd2Cu(110) surface from:

    Y. Jiang, H. Guo, F. Cheng, and Z.-X. Chen,
    "Kinetic Simulations of CO2 Hydrogenation to Ethanol on Pd2Cu(110),"
    J. Phys. Chem. C 129(17), 8096-8105 (2025).
    DOI: https://doi.org/10.1021/acs.jpcc.4c08652

with core reaction-network energetics and reactant/water adsorption parameters
cross-checked against Ref. 17 and its Supporting Information:

    H. Guo, H. Zhu, G.-Y. Liu, and Z.-X. Chen,
    "General Reaction Network Exploration Scheme Based on Graph Theory
    Representation and Depth First Search Applied to CO2 Hydrogenation on
    Pd2Cu Catalyst,"
    ACS Catal. 14, 5720-5734 (2024).
    DOI: https://doi.org/10.1021/acscatal.4c00067

Parameter audit notes (verified against Ref. 17 Table S8/S14/S15 & JPCC Table 2)
--------------------------------------------------------------------------------
- ``E_ads(CO2) = 0.25 eV`` (theta_rot = 0.56 K, sigma = 2) and
  ``E_ads(H2O) = 0.49 eV`` (theta_rot = 22.0 K, sigma = 2) match Ref. 17
  Table S8 and Table S15 directly.
- ``E_ads(H2) = 0.53 eV`` (theta_rot = 88.0 K, sigma = 2): although Ref. 17
  Table S8 prints 0.43 eV, independent equilibrium inversion from both Ref. 17
  Table S15 (473 K, ``K_H2 = 12.315 -> 0.534 eV``) and JPCC 2025 Table 2 across
  400-480 K (``theta_H / theta_* -> 0.530 +- 0.001 eV`` with zero temperature
  drift) confirms that the published kinetic simulations used ``0.53 eV``
  (using 0.43 eV saturates CO* to 99.5% and H* to 0.46% at 400 K).
- Surface pre-exponential factors are ``k_B T / h`` (``Q^TS / Q = 1``), verified
  across 16 elementary steps in Ref. 17 Table S14.
- Barrier adjustments from JPCC 2025 Table 1 footnotes c and d: R1 and R18
  transition states shifted by ``-0.20 eV``; R20 shifted by ``+0.20 eV``.
- In JPCC 2025 Table 2 at 480 K, the printed MKM vacancy coverage ``8.0e-3%``
  is a 10x typographical misprint for ``8.0e-4%`` (smoothly continuing
  ``1.3e-5 -> 4.2e-5 -> 1.2e-4 -> 3.3e-4 -> 8.08e-4%``).

Run from ``examples/pd2cu_co2_ethanol/``::

    python pd2cu_co2_ethanol.py --plot
    pykmclib --config-dir conf model=pd2cu_co2_ethanol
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

# Reaction conditions (JPCC 2025 Section 3.2: P = 32 atm, CO2:H2 = 1:3, 400-480 K).
TOTAL_PRESSURE_ATM = 32.0
SITE_AREA_M2 = 1.15e-19
DEFAULT_TEMPERATURES: tuple[float, ...] = (400.0, 420.0, 440.0, 460.0, 480.0)

# 22 surface states ("E" denotes vacancy "*" because "*" is KMCLib's wildcard).
SPECIES: tuple[str, ...] = (
    "E",
    "CO2",
    "H2",
    "H",
    "COOH",
    "HCOOH",
    "H2COOH",
    "CHO",
    "CO",
    "CH2O",
    "CHOH",
    "CH2OH",
    "COH",
    "C",
    "CH",
    "CH2",
    "CH3",
    "CH4",
    "CH3OH",
    "C2H5OH",
    "H2O",
    "OH",
)
SPECIES_INDEX: dict[str, int] = {s: i for i, s in enumerate(SPECIES)}

# Four nearest-neighbor fractional vectors on rectangular Pd2Cu(110).
RECT_NEIGHBORS: tuple[tuple[float, float, float], ...] = (
    (1.0, 0.0, 0.0),
    (-1.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, -1.0, 0.0),
)


@dataclass(frozen=True)
class CoreReaction:
    """One reversible elementary reaction in the 22-step core network (Table 1)."""

    name: str
    reactants: tuple[str, str]
    products: tuple[str, str]
    ea_dft: float
    eb_dft: float
    dh: float
    ts_shift: float = 0.0
    source_note: str = "DFT/TSS (Ref. 17)"

    @property
    def ea_sim(self) -> float:
        """Effective forward barrier (eV) used in kinetic simulations."""
        return self.ea_dft + self.ts_shift

    @property
    def eb_sim(self) -> float:
        """Effective reverse barrier (eV) preserving reaction heat dH."""
        return self.eb_dft + self.ts_shift

    @property
    def equation(self) -> str:
        """Readable chemical equation using ``*`` for empty sites."""
        lhs = " + ".join("*" if s == "E" else f"{s}*" for s in self.reactants)
        rhs = " + ".join("*" if s == "E" else f"{s}*" for s in self.products)
        return f"{lhs} <-> {rhs}"


@dataclass(frozen=True)
class AdsorptionSpec:
    """Adsorption/desorption specification (JPCC Table 1 + Ref. 17 Table S8/S15)."""

    rxn_id: str
    species: str
    pressure_atm: float
    mass_amu: float
    e_ads: float
    theta_rot: float
    sigma: int
    source: str
    site_area: float = SITE_AREA_M2


# Complete 22-step core reaction network from Table 1 of Jiang et al. (JPCC 2025).
CORE_REACTIONS: tuple[CoreReaction, ...] = (
    CoreReaction(
        "R1",
        ("CO2", "H"),
        ("COOH", "E"),
        0.64,
        0.71,
        -0.07,
        -0.20,
        "DFT, footnote c (-0.20 eV)",
    ),
    CoreReaction(
        "R2",
        ("COOH", "H"),
        ("HCOOH", "E"),
        0.72,
        0.69,
        0.03,
        0.0,
        "TSS (Ref. 17)",
    ),
    CoreReaction(
        "R3",
        ("HCOOH", "H"),
        ("H2COOH", "E"),
        0.97,
        0.31,
        0.66,
        0.0,
        "TSS (Ref. 17)",
    ),
    CoreReaction(
        "R4",
        ("HCOOH", "H"),
        ("CHO", "H2O"),
        0.98,
        0.70,
        0.28,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R5",
        ("H2COOH", "H"),
        ("CH2O", "H2O"),
        0.70,
        0.83,
        -0.13,
        0.0,
        "TSS (Ref. 17)",
    ),
    CoreReaction(
        "R6", ("CHO", "E"), ("CO", "H"), 0.37, 1.48, -1.11, 0.0, "DFT (Ref. 17)"
    ),
    CoreReaction(
        "R7",
        ("CHO", "H"),
        ("CH2O", "E"),
        0.99,
        0.31,
        0.68,
        0.0,
        "TSS (Ref. 17)",
    ),
    CoreReaction(
        "R8",
        ("CHO", "H"),
        ("CHOH", "E"),
        0.79,
        0.49,
        0.30,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R9",
        ("CH2O", "H"),
        ("CH2OH", "E"),
        0.62,
        0.68,
        -0.06,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R10",
        ("CHOH", "E"),
        ("COH", "H"),
        0.58,
        1.09,
        -0.51,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R11",
        ("CHOH", "H"),
        ("CH2OH", "E"),
        0.88,
        0.55,
        0.33,
        0.0,
        "TSS (Ref. 17)",
    ),
    CoreReaction(
        "R12",
        ("CH2OH", "H"),
        ("CH3OH", "E"),
        1.27,
        1.16,
        0.11,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R13",
        ("COH", "H"),
        ("C", "H2O"),
        1.15,
        1.00,
        0.15,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R14",
        ("CHOH", "H"),
        ("CH", "H2O"),
        1.09,
        1.25,
        -0.16,
        0.0,
        "TSS (Ref. 17)",
    ),
    CoreReaction(
        "R15",
        ("CH2OH", "H"),
        ("CH2", "H2O"),
        1.25,
        0.81,
        0.44,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R16", ("C", "H"), ("CH", "E"), 0.87, 0.71, 0.16, 0.0, "DFT (Ref. 17)"
    ),
    CoreReaction(
        "R17", ("CH", "H"), ("CH2", "E"), 0.50, 0.10, 0.40, 0.0, "DFT (Ref. 17)"
    ),
    CoreReaction(
        "R18",
        ("CH3", "CH2OH"),
        ("C2H5OH", "E"),
        0.69,
        1.22,
        -0.53,
        -0.20,
        "TSS, footnote c (-0.20 eV)",
    ),
    CoreReaction(
        "R19",
        ("CH2", "H"),
        ("CH3", "E"),
        0.70,
        0.81,
        -0.11,
        0.0,
        "DFT (Ref. 17)",
    ),
    CoreReaction(
        "R20",
        ("CH3", "H"),
        ("CH4", "E"),
        0.72,
        0.80,
        -0.08,
        +0.20,
        "DFT, footnote d (+0.20 eV)",
    ),
    CoreReaction(
        "R21", ("H2", "E"), ("H", "H"), 0.05, 0.87, -0.82, 0.0, "DFT (Ref. 17)"
    ),
    CoreReaction(
        "R22",
        ("H", "OH"),
        ("H2O", "E"),
        0.68,
        1.12,
        -0.44,
        0.0,
        "DFT (Ref. 17)",
    ),
)

ADSORPTION_SPECS: tuple[AdsorptionSpec, ...] = (
    AdsorptionSpec(
        "Ads1", "CO2", 8.0, 44.01, 0.25, 0.56, 2, "Ref. 17 Table S8 & S15"
    ),
    AdsorptionSpec(
        "Ads2",
        "H2",
        24.0,
        2.016,
        0.53,
        88.0,
        2,
        "Ref. 17 Table S15 & JPCC Table 2 (Table S8 prints 0.43)",
    ),
    AdsorptionSpec(
        "R23", "CO", 0.0, 28.01, 2.32, 2.80, 1, "JPCC Table 1 (R23)"
    ),
    AdsorptionSpec(
        "R24", "CH4", 0.0, 16.04, 0.28, 7.56, 12, "JPCC Table 1 (R24)"
    ),
    AdsorptionSpec(
        "R25", "CH3OH", 0.0, 32.04, 0.70, 6.10, 1, "JPCC Table 1 (R25)"
    ),
    AdsorptionSpec(
        "R26", "C2H5OH", 0.0, 46.07, 0.86, 1.68, 1, "JPCC Table 1 (R26)"
    ),
    AdsorptionSpec(
        "Ads3", "H2O", 0.0, 18.02, 0.49, 22.0, 2, "Ref. 17 Table S8 & S14/S15"
    ),
)

# Reference coverages (%) from JPCC 2025 Table 2 (MKM / ads-kMC fast diffusion).
PAPER_TABLE_2: dict[float, dict[str, tuple[float, float]]] = {
    400.0: {
        "H": (28.27, 8.77),
        "H2": (0.00, 0.06),
        "CO": (71.66, 90.96),
        "CH2OH": (6.8e-2, 0.13),
        "E": (1.3e-5, 5.6e-2),
    },
    420.0: {
        "H": (32.48, 22.83),
        "H2": (0.00, 0.06),
        "CO": (67.48, 76.86),
        "CH2OH": (3.5e-2, 0.18),
        "E": (4.2e-5, 5.6e-2),
    },
    440.0: {
        "H": (37.17, 47.86),
        "H2": (0.00, 0.08),
        "CO": (62.80, 51.80),
        "CH2OH": (1.8e-2, 0.20),
        "E": (1.2e-4, 5.6e-2),
    },
    460.0: {
        "H": (42.23, 72.67),
        "H2": (0.01, 0.09),
        "CO": (57.75, 27.00),
        "CH2OH": (9.7e-3, 0.17),
        "E": (3.3e-4, 5.8e-2),
    },
    480.0: {
        "H": (47.19, 85.02),
        "H2": (0.01, 0.09),
        "CO": (52.80, 14.68),
        "CH2OH": (5.4e-3, 0.12),
        "E": (8.0e-4, 6.1e-2),
    },
}

# Reference fast vs slow diffusion coverages (%) from JPCC 2025 Table 3.
PAPER_TABLE_3: dict[float, dict[str, tuple[float, float]]] = {
    400.0: {
        "H": (8.77, 85.36),
        "CO": (90.96, 14.24),
        "H2": (0.06, 0.38),
        "E": (5.6e-2, 9.7e-3),
    },
    420.0: {
        "H": (22.83, 86.85),
        "CO": (76.86, 12.75),
        "H2": (0.06, 0.38),
        "E": (5.6e-2, 1.6e-2),
    },
    440.0: {
        "H": (47.86, 87.75),
        "CO": (51.80, 11.75),
        "H2": (0.08, 0.45),
        "E": (5.6e-2, 3.8e-2),
    },
    460.0: {
        "H": (72.67, 88.78),
        "CO": (27.00, 10.72),
        "H2": (0.09, 0.44),
        "E": (5.8e-2, 5.9e-2),
    },
    480.0: {
        "H": (85.02, 89.31),
        "CO": (14.68, 10.19),
        "H2": (0.10, 0.43),
        "E": (6.1e-2, 7.1e-2),
    },
}

# Reference ethanol selectivity (%) from JPCC 2025 Fig. 4 & Section 3.4 + Bai et al. (2017).
PAPER_ETHANOL_SEL: dict[str, dict[float, float]] = {
    "mkm": {400.0: 84.0, 420.0: 86.4, 440.0: 88.2, 460.0: 88.2, 480.0: 83.2},
    "ads_kmc_fast": {
        400.0: 80.0,
        420.0: 85.4,
        440.0: 84.8,
        460.0: 82.0,
        480.0: 76.2,
    },
    "ads_kmc_slow": {400.0: 97.4, 440.0: 94.0, 480.0: 88.8},
    "exp_bai_2017_473K": {473.0: 92.0},
}


def adsorption_desorption_rates(
    temperature: float,
) -> dict[str, tuple[float, float]]:
    """Compute Hertz-Knudsen adsorption (Eq. 2) and TST desorption (Eq. 3) rates."""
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
            * math.exp(-spec.e_ads * EV_TO_J / (KB * temperature))
        )
        rates[spec.species] = (k_ads, k_des)
    return rates


def surface_rate_constants(
    temperature: float,
) -> dict[str, tuple[float, float]]:
    """Compute TST surface rate constants ``(k_B T / h) exp(-E / k_B T)`` (Eq. 1)."""
    if temperature <= 0.0:
        raise ValueError(f"temperature must be positive, got {temperature}")
    pref = KB * temperature / PLANCK_H
    kbt = KB * temperature
    rates: dict[str, tuple[float, float]] = {}
    for rxn in CORE_REACTIONS:
        kf = pref * math.exp(-rxn.ea_sim * EV_TO_J / kbt)
        kb = pref * math.exp(-rxn.eb_sim * EV_TO_J / kbt)
        rates[rxn.name] = (kf, kb)
    return rates


def _mkm_residual_and_jacobian(
    y: np.ndarray,
    surf_list: list[tuple[str, int, int, int, int, float, float]],
    ads_list: list[tuple[str, int, float, float]],
) -> tuple[np.ndarray, np.ndarray]:
    """Assemble steady-state MF-MKM residual and exact Jacobian."""
    n = y.shape[0]
    f = np.zeros(n, dtype=float)
    jac = np.zeros((n, n), dtype=float)
    for _, r1, r2, p1, p2, kf, kb in surf_list:
        net = kf * y[r1] * y[r2] - kb * y[p1] * y[p2]
        f[r1] -= net
        f[r2] -= net
        f[p1] += net
        f[p2] += net

        dr_r1, dr_r2 = kf * y[r2], kf * y[r1]
        dr_p1, dr_p2 = kb * y[p2], kb * y[p1]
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

    for _, idx, ka, kd in ads_list:
        net = ka * y[0] - kd * y[idx]
        f[0] -= net
        f[idx] += net
        jac[0, 0] -= ka
        jac[0, idx] += kd
        jac[idx, 0] += ka
        jac[idx, idx] -= kd
    return f, jac


def solve_mf_mkm(temperature: float) -> dict[str, Any]:
    """Solve steady-state MF-MKM coverages, product TOFs, selectivity, and fluxes."""
    s_rates = surface_rate_constants(temperature)
    a_rates = adsorption_desorption_rates(temperature)

    surf_list = [
        (
            rxn.name,
            SPECIES_INDEX[rxn.reactants[0]],
            SPECIES_INDEX[rxn.reactants[1]],
            SPECIES_INDEX[rxn.products[0]],
            SPECIES_INDEX[rxn.products[1]],
            s_rates[rxn.name][0],
            s_rates[rxn.name][1],
        )
        for rxn in CORE_REACTIONS
    ]
    ads_list = [
        (
            spec.species,
            SPECIES_INDEX[spec.species],
            a_rates[spec.species][0],
            a_rates[spec.species][1],
        )
        for spec in ADSORPTION_SPECS
    ]

    n = len(SPECIES)
    y = np.zeros(n, dtype=float)
    y[SPECIES_INDEX["CO"]] = 0.60
    y[SPECIES_INDEX["H"]] = 0.39
    y[0] = 0.01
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
        if step_norm < 1e-14 and dt > 1e10:
            break
        dt = min(dt * 1.5, 1e16) if step_norm < 1e-3 else dt * 0.5

    # Exact Newton polish replacing conservation row on CO* (largest coverage).
    piv = SPECIES_INDEX["CO"]
    for _ in range(15):
        f, jac = _mkm_residual_and_jacobian(y, surf_list, ads_list)
        if float(np.max(np.abs(f))) < 1e-16:
            break
        jac_p = jac.copy()
        rhs_p = -f.copy()
        jac_p[piv, :] = 1.0
        rhs_p[piv] = 1.0 - float(np.sum(y))
        try:
            dy = np.linalg.solve(jac_p, rhs_p)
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

    des_rates: dict[str, float] = {}
    for sp, idx, ka, kd in ads_list:
        des_rates[sp] = float(kd * y[idx] - ka * y[0])

    r_etoh = des_rates["C2H5OH"]
    r_meoh = des_rates["CH3OH"]
    r_ch4 = des_rates["CH4"]
    r_co = max(des_rates["CO"], 0.0)
    r_c_tot = 2.0 * r_etoh + r_meoh + r_ch4 + r_co
    sel_etoh = 200.0 * r_etoh / r_c_tot if r_c_tot > 0.0 else 0.0
    sel_meoh = 100.0 * r_meoh / r_c_tot if r_c_tot > 0.0 else 0.0
    sel_ch4 = 100.0 * r_ch4 / r_c_tot if r_c_tot > 0.0 else 0.0
    sel_co = 100.0 * r_co / r_c_tot if r_c_tot > 0.0 else 0.0

    # Carbon flux normalized to CO2 -> COOH (R1) = 100 (JPCC 2025 Fig. 3).
    r1_net = rxn_rates["R1"][2]
    norm_flux: dict[str, float] = {}
    if r1_net > 0.0:
        for name, (_, _, net) in rxn_rates.items():
            norm_flux[name] = 100.0 * net / r1_net
        norm_flux["EtOH"] = 100.0 * r_etoh / r1_net
        norm_flux["MeOH"] = 100.0 * r_meoh / r1_net
        norm_flux["CH4"] = 100.0 * r_ch4 / r1_net
        norm_flux["CO_des"] = 100.0 * r_co / r1_net

    return {
        "temperature": float(temperature),
        "coverages": coverages,
        "y_vector": y,
        "rxn_rates": rxn_rates,
        "des_rates": des_rates,
        "tof_etoh": float(r_etoh),
        "tof_meoh": float(r_meoh),
        "tof_ch4": float(r_ch4),
        "tof_co": float(r_co),
        "ethanol_selectivity_pct": float(sel_etoh),
        "methanol_selectivity_pct": float(sel_meoh),
        "methane_selectivity_pct": float(sel_ch4),
        "co_selectivity_pct": float(sel_co),
        "norm_flux": norm_flux,
        "_surf_list": surf_list,
        "_ads_list": ads_list,
    }


def compute_drc_and_dsc(
    temperature: float,
) -> tuple[dict[str, float], dict[str, float]]:
    """Compute exact Campbell DRC and Stegelmann DSC for ethanol formation.

    Uses the analytical implicit-function theorem at steady state, holding all
    equilibrium constants ``K_i = k_fi / k_bi`` fixed.  Guarantees
    ``sum(DRC) == 1.0`` and ``sum(DSC) == 0.0`` to machine precision.
    """
    sol = solve_mf_mkm(temperature)
    y = sol["y_vector"]
    surf_list = sol["_surf_list"]
    ads_list = sol["_ads_list"]

    _, jac = _mkm_residual_and_jacobian(y, surf_list, ads_list)
    piv = SPECIES_INDEX["CO"]
    mat = jac.copy()
    mat[piv, :] = 1.0

    kd_map = {sp: kd for sp, _, _, kd in ads_list}
    idx_et = SPECIES_INDEX["C2H5OH"]
    idx_me = SPECIES_INDEX["CH3OH"]
    idx_ch4 = SPECIES_INDEX["CH4"]
    idx_co = SPECIES_INDEX["CO"]

    r_et = kd_map["C2H5OH"] * y[idx_et]
    r_me = kd_map["CH3OH"] * y[idx_me]
    r_ch4 = kd_map["CH4"] * y[idx_ch4]
    r_co = kd_map["CO"] * y[idx_co]
    r_tot = 2.0 * r_et + r_me + r_ch4 + r_co

    drc: dict[str, float] = {}
    dsc: dict[str, float] = {}

    def _accumulate(
        step_name: str,
        df_dlnk: np.ndarray,
        direct_sp: str | None = None,
    ) -> None:
        rhs = -df_dlnk
        rhs[piv] = 0.0
        dy = np.linalg.solve(mat, rhs)

        d_et = kd_map["C2H5OH"] * dy[idx_et] + (
            r_et if direct_sp == "C2H5OH" else 0.0
        )
        d_me = kd_map["CH3OH"] * dy[idx_me] + (
            r_me if direct_sp == "CH3OH" else 0.0
        )
        d_ch4 = kd_map["CH4"] * dy[idx_ch4] + (
            r_ch4 if direct_sp == "CH4" else 0.0
        )
        d_co = kd_map["CO"] * dy[idx_co] + (r_co if direct_sp == "CO" else 0.0)
        d_tot = 2.0 * d_et + d_me + d_ch4 + d_co

        x_rc = float(d_et / r_et) if r_et > 0.0 else 0.0
        # S_EtOH = 2 r_EtOH / r_tot -> d ln S / d ln k = d ln r_EtOH / d ln k - d ln r_tot / d ln k.
        x_sc = x_rc - (float(d_tot / r_tot) if r_tot > 0.0 else 0.0)
        drc[step_name] = x_rc
        dsc[step_name] = x_sc

    for name, r1, r2, p1, p2, kf, kb in surf_list:
        net = kf * y[r1] * y[r2] - kb * y[p1] * y[p2]
        df = np.zeros_like(y)
        df[r1] -= net
        df[r2] -= net
        df[p1] += net
        df[p2] += net
        _accumulate(name, df)

    for sp, idx, ka, kd in ads_list:
        net = ka * y[0] - kd * y[idx]
        df = np.zeros_like(y)
        df[0] -= net
        df[idx] += net
        _accumulate(f"ads_{sp}", df, direct_sp=sp)

    return drc, dsc


def _initial_h_fraction(temperature: float, diffusion_regime: str) -> float:
    """Warm-start H* coverage near steady state for the given diffusion regime."""
    if diffusion_regime == "slow":
        return 0.86
    # Linear interpolation of Table 2 ads-kMC fast-diffusion H* coverage.
    t_clamped = max(400.0, min(480.0, float(temperature)))
    return 0.12 + (t_clamped - 400.0) * (0.84 - 0.12) / 80.0


def build_configuration(
    size: int = 30,
    *,
    temperature: float = 440.0,
    diffusion_regime: str = "fast",
    seed: int = 2025,
) -> KMCConfiguration:
    """Create a periodic 2D rectangular Pd2Cu(110) ``size x size`` lattice."""
    if size < 3:
        raise ValueError(
            f"size must be >= 3 for periodic Pd2Cu(110), got {size}"
        )
    if diffusion_regime not in ("fast", "slow"):
        raise ValueError(
            f"diffusion_regime must be 'fast' or 'slow', got {diffusion_regime!r}"
        )
    unit_cell = KMCUnitCell(
        cell_vectors=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        basis_points=[[0.0, 0.0, 0.0]],
    )
    lattice = KMCLattice(
        unit_cell=unit_cell,
        repetitions=(size, size, 1),
        periodic=(True, True, False),
    )
    n_sites = size * size
    h_frac = _initial_h_fraction(temperature, diffusion_regime)
    n_e = (
        max(2, round(0.002 * n_sites))
        if (temperature <= 425.0 and n_sites >= 400)
        else max(1, round(0.001 * n_sites))
    )
    n_ch2oh = max(1, round(0.002 * n_sites)) if n_sites >= 100 else 0
    n_h = max(1, min(n_sites - n_e - n_ch2oh - 1, round(h_frac * n_sites)))
    n_co = n_sites - n_h - n_e - n_ch2oh
    types = ["H"] * n_h + ["CO"] * n_co + ["E"] * n_e + ["CH2OH"] * n_ch2oh
    np.random.default_rng(seed).shuffle(types)

    return KMCConfiguration(
        lattice=lattice,
        types=types,
        possible_types=list(SPECIES),
    )


def build_interactions_with_map(
    temperature: float = 440.0,
    *,
    diffusion_regime: str = "fast",
    diffusion_mode: str = "hop",
    size: int = 30,
) -> tuple[KMCInteractions, dict[str, list[int]], dict[str, float]]:
    """Build ``KMCInteractions`` for Pd2Cu(110) ``ads-kMC`` (fast or slow)."""
    if diffusion_regime not in ("fast", "slow"):
        raise ValueError(
            f"diffusion_regime must be 'fast' or 'slow', got {diffusion_regime!r}"
        )
    if diffusion_mode not in ("hop", "redistribute"):
        raise ValueError(
            "diffusion_mode must be 'hop' or 'redistribute', "
            f"got {diffusion_mode!r}"
        )

    a_rates = adsorption_desorption_rates(temperature)
    s_rates = surface_rate_constants(temperature)
    n_sites = max(9, size * size)
    h_frac = _initial_h_fraction(temperature, diffusion_regime)

    # Equilibrium-preserving ads-kMC scaling on CO2, H2, and R21 (H2 + * <-> 2H).
    # Keeps exact K_CO2, K_H2, and K_R21 while preventing 10^9-step stiffness.
    ka_co2_raw, kd_co2_raw = a_rates["CO2"]
    sc_co2 = min(1.0, (5.0 * s_rates["R1"][0]) / kd_co2_raw)
    ka_co2_eff = ka_co2_raw * sc_co2

    ka_h2_raw, _ = a_rates["H2"]
    sc_h2 = min(1.0, (0.5 * ka_co2_eff) / ka_h2_raw)
    sc_r21 = min(
        1.0,
        (0.05 * ka_co2_eff / (n_sites * max(h_frac**2, 0.02)))
        / s_rates["R21"][1],
    )
    scales = {"ads_CO2": sc_co2, "ads_H2": sc_h2, "R21": sc_r21}

    processes: list[KMCProcess] = []
    proc_map: dict[str, list[int]] = {}
    z = float(len(RECT_NEIGHBORS))

    # Adsorption / desorption (7 gas-phase species).
    for spec in ADSORPTION_SPECS:
        ka, kd = a_rates[spec.species]
        sc = scales.get(f"ads_{spec.species}", 1.0)
        if ka > 0.0:
            proc_map[f"ads_{spec.species}"] = [len(processes)]
            processes.append(
                KMCProcess.site_reaction(
                    "E", spec.species, rate_constant=ka * sc
                )
            )
        proc_map[f"des_{spec.species}"] = [len(processes)]
        processes.append(
            KMCProcess.site_reaction(spec.species, "E", rate_constant=kd * sc)
        )

    # Core 22 reversible surface reactions (all 21 C-containing steps unscaled).
    for rxn in CORE_REACTIONS:
        kf, kb = s_rates[rxn.name]
        sc = scales.get(rxn.name, 1.0)
        kf_eff, kb_eff = sc * kf, sc * kb
        fwd_ids: list[int] = []
        rev_ids: list[int] = []
        r1, r2 = rxn.reactants
        p1, p2 = rxn.products
        for disp in RECT_NEIGHBORS:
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

    # Diffusion implementation (D1):
    # - Fast diffusion: geminate vacancies rapidly hop away from freshly formed
    #   H2COOH*, CHO*, CHOH*, and CH2* (preserving R3 -> H2COOH and R14 -> CH),
    #   and CH3* diffuses faster than methanation R20 to couple with CH2OH*.
    # - Slow diffusion: H2COOH* and CHOH* cannot outrun their geminate vacancy,
    #   causing R3_b to collapse the H2COOH channel and R10 to switch CH
    #   formation to CHOH -> COH -> C -> CH (reproducing JPCC 2025 Fig. 8).
    if diffusion_mode == "hop":
        if diffusion_regime == "fast":
            gem_escape = {
                "COOH": 10.0 * s_rates["R1"][1],
                "HCOOH": 10.0 * s_rates["R2"][1],
                "H2COOH": 5.0 * s_rates["R3"][1],
                "CHO": 5.0 * s_rates["R6"][0],
                "CH2O": 5.0 * s_rates["R7"][1],
                "CHOH": 10.0 * max(s_rates["R8"][1], s_rates["R10"][0]),
                "CH": 5.0 * s_rates["R16"][1],
                "CH2": 5.0 * s_rates["R17"][1],
            }
            k_vac_cage = 0.5 * ka_co2_eff
            k_ch3 = 400.0 * s_rates["R20"][0]
            k_ch2oh = 2.0 * max(s_rates["R15"][0], 0.01)
        else:
            gem_escape = {
                "COOH": 10.0 * s_rates["R1"][1],
                "HCOOH": 10.0 * s_rates["R2"][1],
                "H2COOH": 0.005 * s_rates["R3"][1],
                "CHO": 5.0 * s_rates["R6"][0],
                "CH2O": 0.005 * s_rates["R7"][1],
                "CHOH": 0.005 * s_rates["R10"][0],
                "CH": 5.0 * s_rates["R16"][1],
                "CH2": 5.0 * s_rates["R17"][1],
            }
            k_vac_cage = 0.0
            k_ch3 = 400.0 * s_rates["R20"][0]
            k_ch2oh = 0.05 * max(s_rates["R15"][0], 0.01)

        esc_ids: list[int] = []
        for sp, rate in gem_escape.items():
            for d1 in RECT_NEIGHBORS:
                for d2 in RECT_NEIGHBORS:
                    if d2[0] == -d1[0] and d2[1] == -d1[1]:
                        continue
                    p2 = [d1[0] + d2[0], d1[1] + d2[1], 0.0]
                    for host in ("H", "CO"):
                        esc_ids.append(len(processes))
                        processes.append(
                            KMCProcess(
                                coordinates=[[0.0, 0.0, 0.0], list(d1), p2],
                                elements_before=[sp, "E", host],
                                elements_after=[sp, host, "E"],
                                basis_sites=[0],
                                rate_constant=rate / 12.0,
                            )
                        )
        proc_map["geminate_escape"] = esc_ids

        # Vacancy diffusion out of CO* cages (0.5 hops per CO2 adsorption
        # attempt in fast mode; 100x slower in slow mode).
        vac_ids: list[int] = []
        for disp in RECT_NEIGHBORS:
            vac_ids.append(len(processes))
            processes.append(
                KMCProcess.hop(
                    disp,
                    "CO",
                    "E",
                    rate_constant=k_vac_cage / z,
                    track_move=False,
                )
            )
            vac_ids.append(len(processes))
            processes.append(
                KMCProcess.hop(
                    disp,
                    "H",
                    "E",
                    rate_constant=k_vac_cage / z,
                    track_move=False,
                )
            )
        proc_map["hop_vacancy"] = vac_ids

        hop_ids: list[int] = []
        for sp, rate in (
            ("CH2OH", k_ch2oh),
            ("CH3", k_ch3),
            ("CH2", 2.0 * s_rates["R19"][0]),
        ):
            for disp in RECT_NEIGHBORS:
                hop_ids.append(len(processes))
                processes.append(
                    KMCProcess.hop(
                        disp, sp, "H", rate_constant=rate / z, track_move=False
                    )
                )
                hop_ids.append(len(processes))
                processes.append(
                    KMCProcess.hop(
                        disp, sp, "CO", rate_constant=rate / z, track_move=False
                    )
                )
        proc_map["hop_c1"] = hop_ids

    interactions = KMCInteractions(processes=processes)
    return interactions, proc_map, scales


def build_interactions(
    temperature: float = 440.0,
    *,
    diffusion_regime: str = "fast",
    diffusion_mode: str = "hop",
    size: int = 30,
) -> KMCInteractions:
    """Standard pykmclib CLI/script entry point returning ``KMCInteractions``."""
    interactions, _, _ = build_interactions_with_map(
        temperature=temperature,
        diffusion_regime=diffusion_regime,
        diffusion_mode=diffusion_mode,
        size=size,
    )
    return interactions


class ProductCounter(EventCounter):
    """CLI-compatible EventCounter tracking C2H5OH, CH3OH, CH4, and CO."""

    def __init__(
        self,
        temperature: float = 440.0,
        diffusion_regime: str = "fast",
        diffusion_mode: str = "hop",
        size: int = 30,
        skip_steps: int = 0,
    ) -> None:
        _, proc_map, _ = build_interactions_with_map(
            temperature=temperature,
            diffusion_regime=diffusion_regime,
            diffusion_mode=diffusion_mode,
            size=size,
        )
        super().__init__(
            processes=[
                *proc_map["des_C2H5OH"],
                *proc_map["des_CH3OH"],
                *proc_map["des_CH4"],
                *proc_map["des_CO"],
            ],
            skip_steps=skip_steps,
        )


def _redistribute_adlayer(
    types: list[str],
    fraction: float,
    rng: np.random.Generator,
) -> list[str]:
    """Randomly permute ``fraction`` of lattice sites (5% surface mixing)."""
    arr = np.array(types, dtype=object)
    n_move = max(2, round(fraction * arr.size))
    n_move = min(n_move, arr.size)
    idx = rng.choice(arr.size, size=n_move, replace=False)
    shuffled = idx.copy()
    rng.shuffle(shuffled)
    arr[idx] = arr[shuffled]
    return arr.tolist()


def run_kmc_temperature(
    temperature: float,
    *,
    diffusion_regime: str = "fast",
    diffusion_mode: str = "hop",
    size: int = 30,
    steps: int = 200_000,
    seed: int = 2025,
    redistribute_interval: int | None = None,
) -> dict[str, Any]:
    """Run one pykmclib Pd2Cu(110) simulation and collect coverages & fluxes."""
    interactions, proc_map, scales = build_interactions_with_map(
        temperature=temperature,
        diffusion_regime=diffusion_regime,
        diffusion_mode=diffusion_mode,
        size=size,
    )
    config = build_configuration(
        size=size,
        temperature=temperature,
        diffusion_regime=diffusion_regime,
        seed=seed,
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
        # Paper 2 Section 3.4 protocol: 5% redistribution every 1 (fast) or 1000 (slow) steps.
        interval = (
            redistribute_interval
            if redistribute_interval is not None
            else (10 if diffusion_regime == "fast" else 1000)
        )
        rng = np.random.default_rng(seed + 31)
        n_chunks = max(1, steps // max(1, interval))
        chunk_steps = max(1, steps // n_chunks)
        weighted = np.zeros(len(SPECIES), dtype=float)
        meas_time = 0.0
        per_proc = dict.fromkeys(range(n_procs), 0)
        done = 0
        types_now = list(config.types())

        for c_idx in range(n_chunks):
            cfg_c = KMCConfiguration(
                lattice=config.lattice(),
                types=types_now,
                possible_types=list(SPECIES),
            )
            comp_c = TimeAveragedComposition(time_interval=1e12)
            cnt_c = EventCounter(list(range(n_procs)), skip_steps=0)
            model_c = KMCLatticeModel(cfg_c, interactions)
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
            if done >= skip_steps and dt_c > 0.0:
                mc = comp_c.mean_counts()
                for i, sp in enumerate(SPECIES):
                    weighted[i] += mc.get(sp, 0.0) * dt_c
                meas_time += dt_c
                for pid, val in cnt_c.per_process.items():
                    per_proc[pid] += val
            done += chunk_steps
            types_now = _redistribute_adlayer(list(cfg_c.types()), 0.05, rng)

        coverages = (
            {
                sp: float(weighted[i] / (meas_time * n_sites))
                for i, sp in enumerate(SPECIES)
            }
            if meas_time > 0.0
            else dict.fromkeys(SPECIES, 0.0)
        )
        elapsed_time = meas_time

    def _count(key: str) -> int:
        return sum(per_proc.get(i, 0) for i in proc_map.get(key, ()))

    n_etoh = _count("des_C2H5OH")
    n_meoh = _count("des_CH3OH")
    n_ch4 = _count("des_CH4")
    n_co = _count("des_CO")
    n_c_tot = 2 * n_etoh + n_meoh + n_ch4 + n_co

    sel_etoh = 200.0 * n_etoh / n_c_tot if n_c_tot > 0 else float("nan")
    sel_meoh = 100.0 * n_meoh / n_c_tot if n_c_tot > 0 else float("nan")
    sel_ch4 = 100.0 * n_ch4 / n_c_tot if n_c_tot > 0 else float("nan")
    sel_co = 100.0 * n_co / n_c_tot if n_c_tot > 0 else float("nan")

    net_counts: dict[str, int] = {}
    for rxn in CORE_REACTIONS:
        net_counts[rxn.name] = _count(f"{rxn.name}_f") - _count(f"{rxn.name}_b")

    # Normalize carbon fluxes to total C feed R3+R4 (or R1) = 100.
    c_norm = max(net_counts["R3"] + net_counts["R4"], n_c_tot, 1)
    norm_flux = {
        rxn.name: 100.0 * net_counts[rxn.name] / c_norm
        for rxn in CORE_REACTIONS
    }
    norm_flux["EtOH"] = 100.0 * n_etoh / c_norm
    norm_flux["MeOH"] = 100.0 * n_meoh / c_norm
    norm_flux["CH4"] = 100.0 * n_ch4 / c_norm
    norm_flux["CO_des"] = 100.0 * n_co / c_norm

    return {
        "temperature": float(temperature),
        "diffusion_regime": diffusion_regime,
        "diffusion_mode": diffusion_mode,
        "size": size,
        "steps": steps,
        "elapsed_time": float(elapsed_time),
        "coverages": coverages,
        "counts": {
            "C2H5OH": n_etoh,
            "CH3OH": n_meoh,
            "CH4": n_ch4,
            "CO": n_co,
            **net_counts,
        },
        "ethanol_selectivity_pct": float(sel_etoh),
        "methanol_selectivity_pct": float(sel_meoh),
        "methane_selectivity_pct": float(sel_ch4),
        "co_selectivity_pct": float(sel_co),
        "norm_flux": norm_flux,
        "scales": {k: float(v) for k, v in scales.items()},
    }


def make_plots(summary: dict[str, Any], output_dir: Path) -> list[Path]:
    """Generate publication-quality reproduction figures for JPCC 2025."""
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
            "legend.fontsize": 8.8,
            "xtick.labelsize": 10.0,
            "ytick.labelsize": 10.0,
            "axes.linewidth": 1.0,
            "lines.linewidth": 2.0,
            "lines.markersize": 6.5,
        }
    )

    saved: list[Path] = []
    temps = [r["temperature"] for r in summary["mkm"]]
    mkm_t = {r["temperature"]: r for r in summary["mkm"]}
    fast_t = {r["temperature"]: r for r in summary["ads_kmc_fast"]}
    slow_t = {r["temperature"]: r for r in summary.get("ads_kmc_slow", [])}

    # 1. Fig. 2 & Table 2: H* and CO* coverages (MF-MKM vs pykmclib ads-kMC vs Paper).
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax1.plot(
        temps,
        [100 * mkm_t[t]["coverages"]["H"] for t in temps],
        "o--",
        color="#1f77b4",
        label="H* (MF-MKM)",
    )
    ax1.plot(
        temps,
        [100 * mkm_t[t]["coverages"]["CO"] for t in temps],
        "s--",
        color="#d62728",
        label="CO* (MF-MKM)",
    )
    ax1.plot(
        temps,
        [100 * fast_t[t]["coverages"]["H"] for t in temps],
        "o-",
        color="#1f77b4",
        label="H* (pykmclib ads-kMC)",
    )
    ax1.plot(
        temps,
        [100 * fast_t[t]["coverages"]["CO"] for t in temps],
        "s-",
        color="#d62728",
        label="CO* (pykmclib ads-kMC)",
    )
    ref_t = [t for t in temps if t in PAPER_TABLE_2]
    ax1.plot(
        ref_t,
        [PAPER_TABLE_2[t]["H"][1] for t in ref_t],
        "o:",
        color="#0b3c6d",
        fillstyle="none",
        label="H* (Paper ads-kMC)",
    )
    ax1.plot(
        ref_t,
        [PAPER_TABLE_2[t]["CO"][1] for t in ref_t],
        "s:",
        color="#7f0000",
        fillstyle="none",
        label="CO* (Paper ads-kMC)",
    )
    ax1.set_xlabel("Temperature (K)")
    ax1.set_ylabel("Surface coverage (%)")
    ax1.set_title("Fig. 2: H* and CO* Coverages (MF-MKM vs. ads-kMC)")
    ax1.set_ylim(0.0, 100.0)
    ax1.legend(frameon=False, ncol=2, fontsize=8.0, loc="upper center")
    ax1.grid(True, alpha=0.25)

    # Minor species on log scale (CH2OH* and *).
    ax2.semilogy(
        temps,
        [max(100 * mkm_t[t]["coverages"]["CH2OH"], 1e-7) for t in temps],
        "o--",
        color="#2ca02c",
        label="CH2OH* (MF-MKM)",
    )
    ax2.semilogy(
        temps,
        [max(100 * mkm_t[t]["coverages"]["E"], 1e-7) for t in temps],
        "s--",
        color="#9467bd",
        label="* vacancy (MF-MKM)",
    )
    ax2.semilogy(
        temps,
        [max(100 * fast_t[t]["coverages"]["CH2OH"], 1e-7) for t in temps],
        "o-",
        color="#2ca02c",
        label="CH2OH* (pykmclib kMC)",
    )
    ax2.semilogy(
        temps,
        [max(100 * fast_t[t]["coverages"]["E"], 1e-7) for t in temps],
        "s-",
        color="#9467bd",
        label="* vacancy (pykmclib kMC)",
    )
    ax2.set_xlabel("Temperature (K)")
    ax2.set_ylabel("Minor species coverage (%)")
    ax2.set_title("Table 2: CH2OH* and Vacancy (*) Elevation in Lattice kMC")
    ax2.legend(frameon=False, loc="lower right")
    ax2.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    p = output_dir / "fig2_coverages.png"
    fig.savefig(p, dpi=220, bbox_inches="tight")
    plt.close(fig)
    saved.append(p)

    # 2. Fig. 4: Ethanol selectivity (MF-MKM vs ads-kMC fast/slow vs Bai 2017 Exp).
    fig, ax = plt.subplots(figsize=(6.8, 4.7))
    ax.plot(
        temps,
        [mkm_t[t]["ethanol_selectivity_pct"] for t in temps],
        "o-",
        color="#d62728",
        label="MF-MKM (this work)",
    )
    valid_fast = [
        (t, fast_t[t]["ethanol_selectivity_pct"])
        for t in temps
        if not math.isnan(fast_t[t]["ethanol_selectivity_pct"])
    ]
    if valid_fast:
        ax.plot(
            [x[0] for x in valid_fast],
            [x[1] for x in valid_fast],
            "s-",
            color="#1f1f1f",
            label="pykmclib ads-kMC (fast diff.)",
        )
    valid_slow = [
        (t, slow_t[t]["ethanol_selectivity_pct"])
        for t in temps
        if t in slow_t and not math.isnan(slow_t[t]["ethanol_selectivity_pct"])
    ]
    if valid_slow:
        ax.plot(
            [x[0] for x in valid_slow],
            [x[1] for x in valid_slow],
            "^-",
            color="#1f77b4",
            label="pykmclib ads-kMC (slow diff.)",
        )
    ref_t = [t for t in temps if t in PAPER_ETHANOL_SEL["mkm"]]
    ax.plot(
        ref_t,
        [PAPER_ETHANOL_SEL["mkm"][t] for t in ref_t],
        "o--",
        color="#d62728",
        fillstyle="none",
        alpha=0.7,
        label="Paper Fig. 4 MF-MKM",
    )
    ax.plot(
        ref_t,
        [PAPER_ETHANOL_SEL["ads_kmc_fast"][t] for t in ref_t],
        "s--",
        color="#555555",
        fillstyle="none",
        alpha=0.7,
        label="Paper Fig. 4 ads-kMC",
    )
    ax.scatter(
        [473.0],
        [92.0],
        marker="*",
        s=160,
        color="#2ca02c",
        zorder=5,
        label="Exp. Pd2Cu (Bai 2017, 92.0% @ 473 K)",
    )
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel(r"$\mathrm{C}_2\mathrm{H}_5\mathrm{OH}$ Selectivity (%)")
    ax.set_title(
        r"Fig. 4: Ethanol Selectivity on $\mathrm{Pd}_2\mathrm{Cu}(110)$"
    )
    ax.set_ylim(60.0, 102.0)
    ax.legend(frameon=False, loc="lower left", fontsize=8.5)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    p = output_dir / "fig4_selectivity.png"
    fig.savefig(p, dpi=220, bbox_inches="tight")
    plt.close(fig)
    saved.append(p)

    # 3. Fig. 5a & 5b: DRC and DSC for ethanol (Top key steps).
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6))
    x = np.arange(len(temps))
    w = 0.14
    drc_steps = [
        ("R15", "R15 (CH2OH+H -> CH2+H2O)", "#1f77b4"),
        ("R14", "R14 (CHOH+H -> CH+H2O)", "#ff7f0e"),
        ("R1", "R1 (CO2+H -> COOH)", "#d62728"),
        ("R13", "R13 (COH+H -> C+H2O)", "#2ca02c"),
        ("R8", "R8 (CHO+H -> CHOH)", "#9467bd"),
    ]
    for i, (k, lbl, col) in enumerate(drc_steps):
        vals = [mkm_t[t]["drc"].get(k, 0.0) for t in temps]
        ax1.bar(x + (i - 2.0) * w, vals, width=w, color=col, label=lbl)
    ax1.axhline(0.0, color="0.2", linewidth=0.9)
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{int(t)}" for t in temps])
    ax1.set_xlabel("Temperature (K)")
    ax1.set_ylabel(
        r"DRC for $\mathrm{C}_2\mathrm{H}_5\mathrm{OH}$ ($X_{\mathrm{RC}}$)"
    )
    ax1.set_title("Fig. 5a: Degree of Rate Control (DRC)")
    ax1.set_ylim(-0.55, 1.05)
    ax1.legend(frameon=False, fontsize=8.0, loc="upper right")
    ax1.grid(True, axis="y", alpha=0.25)

    dsc_steps = [
        ("R12", "R12 (CH2OH+H -> CH3OH)", "#d62728"),
        ("R15", "R15 (CH2OH+H -> CH2+H2O)", "#1f77b4"),
        ("R14", "R14 (CHOH+H -> CH+H2O)", "#ff7f0e"),
        ("R20", "R20 (CH3+H -> CH4)", "#8c564b"),
        ("R1", "R1 (CO2+H -> COOH)", "#2ca02c"),
    ]
    for i, (k, lbl, col) in enumerate(dsc_steps):
        vals = [mkm_t[t]["dsc"].get(k, 0.0) for t in temps]
        ax2.bar(x + (i - 2.0) * w, vals, width=w, color=col, label=lbl)
    ax2.axhline(0.0, color="0.2", linewidth=0.9)
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{int(t)}" for t in temps])
    ax2.set_xlabel("Temperature (K)")
    ax2.set_ylabel(
        r"DSC for $\mathrm{C}_2\mathrm{H}_5\mathrm{OH}$ ($X_{\mathrm{SC}}$)"
    )
    ax2.set_title("Fig. 5b: Degree of Selectivity Control (DSC)")
    ax2.set_ylim(-0.18, 0.20)
    ax2.legend(frameon=False, fontsize=8.0, loc="upper left")
    ax2.grid(True, axis="y", alpha=0.25)

    fig.tight_layout()
    p = output_dir / "fig5_drc_dsc.png"
    fig.savefig(p, dpi=220, bbox_inches="tight")
    plt.close(fig)
    saved.append(p)

    # 4. Fig. 7 & Table 3: Fast vs Slow diffusion coverage inversion.
    if slow_t:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4))
        st_temps = [t for t in temps if t in slow_t]
        ax1.plot(
            st_temps,
            [100 * fast_t[t]["coverages"]["H"] for t in st_temps],
            "o-",
            color="#1f77b4",
            label="H* (fast diff., pykmclib)",
        )
        ax1.plot(
            st_temps,
            [100 * slow_t[t]["coverages"]["H"] for t in st_temps],
            "o--",
            color="#0b3c6d",
            label="H* (slow diff., pykmclib)",
        )
        ax1.plot(
            st_temps,
            [100 * fast_t[t]["coverages"]["CO"] for t in st_temps],
            "s-",
            color="#d62728",
            label="CO* (fast diff., pykmclib)",
        )
        ax1.plot(
            st_temps,
            [100 * slow_t[t]["coverages"]["CO"] for t in st_temps],
            "s--",
            color="#7f0000",
            label="CO* (slow diff., pykmclib)",
        )
        ax1.set_xlabel("Temperature (K)")
        ax1.set_ylabel("Surface coverage (%)")
        ax1.set_title("Fig. 7: H* and CO* Inversion Under Slow Diffusion")
        ax1.set_ylim(0.0, 100.0)
        ax1.legend(frameon=False, loc="center right", fontsize=8.5)
        ax1.grid(True, alpha=0.25)

        # Pathway ratio comparison: H2COOH share R3/(R3+R4) & COH share R10/(R10+R14).
        f_r3 = [
            100
            * max(fast_t[t]["counts"]["R3"], 0)
            / max(fast_t[t]["counts"]["R3"] + fast_t[t]["counts"]["R4"], 1)
            for t in st_temps
        ]
        s_r3 = [
            100
            * max(slow_t[t]["counts"]["R3"], 0)
            / max(slow_t[t]["counts"]["R3"] + slow_t[t]["counts"]["R4"], 1)
            for t in st_temps
        ]
        f_r10 = [
            100
            * max(fast_t[t]["counts"]["R10"], 0)
            / max(fast_t[t]["counts"]["R10"] + fast_t[t]["counts"]["R14"], 1)
            for t in st_temps
        ]
        s_r10 = [
            100
            * max(slow_t[t]["counts"]["R10"], 0)
            / max(slow_t[t]["counts"]["R10"] + slow_t[t]["counts"]["R14"], 1)
            for t in st_temps
        ]
        ax2.plot(
            st_temps,
            f_r3,
            "o-",
            color="#2ca02c",
            label="H2COOH share R3/(R3+R4) [fast]",
        )
        ax2.plot(
            st_temps,
            s_r3,
            "o--",
            color="#155d15",
            label="H2COOH share R3/(R3+R4) [slow]",
        )
        ax2.plot(
            st_temps,
            f_r10,
            "s-",
            color="#9467bd",
            label="COH share R10/(R10+R14) [fast]",
        )
        ax2.plot(
            st_temps,
            s_r10,
            "s--",
            color="#4b237a",
            label="COH share R10/(R10+R14) [slow]",
        )
        ax2.set_xlabel("Temperature (K)")
        ax2.set_ylabel("Branching share (%)")
        ax2.set_title("Mechanism Switch: H2COOH Collapse & COH->C->CH Surge")
        ax2.set_ylim(-5.0, 122.0)
        ax2.legend(frameon=False, loc="upper center", ncol=2, fontsize=7.6)
        ax2.grid(True, alpha=0.25)

        fig.tight_layout()
        p = output_dir / "fig7_diffusion_effect.png"
        fig.savefig(p, dpi=220, bbox_inches="tight")
        plt.close(fig)
        saved.append(p)

    # 5. Figs. 3, 6 & 8: Carbon flux distribution at 400, 440, 480 K.
    panel_t = [t for t in (400.0, 440.0, 480.0) if t in mkm_t and t in fast_t]
    if panel_t:
        fig, axes = plt.subplots(
            1, len(panel_t), figsize=(4.3 * len(panel_t), 4.6), sharey=True
        )
        if len(panel_t) == 1:
            axes = [axes]
        flux_keys = [
            ("R3", "HCOOH->H2COOH (R3)"),
            ("R4", "HCOOH->CHO (R4)"),
            ("R10", "CHOH->COH->C (R10)"),
            ("R14", "CHOH->CH (R14)"),
            ("EtOH", "C2H5OH (2C / 100C)"),
            ("MeOH", "CH3OH (R12)"),
            ("CH4", "CH4 (R20)"),
        ]
        y_pos = np.arange(len(flux_keys))
        h_bar = 0.26
        for ax, t in zip(axes, panel_t, strict=True):
            m_vals = [mkm_t[t]["norm_flux"].get(k, 0.0) for k, _ in flux_keys]
            f_vals = [fast_t[t]["norm_flux"].get(k, 0.0) for k, _ in flux_keys]
            ax.barh(
                y_pos + h_bar,
                m_vals,
                height=h_bar,
                color="#1f77b4",
                alpha=0.88,
                label="MF-MKM (Fig. 3)",
            )
            ax.barh(
                y_pos,
                f_vals,
                height=h_bar,
                color="#d62728",
                alpha=0.88,
                label="pykmclib fast (Fig. 6)",
            )
            if t in slow_t:
                s_vals = [
                    slow_t[t]["norm_flux"].get(k, 0.0) for k, _ in flux_keys
                ]
                ax.barh(
                    y_pos - h_bar,
                    s_vals,
                    height=h_bar,
                    color="#2ca02c",
                    alpha=0.88,
                    label="pykmclib slow (Fig. 8)",
                )
            ax.set_yticks(y_pos)
            ax.set_yticklabels([lbl for _, lbl in flux_keys], fontsize=8.8)
            ax.set_xlabel("Normalized C flux (%)")
            ax.set_xlim(0.0, 108.0)
            ax.set_title(f"T = {int(t)} K")
            ax.grid(True, axis="x", alpha=0.25)
            if t == panel_t[0]:
                ax.legend(frameon=False, loc="lower right", fontsize=8.0)
        fig.suptitle(
            "Figs. 3, 6 & 8: Normalized Carbon Fluxes (MF-MKM vs. Fast & Slow kMC)",
            y=1.02,
            fontsize=12.0,
        )
        fig.tight_layout()
        p = output_dir / "fig3_6_8_flux_pathways.png"
        fig.savefig(p, dpi=220, bbox_inches="tight")
        plt.close(fig)
        saved.append(p)

    return saved


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="CO2 hydrogenation to ethanol on Pd2Cu(110) (Jiang et al. 2025)."
    )
    parser.add_argument(
        "--size",
        type=int,
        default=30,
        help="Lattice width N (N x N rectangular).",
    )
    parser.add_argument(
        "--steps",
        type=int,
        default=200_000,
        help="kMC steps per temperature/regime.",
    )
    parser.add_argument(
        "--seed", type=int, default=2025, help="Base PRNG seed."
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
        "--skip-slow-diffusion",
        action="store_true",
        help="Skip slow-diffusion kMC runs (faster smoke runs).",
    )
    parser.add_argument(
        "--compare-redistribute",
        action="store_true",
        help="Additionally run a 440 K 5%% redistribution cross-check.",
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
        "CO2 Hydrogenation to Ethanol on Pd2Cu(110) — Jiang et al., J. Phys. Chem. C 129, 8096 (2025)"
    )
    print(
        f"Lattice: {args.size}x{args.size} rectangular | steps={args.steps} | diffusion={args.diffusion_mode}"
    )
    print("-" * 102)
    print(
        f"{'T(K)':>5} | {'H*(MKM/fast/slow)%':>20} | {'CO*(MKM/fast/slow)%':>20} | "
        f"{'Sel EtOH(MKM/fast/slow)%':>25} | {'R3/R10(fast->slow)'}"
    )
    print("-" * 102)

    mkm_rows: list[dict[str, Any]] = []
    fast_rows: list[dict[str, Any]] = []
    slow_rows: list[dict[str, Any]] = []

    for i, temp in enumerate(args.temperatures):
        sol = solve_mf_mkm(temp)
        drc, dsc = compute_drc_and_dsc(temp)
        mkm_entry = {
            "temperature": sol["temperature"],
            "coverages": sol["coverages"],
            "tof_etoh": sol["tof_etoh"],
            "tof_meoh": sol["tof_meoh"],
            "tof_ch4": sol["tof_ch4"],
            "tof_co": sol["tof_co"],
            "ethanol_selectivity_pct": sol["ethanol_selectivity_pct"],
            "methanol_selectivity_pct": sol["methanol_selectivity_pct"],
            "methane_selectivity_pct": sol["methane_selectivity_pct"],
            "co_selectivity_pct": sol["co_selectivity_pct"],
            "norm_flux": sol["norm_flux"],
            "drc": drc,
            "dsc": dsc,
        }
        mkm_rows.append(mkm_entry)

        fast_res = run_kmc_temperature(
            temp,
            diffusion_regime="fast",
            diffusion_mode=args.diffusion_mode,
            size=args.size,
            steps=args.steps,
            seed=args.seed + i,
        )
        fast_rows.append(fast_res)

        if not args.skip_slow_diffusion:
            slow_res = run_kmc_temperature(
                temp,
                diffusion_regime="slow",
                diffusion_mode=args.diffusion_mode,
                size=args.size,
                steps=args.steps,
                seed=args.seed + 100 + i,
            )
            slow_rows.append(slow_res)
            h_s = f"{100 * slow_res['coverages']['H']:5.1f}"
            co_s = f"{100 * slow_res['coverages']['CO']:5.1f}"
            sel_s = f"{slow_res['ethanol_selectivity_pct']:5.1f}"
            r3_s = slow_res["norm_flux"]["R3"]
            r10_s = slow_res["norm_flux"]["R10"]
        else:
            h_s, co_s, sel_s = "  -  ", "  -  ", "  -  "
            r3_s, r10_s = 0.0, 0.0

        print(
            f"{temp:5.0f} | "
            f"{100 * sol['coverages']['H']:5.1f}/{100 * fast_res['coverages']['H']:5.1f}/{h_s} | "
            f"{100 * sol['coverages']['CO']:5.1f}/{100 * fast_res['coverages']['CO']:5.1f}/{co_s} | "
            f"{sol['ethanol_selectivity_pct']:6.1f}/{fast_res['ethanol_selectivity_pct']:6.1f}/{sel_s} | "
            f"R3:{fast_res['norm_flux']['R3']:4.1f}->{r3_s:4.1f}, "
            f"R10:{fast_res['norm_flux']['R10']:4.1f}->{r10_s:4.1f}"
        )

    redistribute_check: dict[str, Any] | None = None
    if args.compare_redistribute:
        print(
            "\nRunning 440 K 5% redistribution cross-check (--diffusion-mode redistribute)..."
        )
        redistribute_check = run_kmc_temperature(
            440.0,
            diffusion_regime="fast",
            diffusion_mode="redistribute",
            size=min(args.size, 25),
            steps=min(args.steps, 40_000),
            seed=args.seed + 500,
            redistribute_interval=50,
        )
        print(
            f"  440 K redistribute: H*={100 * redistribute_check['coverages']['H']:.1f}%, "
            f"CO*={100 * redistribute_check['coverages']['CO']:.1f}%, "
            f"Sel_EtOH={redistribute_check['ethanol_selectivity_pct']:.1f}%"
        )

    summary = {
        "paper": {
            "citation": (
                "Y. Jiang, H. Guo, F. Cheng, Z.-X. Chen, "
                "J. Phys. Chem. C 129(17), 8096-8105 (2025)"
            ),
            "doi": "https://doi.org/10.1021/acs.jpcc.4c08652",
            "ref17_citation": (
                "H. Guo, H. Zhu, G.-Y. Liu, Z.-X. Chen, "
                "ACS Catal. 14, 5720-5734 (2024)"
            ),
            "ref17_doi": "https://doi.org/10.1021/acscatal.4c00067",
        },
        "parameters": {
            "size": args.size,
            "steps": args.steps,
            "seed": args.seed,
            "diffusion_mode": args.diffusion_mode,
            "pressure_atm": TOTAL_PRESSURE_ATM,
            "feed_ratio": "CO2:H2 = 1:3 (8 atm : 24 atm)",
            "site_area_m2": SITE_AREA_M2,
            "e_ads_h2_ev": 0.53,
            "e_ads_co2_ev": 0.25,
            "e_ads_h2o_ev": 0.49,
        },
        "mkm": mkm_rows,
        "ads_kmc_fast": fast_rows,
        "ads_kmc_slow": slow_rows,
        "redistribute_comparison_440K": redistribute_check,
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
