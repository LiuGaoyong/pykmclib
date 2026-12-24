"""Native C++ post-step random surface/lattice redistribution policy.

Implements fast in-kernel species redistribution (such as the 5% post-event
adsorbate mixing scheme in ``ads-kMC``) using :class:`RedistributingLatticeModel`
in ``cxx/bindings/`` without modifying any upstream C++ source code.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

from pykmclib.core.exceptions import Error

__all__ = ["RandomRedistribution", "RedistributionMode"]

RedistributionMode = Literal[
    "auto",
    "adsorbates",
    "adsorbates_to_vacancies",
    "sites",
]

_MODE_CODES: dict[str, int] = {
    "sites": 0,
    "adsorbates": 1,
    "adsorbates_to_vacancies": 2,
}

# Golden-ratio mixing constant for deriving a deterministic 64-bit RNG seed
# from the KMC control seed without colliding with the KMC RNG sequence.
_SEED_MIX = 0x9E3779B97F4A7C15
_MASK64 = (1 << 64) - 1


def _derive_seed64(seed: int) -> int:
    """SplitMix64 finalizer mapping any signed Python int to uint64."""
    x = (int(seed) + _SEED_MIX) & _MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & _MASK64
    return (x ^ (x >> 31)) & _MASK64


def _normalize_species_arg(
    value: str | Sequence[str] | None,
    name: str,
) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str):
        items = (value,)
    elif isinstance(value, Sequence) and not isinstance(
        value, (bytes, bytearray)
    ):
        items = tuple(value)
    else:
        raise TypeError(
            f"{name!r} must be a species string, sequence of strings, or None"
        )
    out: list[str] = []
    seen: set[str] = set()
    for item in items:
        if not isinstance(item, str) or not item:
            raise TypeError(f"every entry in {name!r} must be a non-empty str")
        if item == "*":
            raise ValueError(f"{name!r} cannot contain the wildcard '*'")
        if item not in seen:
            seen.add(item)
            out.append(item)
    return tuple(out)


def _normalize_basis_sites(
    value: Sequence[int] | None,
) -> tuple[int, ...]:
    if value is None:
        return ()
    if isinstance(value, (str, bytes, bytearray)) or not isinstance(
        value, Sequence
    ):
        raise TypeError("'basis_sites' must be a sequence of integers or None")
    out: list[int] = []
    seen: set[int] = set()
    for item in value:
        if isinstance(item, bool) or not isinstance(item, (int, np.integer)):
            raise TypeError("every entry in 'basis_sites' must be an integer")
        idx = int(item)
        if idx < 0:
            raise ValueError(
                f"basis site indices must be non-negative, got {idx}"
            )
        if idx not in seen:
            seen.add(idx)
            out.append(idx)
    return tuple(out)


@dataclass(frozen=True)
class RandomRedistribution:
    """Post-step random species redistribution policy executed natively in C++.

    Every ``interval`` KMC steps, a fraction ``fraction`` of sites or occupied
    adsorbates is randomly redistributed within each lattice basis sublattice
    (preserving exact species counts per basis sublattice), followed by a single
    fused incremental re-match in the C++ kernel.

    :param fraction: Fraction in ``(0.0, 1.0]`` selected for redistribution
        using unbiased stochastic rounding (``floor(x) + Bernoulli(x - floor(x))``).
    :param interval: Positive step interval between redistributions (``1`` =
        after every KMC event; ``1000`` = slow-diffusion mixing).
    :param mode: Redistribution algorithm:
        - ``"auto"``: selects ``"adsorbates"`` when ``empty_species`` is set,
          otherwise ``"sites"``.
        - ``"adsorbates"``: selects ``k`` occupied sites (excluding
          ``empty_species``), pools them with all current empty sites, and
          re-places those ``k`` adsorbates uniformly without replacement into
          the pool. Matches the ``ads-kMC`` mixing protocol of Jiang et al.
          (2024, 2025) across both dilute and near-saturated coverages.
        - ``"adsorbates_to_vacancies"``: swaps ``min(k, n_empty)`` occupied
          sites strictly with pre-existing empty sites.
        - ``"sites"``: uniformly picks ``k`` sites of any species in each basis
          sublattice and applies a random permutation.
    :param empty_species: Species name (or sequence of names) denoting empty /
        vacant sites (required for ``"adsorbates"`` and
        ``"adsorbates_to_vacancies"``).
    :param species: Optional subset of mobile species names to redistribute.
        Unlisted species remain pinned to their sites.
    :param basis_sites: Optional subset of basis-site indices to redistribute.
        By default all basis sublattices are redistributed independently
        (never mixing species across distinct basis sites).
    :param seed: Optional deterministic integer seed for the C++ 64-bit
        ``mt19937_64`` redistribution RNG. When ``None``, derived deterministically
        from the run's control seed so all MPI ranks stay bit-identical.
    """

    fraction: float = 0.05
    interval: int = 1
    mode: RedistributionMode = "auto"
    empty_species: str | Sequence[str] | None = None
    species: Sequence[str] | None = None
    basis_sites: Sequence[int] | None = None
    seed: int | None = None

    def __post_init__(self) -> None:
        if isinstance(self.fraction, bool) or not isinstance(
            self.fraction, (int, float, np.floating, np.integer)
        ):
            raise TypeError("'fraction' must be a float in (0.0, 1.0]")
        frac = float(self.fraction)
        if not math.isfinite(frac) or frac <= 0.0 or frac > 1.0:
            raise ValueError(
                f"'fraction' must be finite and in (0.0, 1.0], got {self.fraction!r}"
            )
        object.__setattr__(self, "fraction", frac)

        if isinstance(self.interval, bool) or not isinstance(
            self.interval, (int, np.integer)
        ):
            raise TypeError("'interval' must be a positive integer")
        interval_i = int(self.interval)
        if interval_i < 1:
            raise ValueError(
                f"'interval' must be a positive integer, got {interval_i}"
            )
        object.__setattr__(self, "interval", interval_i)

        if not isinstance(self.mode, str) or self.mode not in (
            "auto",
            "sites",
            "adsorbates",
            "adsorbates_to_vacancies",
        ):
            raise ValueError(
                "'mode' must be one of 'auto', 'adsorbates', "
                f"'adsorbates_to_vacancies', or 'sites', got {self.mode!r}"
            )

        empty_tuple = _normalize_species_arg(
            self.empty_species, "empty_species"
        )
        species_tuple = _normalize_species_arg(self.species, "species")
        basis_tuple = _normalize_basis_sites(self.basis_sites)

        if (
            self.mode in ("adsorbates", "adsorbates_to_vacancies")
            and not empty_tuple
        ):
            raise ValueError(
                f"mode={self.mode!r} requires 'empty_species' to be specified"
            )

        if self.seed is not None:
            if isinstance(self.seed, bool) or not isinstance(
                self.seed, (int, np.integer)
            ):
                raise TypeError("'seed' must be an integer or None")
            object.__setattr__(self, "seed", int(self.seed))

        object.__setattr__(self, "empty_species", empty_tuple or None)
        object.__setattr__(self, "species", species_tuple or None)
        object.__setattr__(self, "basis_sites", basis_tuple or None)

    @property
    def resolved_mode(
        self,
    ) -> Literal["adsorbates", "adsorbates_to_vacancies", "sites"]:
        """Concrete redistribution mode after resolving ``'auto'``."""
        if self.mode == "auto":
            return "adsorbates" if self.empty_species else "sites"
        return self.mode

    def resolve_for_backend(
        self,
        configuration: Any,
        n_basis: int,
        fallback_seed: int,
    ) -> tuple[int, float, int, list[int], list[int], list[int], int]:
        """Validate species/basis indices against ``configuration`` and return C++ args.

        :returns: ``(interval, fraction, mode_code, empty_ids, allowed_ids, basis_ids, seed64)``.
        """
        possible_types: dict[str, int] = dict(configuration.possibleTypes())
        mode_name = self.resolved_mode
        mode_code = _MODE_CODES[mode_name]

        empty_ids: list[int] = []
        if self.empty_species is not None:
            for sp in self.empty_species:
                if sp not in possible_types:
                    raise Error(
                        f"RandomRedistribution empty_species {sp!r} is not in "
                        f"configuration possible_types: {sorted(possible_types)}"
                    )
                empty_ids.append(int(possible_types[sp]))

        allowed_ids: list[int] = []
        if self.species is not None:
            for sp in self.species:
                if sp not in possible_types:
                    raise Error(
                        f"RandomRedistribution species {sp!r} is not in "
                        f"configuration possible_types: {sorted(possible_types)}"
                    )
                allowed_ids.append(int(possible_types[sp]))

        basis_ids: list[int] = []
        if self.basis_sites is not None:
            for b in self.basis_sites:
                if b < 0 or b >= n_basis:
                    raise Error(
                        f"RandomRedistribution basis site {b} is out of range "
                        f"for lattice with n_basis={n_basis}"
                    )
                basis_ids.append(int(b))

        raw_seed = fallback_seed if self.seed is None else self.seed
        seed64 = _derive_seed64(raw_seed)
        return (
            self.interval,
            self.fraction,
            mode_code,
            empty_ids,
            allowed_ids,
            basis_ids,
            seed64,
        )
