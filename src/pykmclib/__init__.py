"""pykmclib - lattice kinetic Monte Carlo simulations with a C++ backend.

pykmclib is a re-packaging and Python-side re-development of *KMCLib*, the
general framework for lattice kinetic Monte Carlo (kMC) simulations by Mikael
Leetmaa.  The computationally heavy part is the original KMCLib C++ code,
exposed to Python with pybind11; the pristine upstream Python front end lives
in :mod:`pykmclib._core`, and the public API in :mod:`pykmclib.core` subclasses
those components to provide modern ergonomics and type annotations while
keeping full compatibility with upstream KMCLib.

Please cite the KMCLib papers when publishing results:

    Mikael Leetmaa and Natalia V. Skorodumova,
    "KMCLib: A general framework for lattice kinetic Monte Carlo (KMC)
    simulations", Comput. Phys. Commun. 185 (2014) 2340.
    DOI: 10.1016/j.cpc.2014.04.017

pykmclib is a derivative work of KMCLib (Copyright (c) 2012-2016 Mikael
Leetmaa, GPL-3.0-only), modified and re-packaged by LiuGaoyong (Copyright (c)
2026 LiuGaoyong), and is distributed under the GNU General Public License
version 3 only (GPL-3.0-only).
"""

# Copyright (c)  2013-2015  Mikael Leetmaa
# Modifications Copyright (c)  2026  LiuGaoyong
#
# This file is part of pykmclib, derived from the KMCLib project, distributed
# under the terms of the GNU General Public License version 3 (GPL-3.0-only),
# see <http://www.gnu.org/licenses/>.

from __future__ import annotations

import atexit

__version__ = "0.0.2"

from .Backend.Backend import MPICommons
from .core import (
    Composition,
    Error,
    EventCounter,
    KMCAnalysisPlugin,
    KMCBaseProcess,
    KMCBreakerPlugin,
    KMCBucketProcess,
    KMCConfiguration,
    KMCConfigurationFromScript,
    KMCControlParameters,
    KMCInteractions,
    KMCInteractionsFromScript,
    KMCLattice,
    KMCLatticeModel,
    KMCLatticeModelFromScript,
    KMCLocalConfiguration,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
    OnTheFlyMSD,
    ProcessStatistics,
    TimeAveragedComposition,
    TimeLimitBreaker,
    TimeStepDistribution,
    configure_rate_calculator,
    simulation_time,
    suppress_output,
)

__all__ = [
    "Composition",
    "Error",
    "EventCounter",
    "KMCAnalysisPlugin",
    "KMCBaseProcess",
    "KMCBreakerPlugin",
    "KMCBucketProcess",
    "KMCConfiguration",
    "KMCConfigurationFromScript",
    "KMCControlParameters",
    "KMCInteractions",
    "KMCInteractionsFromScript",
    "KMCLattice",
    "KMCLatticeModel",
    "KMCLatticeModelFromScript",
    "KMCLocalConfiguration",
    "KMCProcess",
    "KMCRateCalculatorPlugin",
    "KMCUnitCell",
    "MPICommons",
    "OnTheFlyMSD",
    "ProcessStatistics",
    "TimeAveragedComposition",
    "TimeLimitBreaker",
    "TimeStepDistribution",
    "__version__",
    "configure_rate_calculator",
    "simulation_time",
    "suppress_output",
]

# Initialize MPI once, and finalize it on interpreter exit.  (Upstream also
# printed a banner here; pykmclib keeps the import side-effect free.)
MPICommons.init()


def _finalize_mpi() -> None:
    MPICommons.finalize()


atexit.register(_finalize_mpi)
