"""pykmclib - lattice kinetic Monte Carlo simulations with a C++ backend.

pykmclib is a re-packaging and Python-side re-development of *KMCLib*, the
general framework for lattice kinetic Monte Carlo (kMC) simulations by Mikael
Leetmaa.  The computationally heavy part is the original KMCLib C++ code,
exposed to Python with pybind11; the pristine upstream Python front end lives
in :mod:`pykmclib._core`, and the public API across :mod:`pykmclib.core`,
:mod:`pykmclib.analysis`, :mod:`pykmclib.plugins`, and :mod:`pykmclib.io`
subclasses those components to provide modern ergonomics, type annotations,
and C++ fast paths while keeping full compatibility with upstream KMCLib.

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

__version__ = "0.2.0"

from .analysis import (
    Composition,
    EventCounter,
    KMCAnalysisPlugin,
    OnTheFlyMSD,
    ProcessStatistics,
    TimeAveragedComposition,
    TimeStepDistribution,
)
from .core.backend.Backend import MPICommons
from .core.configuration import KMCConfiguration, KMCLocalConfiguration
from .core.control import KMCControlParameters
from .core.exceptions import Error
from .core.interactions import KMCInteractions
from .core.lattice import KMCLattice, KMCUnitCell
from .core.model import KMCLatticeModel, simulation_time, suppress_output
from .core.mpi import (
    MPIInfo,
    _auto_init_mpi,
    _cleanup_mpi,
    disable_mpi,
    enable_mpi,
    mpi_info,
    use_mpi,
)
from .core.process import KMCBaseProcess, KMCBucketProcess, KMCProcess
from .io import (
    KMCConfigurationFromScript,
    KMCInteractionsFromScript,
    KMCLatticeModelFromScript,
)
from .plugins import (
    KMCBreakerPlugin,
    KMCRateCalculatorPlugin,
    RandomRedistribution,
    TimeLimitBreaker,
    configure_rate_calculator,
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
    "MPIInfo",
    "OnTheFlyMSD",
    "ProcessStatistics",
    "RandomRedistribution",
    "TimeAveragedComposition",
    "TimeLimitBreaker",
    "TimeStepDistribution",
    "__version__",
    "configure_rate_calculator",
    "disable_mpi",
    "enable_mpi",
    "mpi_info",
    "simulation_time",
    "suppress_output",
    "use_mpi",
]

# Stay serial by default; auto-activate MPI when running under a multi-rank
# launcher (mpiexec / mpirun / srun) or when PYKMCLIB_MPI=1, and release
# bridge/native MPI state cleanly on interpreter exit.
_auto_init_mpi()
atexit.register(_cleanup_mpi)
