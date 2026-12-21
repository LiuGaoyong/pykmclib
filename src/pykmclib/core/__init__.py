"""Hand-written, typed core API of pykmclib.

Every simulation, analysis, and plugin class in this package subclasses the
corresponding upstream mirror class in :mod:`pykmclib._core`, preserving full
Liskov compatibility while adding modern Python ergonomics and type annotations.
"""

from __future__ import annotations

from .analysis import (
    Composition,
    OnTheFlyMSD,
    ProcessStatistics,
    TimeStepDistribution,
)
from .configuration import KMCConfiguration, KMCLocalConfiguration
from .control import KMCControlParameters
from .exceptions import Error
from .interactions import KMCInteractions
from .io import (
    KMCConfigurationFromScript,
    KMCInteractionsFromScript,
    KMCLatticeModelFromScript,
)
from .lattice import KMCLattice, KMCUnitCell
from .model import KMCLatticeModel, simulation_time, suppress_output
from .plugins import (
    EventCounter,
    KMCAnalysisPlugin,
    KMCBreakerPlugin,
    KMCRateCalculatorPlugin,
    TimeAveragedComposition,
    TimeLimitBreaker,
    configure_rate_calculator,
)
from .process import KMCBaseProcess, KMCBucketProcess, KMCProcess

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
    "OnTheFlyMSD",
    "ProcessStatistics",
    "TimeAveragedComposition",
    "TimeLimitBreaker",
    "TimeStepDistribution",
    "configure_rate_calculator",
    "simulation_time",
    "suppress_output",
]
