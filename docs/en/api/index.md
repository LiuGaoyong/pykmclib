# API Reference Overview

All public symbols of `pykmclib` are re-exported from the top-level package (`import pykmclib`) and organized underneath by functional subpackage:

| Subpackage | Public Symbols | Reference Page |
| :--- | :--- | :--- |
| `pykmclib.core` | `KMCUnitCell`, `KMCLattice`, `KMCLocalConfiguration`, `KMCConfiguration`, `KMCBaseProcess`, `KMCProcess`, `KMCBucketProcess`, `KMCInteractions`, `KMCControlParameters`, `KMCLatticeModel`, `Error`, `simulation_time`, `suppress_output` | [Core Engine](core.md) |
| `pykmclib.analysis` | `KMCAnalysisPlugin`, `OnTheFlyMSD`, `Composition`, `TimeAveragedComposition`, `ProcessStatistics`, `EventCounter`, `TimeStepDistribution` | [Analysis Plugins](analysis.md) |
| `pykmclib.plugins` | `KMCRateCalculatorPlugin`, `configure_rate_calculator`, `KMCBreakerPlugin`, `TimeLimitBreaker` | [Dynamics & Breakers](plugins.md) |
| `pykmclib.io` | `KMCConfigurationFromScript`, `KMCInteractionsFromScript`, `KMCLatticeModelFromScript` | [Script I/O](io.md) |
| `pykmclib.cli` | `load_config`, `main`, `run`, `site_types` | [Command Line (CLI)](cli.md) |
| `pykmclib.core.backend` | `Backend`, `Custom`, `MPICommons`, compiled `_backend` + `_backend.pyi` | [SWIG to pybind11 Porting](../developer/porting-notes.md) |
