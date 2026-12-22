# API 总览

`pykmclib` 的全部公开符号均在顶层包（`import pykmclib`）统一重导出，内部按功能划分为五个子包：

| 子包 | 公开符号 | 参考页面 |
| :--- | :--- | :--- |
| `pykmclib.core` | `KMCUnitCell`、`KMCLattice`、`KMCLocalConfiguration`、`KMCConfiguration`、`KMCBaseProcess`、`KMCProcess`、`KMCBucketProcess`、`KMCInteractions`、`KMCControlParameters`、`KMCLatticeModel`、`Error`、`simulation_time`、`suppress_output` | [核心仿真引擎（core）](core.md) |
| `pykmclib.analysis` | `KMCAnalysisPlugin`、`OnTheFlyMSD`、`Composition`、`TimeAveragedComposition`、`ProcessStatistics`、`EventCounter`、`TimeStepDistribution` | [分析插件（analysis）](analysis.md) |
| `pykmclib.plugins` | `KMCRateCalculatorPlugin`、`configure_rate_calculator`、`KMCBreakerPlugin`、`TimeLimitBreaker` | [速率与终止插件（plugins）](plugins.md) |
| `pykmclib.io` | `KMCConfigurationFromScript`、`KMCInteractionsFromScript`、`KMCLatticeModelFromScript` | [脚本读写（io）](io.md) |
| `pykmclib.cli` | `load_config`、`main`、`run`、`site_types` | [命令行模块（cli）](cli.md) |
| `pykmclib.core.backend` | `Backend`、`Custom`、`MPICommons`、编译扩展 `_backend` 与存根 `_backend.pyi` | [pybind11 移植笔记](../developer/porting-notes.md) |
