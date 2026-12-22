# pykmclib 中文文档

**pykmclib** 是晶格动力学蒙特卡洛（kinetic Monte Carlo, kMC）框架 [KMCLib](https://github.com/leetmaa/KMCLib) 的现代 Python 重新打包与二次开发版本。

其核心计算引擎保持上游 KMCLib 原版 C++ 代码绝对不变（以只读 `git subtree` 冻结），通过 **pybind11** 暴露至 Python 并基于 **scikit-build-core + CMake** 构建，在 PyPI 与 conda-forge 提供覆盖 Linux、macOS 和 Windows（CPython 3.10–3.14）的预编译 wheel。

## 核心亮点

- **上游 C++ 内核严格冻结**：`third_party/KMCLib/` 零改动，与原版 KMCLib 保持算法级一致，同时提供现代跨平台安装体验。
- **清晰的功能分层架构**：
  - `pykmclib._core` — 与上游 KMCLib Python 前端机械同步的只读镜像层。
  - `pykmclib.core`（含 `pykmclib.core.backend`）— 继承 `_core` 的强类型仿真内核与 C++ 加速桥接层。
  - `pykmclib.analysis` — `OnTheFlyMSD`、`TimeAveragedComposition`、`EventCounter`、`Composition`、`ProcessStatistics`、`TimeStepDistribution`。
  - `pykmclib.plugins` — `KMCRateCalculatorPlugin`（零拆装箱 NumPy 回调与 `.configured(...)`）、`KMCBreakerPlugin`、`TimeLimitBreaker`。
  - `pykmclib.io` — 支持 `pathlib.Path` 的 KMCLib 风格脚本加载器。
  - `pykmclib.cli` — 多格式 `pykmclib` 命令行工具，支持 YAML / TOML / JSON 建模与批量参数扫描。
- **实测 C++ 与 Python 加速**（与上游 `_core` 逐 bit 等价）：
  - C++ 分块步进（`runSteps` / `runStepsWithMSD`）使裸循环与 `OnTheFlyMSD` 提速 **1.22×–1.35×**。
  - `config.types()` 提速 **10.5×**，全新 `config.type_indices()` NumPy 整数网格查询提速 **24.1×**。
  - `TimeAveragedComposition` 提速 **1.38×**，大型 27,000 格点构型初始化提速 **2.65×**。
- **经过严格理论/文献校验的科学案例**：内置 7 个完整可运行案例（一维示踪扩散、三维氧化膜空位扩散与反射壁、二维 Ising 模型 Onsager 相变、Langmuir 等温线、ZGB 动力学相变、Reuter–Scheffler $\text{RuO}_2(110)$ 催化氧化、Xu et al. *Science* 2023 CO 诱导 Cu 团聚）。

## 最小示例

```python
from pykmclib import (
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    OnTheFlyMSD,
)

cell = KMCUnitCell(
    cell_vectors=[[5.2, 0, 0], [0, 1, 0], [0, 0, 1]],
    basis_points=[[0, 0, 0]],
)
lattice = KMCLattice(
    cell, repetitions=(10, 1, 1), periodic=(True, False, False)
)
config = KMCConfiguration.from_uniform(
    lattice, default_type="A", overrides={5: "B"}, possible_types=["A", "B"]
)

processes = [
    KMCProcess.hop([-1, 0, 0], species="B", vacancy="A", rate_constant=1.5),
    KMCProcess.hop([+1, 0, 0], species="B", vacancy="A", rate_constant=1.5),
]
model = KMCLatticeModel(config, KMCInteractions(processes))
msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="B")

model.run(
    steps=200_000,
    dump_interval=50_000,
    analysis_interval=1,
    seed=2014,
    analysis=[msd],
    quiet=True,
)
print(f"t = {model.simulation_time:.2f}, steps = {model.steps_executed}")
```

## 快速导航

- [安装指南](getting-started/installation.md) — 通过 `pip`、`uv` 或 `conda-forge` 安装，或从源码编译。
- [快速上手](getting-started/quickstart.md) — 5 分钟从零构建并分析第一个 kMC 模拟。
- [用户指南](user-guide/architecture.md) — 深入掌握晶格构型、自定义速率、停留时间加权分析与性能调优。
- [科学案例](examples/index.md) — 7 个附理论推导、CLI 参数扫描与结果图表的完整模型。
- [API 参考](api/index.md) — 从源码类型注解自动生成的完整接口文档。

## 许可证与文献引用

`pykmclib` 与上游 `leetmaa/KMCLib` 严格保持一致，采用 **GNU General Public License version 3 only（`GPL-3.0-only`）** 许可证。详情与 BibTeX 引用见[许可证与文献引用](developer/license-and-citation.md)。
