# 架构与分层设计

`pykmclib` 采用清晰的分层架构，在 **冻结的上游 KMCLib 内核** 与 **现代、强类型、高性能的 Python 扩展层** 之间划定了严格边界。

## 包内功能分层

```mermaid
flowchart LR
    B["core/backend\n(pybind11 _backend 扩展与 SWIG 门面)"]
    U["_core\n(冻结的上游 KMCLib Python 镜像)"]
    P["plugins\n(rate_calculator, breakers)"]
    A["analysis\n(msd, composition, events, timestep)"]
    C["core\n(lattice, configuration, process, interactions, control, model)"]
    I["io\n(scripts)"]
    CLI["cli\n(app, conf)"]
    PUB["pykmclib\n(顶层统一公共 API)"]

    U --> B
    P --> U
    A --> U
    A --> B
    C --> U
    C --> B
    C --> P
    I --> U
    PUB --> B
    PUB --> C
    PUB --> A
    PUB --> P
    PUB --> I
    CLI --> PUB
```

## 各子包职责说明

| 子包 / 目录 | 功能职责 | 维护策略 |
| :--- | :--- | :--- |
| `third_party/KMCLib/` | 上游 `leetmaa/KMCLib` C++ 与 Python 源码的冻结 `git subtree` | 严禁手动修改，仅通过 `git subtree pull` 同步 |
| `pykmclib._core` | 从 `third_party/KMCLib/python/src/KMCLib/` 机械镜像的前端（仅改写导入路径） | 由 `scripts/gen_python_layer.py` 自动生成并在 CI 中检查零漂移 |
| `pykmclib.core.backend` | 编译产物 `_backend` 扩展、类型存根 `_backend.pyi`、SWIG 风格容器门面 `Backend.py` 与内置 C++ 速率计算器 `Custom.py` | 底层胶水层；`_backend.pyi` 由 `scripts/gen_stubs.py` 自动生成 |
| `pykmclib.core` | 核心仿真内核（`KMCUnitCell`、`KMCLattice`、`KMCConfiguration`、`KMCProcess`、`KMCInteractions`、`KMCControlParameters`、`KMCLatticeModel`、`Error`） | 继承 `_core` 对应类，提供完整类型注解、易用性扩展与 C++ 加速路径 |
| `pykmclib.analysis` | 在线与事后统计分析（`KMCAnalysisPlugin`、`OnTheFlyMSD`、`Composition`、`TimeAveragedComposition`、`ProcessStatistics`、`EventCounter`、`TimeStepDistribution`） | 继承 `_core` 分析插件并新增停留时间加权分析工具 |
| `pykmclib.plugins` | 动态速率回调与循环控制（`KMCRateCalculatorPlugin`、`configure_rate_calculator`、`KMCBreakerPlugin`、`TimeLimitBreaker`） | 继承 `_core` 插件接口 |
| `pykmclib.io` | 脚本加载器（`KMCConfigurationFromScript`、`KMCInteractionsFromScript`、`KMCLatticeModelFromScript`） | 兼容 `str` 与 `pathlib.Path` |
| `pykmclib.cli` | 多格式命令行接口（`pykmclib` 命令、`python -m pykmclib.cli`、YAML/TOML/JSON 配置引擎、内置 `conf/`） | 基于顶层公共 API 驱动 |

## Liskov 替换兼容性保证

`pykmclib` 中每个核心仿真、分析与插件类都严格继承自 `pykmclib._core` 中对应的上游类，且 `pykmclib.Error` 与 `pykmclib._core.Exceptions.Error.Error` 是**同一个异常类对象**：

- `isinstance(model, pykmclib._core.CoreComponents.KMCLatticeModel.KMCLatticeModel)` 恒为 `True`。
- `except pykmclib.Error:` 可同时捕获底层 `_core` 与上层扩展抛出的异常。
- `pykmclib.core/__init__.py` 采用 PEP 562 延迟导出（`__getattr__`），确保 `_core` 导入 `pykmclib.core.backend` 时在任意导入顺序下都绝无循环依赖。

## 推荐导入方式

用户脚本推荐直接从顶层包 `pykmclib` 导入：

```python
from pykmclib import (
    KMCUnitCell,
    KMCLattice,
    KMCConfiguration,
    KMCProcess,
    KMCInteractions,
    KMCLatticeModel,
    TimeAveragedComposition,
    TimeLimitBreaker,
)
```

亦可按功能子包显式导入（如 `from pykmclib.analysis import TimeAveragedComposition`、`from pykmclib.plugins import TimeLimitBreaker`）。
