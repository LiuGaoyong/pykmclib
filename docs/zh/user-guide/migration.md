# 迁移指南

## 从上游原版 `KMCLib` 迁移

对于绝大多数原版 KMCLib 脚本，只需将顶层导入由 `KMCLib` 改为 `pykmclib` 即可运行：

```python
# 原版 KMCLib
from KMCLib import *

# pykmclib
from pykmclib import (
    KMCUnitCell,
    KMCLattice,
    KMCConfiguration,
    KMCProcess,
    KMCInteractions,
    KMCControlParameters,
    KMCLatticeModel,
    OnTheFlyMSD,
)
```

### 相比原版 KMCLib 的关键改进

- **无导入横幅**：`import pykmclib` 不再向 `stdout` 打印横幅（MPI 仍自动初始化并在退出时释放）。
- **静默运行**：直接向 `model.run(..., quiet=True)` 传参，无需手动重定向 `sys.stdout`。
- **公开时钟与状态查询**：使用 `model.simulation_time`、`model.steps_executed`、`model.total_rate`、`config.type_counts()`、`config.type_names()` 与 `config.type_indices()`，无需再触碰名称改写的私有属性。
- **精确停留时间平均**：平衡态覆盖度测量推荐改用 `TimeAveragedComposition` 替代按步平均的 `Composition`。

## 从 `pykmclib` 0.0.1 升级到 0.1.0

`v0.1.0` 按功能重新梳理了包内目录结构，同时保持顶层 `from pykmclib import ...` 公共接口 **100% 向后兼容**。

| 旧路径（`0.0.1`） | 新路径（`0.1.0`） | 说明 |
| :--- | :--- | :--- |
| `from pykmclib import ...` | `from pykmclib import ...` | **保持不变**（推荐公开入口） |
| `pykmclib.Backend.Backend` | `pykmclib.core.backend.Backend` | 旧包根 `pykmclib.Backend` 已移除 |
| `pykmclib.Backend.Custom` | `pykmclib.core.backend.Custom` | 内置 C++ 示例速率计算器 |
| `pykmclib.Backend._backend` | `pykmclib.core.backend._backend` | 编译后的 pybind11 扩展及 `.pyi` 存根 |
| `pykmclib.CoreComponents.*`、`Analysis.*`、`Exceptions.*`、`PluginInterfaces.*`、`Utilities.*` | `pykmclib._core.<上游子包>.*`（冻结镜像）或 `pykmclib` / `pykmclib.{core,analysis,plugins,io}`（强类型子类） | 上游镜像统一隔离至 `_core/` |
| `pykmclib/cli.py` + `pykmclib/conf/` | `pykmclib/cli/`（`app.py`、`__main__.py`、`conf/`） | `pykmclib` 命令、`python -m pykmclib.cli` 与 `pykmclib.cli.site_types` 均 100% 兼容 |
| 许可证 `GPL-3.0-or-later` | **`GPL-3.0-only`** | 与上游 `leetmaa/KMCLib` 严格一致 |
