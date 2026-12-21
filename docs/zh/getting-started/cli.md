# 命令行接口（Hydra CLI）

安装 `pykmclib` 后即提供基于 [Hydra](https://hydra.cc) 的 `pykmclib` 命令行工具（亦支持 `python -m pykmclib.cli`），用于以声明式 YAML 运行模拟、实时覆盖任意参数以及执行批量参数扫描。

## 基础用法

```bash
# 运行内置一维扩散示例
pykmclib model=diffusion1d

# 命令行覆盖步数、随机种子并静默 KMCLib 进度输出
pykmclib model=diffusion1d control.number_of_steps=100000 control.seed=7 quiet=true

# 批量参数扫描（-m / --multirun）
pykmclib -m model=diffusion1d control.seed=1,2,3

# 仅打印合成后的完整配置，不实际运行
pykmclib --cfg job model=diffusion1d
```

每次运行都会将完整解析配置（`.hydra/`）、可选轨迹文件以及各分析插件的 UTF-8 文本结果（`analysis_<序号>_<插件名>.txt`）写入 `outputs/<日期>/<时间>`（扫描任务写入 `multirun/<日期>/<时间>/<任务编号>`）。

## 三种模型声明方式

### 1. 纯 YAML 声明

使用 Hydra 的 `_target_` 描述每个对象，可调用 `pykmclib.cli.site_types` 简写大晶格初始物种列表：

```yaml
# @package _global_
model:
  configuration:
    _target_: pykmclib.KMCConfiguration
    lattice:
      _target_: pykmclib.KMCLattice
      unit_cell:
        _target_: pykmclib.KMCUnitCell
        cell_vectors: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        basis_points: [[0.0, 0.0, 0.0]]
      repetitions: [20, 20, 1]
      periodic: [true, true, false]
    types:
      _target_: pykmclib.cli.site_types
      default: E
      count: 400
    possible_types: [E, A]
  interactions:
    _target_: pykmclib.KMCInteractions
    implicit_wildcards: true
    processes:
      - _target_: pykmclib.KMCProcess
        coordinates: [[0.0, 0.0, 0.0]]
        elements_before: [E]
        elements_after: [A]
        basis_sites: [0]
        rate_constant: 2.0
      - _target_: pykmclib.KMCProcess
        coordinates: [[0.0, 0.0, 0.0]]
        elements_before: [A]
        elements_after: [E]
        basis_sites: [0]
        rate_constant: 1.0

control:
  number_of_steps: 100000
  dump_interval: 100000
  analysis_interval: 1
  seed: 42

analysis:
  - _target_: pykmclib.TimeAveragedComposition
    time_interval: 5.0
```

通过 `--config-dir` 可在任意目录运行：

```bash
pykmclib --config-dir examples/langmuir/conf model=langmuir adsorption_rate=4.0
```

### 2. 引用本地 Python 模块与参数化速率计算器

`pykmclib` 入口会自动将当前工作目录（`""`）加入 `sys.path`，无需设置 `PYTHONPATH=.`，即可在 YAML 中直接引用当前目录下的构建函数和自定义速率类：

```yaml
model:
  configuration:
    _target_: ising.build_configuration
    size: 40
  interactions:
    _target_: ising.build_interactions
  rate_calculator:
    _class_: ising.IsingRateCalculator
    kbt_over_j: 1.0
```

```bash
cd examples/ising
pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
```

`model.rate_calculator` 支持四种写法：

| 写法 | 示例 | 解析机制 |
| :--- | :--- | :--- |
| 内置 C++ 速率类名 | `IsingTestCalculator` | 在 `pykmclib.core.backend.Custom` 中按名查找 |
| Python 类点分路径 | `ising.IsingRateCalculator` | 通过 `hydra.utils.get_class` 加载 |
| `_class_` + 参数映射 | `{_class_: ising.IsingRateCalculator, kbt_over_j: 1.1}` | 通过 `pykmclib.configure_rate_calculator` 绑定参数 |
| `_target_` 工厂函数 | `{_target_: mymod.make_rate_calc, temp: 600}` | 通过 `hydra.utils.instantiate` 调用工厂返回子类 |

### 3. 加载原版 KMCLib 风格脚本

```bash
pykmclib model=script configuration_script=config.py interactions_script=processes.py
```

相对脚本路径相对于执行 `pykmclib` 时的工作目录解析。
