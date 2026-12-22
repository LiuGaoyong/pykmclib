# 命令行接口（CLI）

安装 `pykmclib` 后即提供轻量级 `pykmclib` 命令行工具（亦支持 `python -m pykmclib.cli`），原生支持 **YAML**（`PyYAML` + YAML 1.2 核心标量规则）、**TOML**（Python ≥ 3.11 标准库 `tomllib` / Python 3.10 `tomli`）与 **JSON**（标准库 `json`）三种格式，用于声明式建模、实时参数覆盖与批量参数扫描。

## 基础用法

```bash
# 运行内置一维扩散示例
pykmclib model=diffusion1d

# 命令行覆盖步数、随机种子并静默 KMCLib 进度输出
pykmclib model=diffusion1d control.number_of_steps=100000 control.seed=7 quiet=true

# 直接从独立的 YAML / TOML / JSON 配置文件运行
pykmclib -c simulation.toml -o ./run_out
pykmclib simulation.json control.seed=7

# 批量参数扫描（-m / --multirun）
pykmclib -m model=diffusion1d control.seed=1,2,3

# 仅打印合成并插值后的完整配置，不实际运行
pykmclib --print-config model=diffusion1d
```

每次运行都会将解析后的完整配置快照（`.pykmclib/config.yaml`）、可选轨迹文件以及各分析插件的 UTF-8 文本结果（`analysis_<序号>_<插件名>.txt`）写入 `outputs/<日期>/<时间>`（扫描任务写入 `multirun/<日期>/<时间>/<任务编号>`；也可通过 `-o` / `--output-dir` 或 `output_dir=...` 指定输出目录，同时保留 `hydra.run.dir=...` 与 `hydra.sweep.dir=...` 兼容别名）。

## 支持的三种配置文件格式

YAML、TOML 与 JSON 共用同一套配置结构（`model`、`control`、`trajectory`、`analysis`、`breakers`、`quiet`、`mpi`），均支持 `${key}` / `${a.b}` 变量插值与 `_target_` / `_class_` 自动实例化：

=== "YAML（`.yaml` / `.yml`）"

    内置 YAML 1.2 Core Schema 解析规则，化学物种名如 `NO`、`ON` 不会被误转成布尔值，科学计数法如 `1e5`、`1e-5` 也会正确解析为 `float`：

    ```yaml
    adsorption_rate: 2.0
    desorption_rate: 1.0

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
        possible_types: [E, NO]
      interactions:
        _target_: pykmclib.KMCInteractions
        implicit_wildcards: true
        processes:
          - _target_: pykmclib.KMCProcess
            coordinates: [[0.0, 0.0, 0.0]]
            elements_before: [E]
            elements_after: [NO]
            basis_sites: [0]
            rate_constant: ${adsorption_rate}
          - _target_: pykmclib.KMCProcess
            coordinates: [[0.0, 0.0, 0.0]]
            elements_before: [NO]
            elements_after: [E]
            basis_sites: [0]
            rate_constant: ${desorption_rate}

    control:
      number_of_steps: 100000
      dump_interval: 100000
      analysis_interval: 1
      seed: 42

    analysis:
      - _target_: pykmclib.TimeAveragedComposition
        time_interval: 5.0
    ```

=== "TOML（`.toml`）"

    TOML 规范不含 `null` 字面量：对可选键（如 `seed`、`trajectory.filename`、`rate_calculator`）直接省略即可保持默认的 `None`，也可用 `trajectory.filename = ""` 或 `analysis = []` 显式置空；顶层键（如 `quiet`、`mpi`、自定义变量）需写在第一个 `[table]` 之前：

    ```toml
    adsorption_rate = 2.0
    desorption_rate = 1.0
    quiet = true

    [model.configuration]
    _target_ = "pykmclib.KMCConfiguration"
    possible_types = ["E", "NO"]

    [model.configuration.lattice]
    _target_ = "pykmclib.KMCLattice"
    repetitions = [20, 20, 1]
    periodic = [true, true, false]

    [model.configuration.lattice.unit_cell]
    _target_ = "pykmclib.KMCUnitCell"
    cell_vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    basis_points = [[0.0, 0.0, 0.0]]

    [model.configuration.types]
    _target_ = "pykmclib.cli.site_types"
    default = "E"
    count = 400
    overrides = { "0" = "NO" }

    [model.interactions]
    _target_ = "pykmclib.KMCInteractions"
    implicit_wildcards = true

    [[model.interactions.processes]]
    _target_ = "pykmclib.KMCProcess"
    coordinates = [[0.0, 0.0, 0.0]]
    elements_before = ["E"]
    elements_after = ["NO"]
    basis_sites = [0]
    rate_constant = "${adsorption_rate}"

    [[model.interactions.processes]]
    _target_ = "pykmclib.KMCProcess"
    coordinates = [[0.0, 0.0, 0.0]]
    elements_before = ["NO"]
    elements_after = ["E"]
    basis_sites = [0]
    rate_constant = "${desorption_rate}"

    [control]
    number_of_steps = 100000
    dump_interval = 100000
    analysis_interval = 1
    seed = 42

    [[analysis]]
    _target_ = "pykmclib.TimeAveragedComposition"
    time_interval = 5.0
    ```

=== "JSON（`.json`）"

    ```json
    {
      "adsorption_rate": 2.0,
      "desorption_rate": 1.0,
      "model": {
        "configuration": {
          "_target_": "pykmclib.KMCConfiguration",
          "lattice": {
            "_target_": "pykmclib.KMCLattice",
            "unit_cell": {
              "_target_": "pykmclib.KMCUnitCell",
              "cell_vectors": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
              "basis_points": [[0.0, 0.0, 0.0]]
            },
            "repetitions": [20, 20, 1],
            "periodic": [true, true, false]
          },
          "types": {
            "_target_": "pykmclib.cli.site_types",
            "default": "E",
            "count": 400,
            "overrides": {"0": "NO"}
          },
          "possible_types": ["E", "NO"]
        },
        "interactions": {
          "_target_": "pykmclib.KMCInteractions",
          "implicit_wildcards": true,
          "processes": [
            {
              "_target_": "pykmclib.KMCProcess",
              "coordinates": [[0.0, 0.0, 0.0]],
              "elements_before": ["E"],
              "elements_after": ["NO"],
              "basis_sites": [0],
              "rate_constant": "${adsorption_rate}"
            },
            {
              "_target_": "pykmclib.KMCProcess",
              "coordinates": [[0.0, 0.0, 0.0]],
              "elements_before": ["NO"],
              "elements_after": ["E"],
              "basis_sites": [0],
              "rate_constant": "${desorption_rate}"
            }
          ]
        },
        "rate_calculator": null
      },
      "control": {
        "number_of_steps": 100000,
        "dump_interval": 100000,
        "analysis_interval": 1,
        "seed": 42
      },
      "analysis": [
        {
          "_target_": "pykmclib.TimeAveragedComposition",
          "time_interval": 5.0
        }
      ]
    }
    ```

既可直接传入单文件（`-c`），也可通过 `--config-dir` 按 `model/<名称>.{yaml,yml,toml,json}` 自动查找：

```bash
pykmclib --config-dir examples/langmuir/conf model=langmuir adsorption_rate=4.0
pykmclib -c simulation.toml adsorption_rate=4.0 -o ./out
```

## 引用本地 Python 模块与参数化速率计算器

`pykmclib` 入口会自动将当前工作目录（`""`）加入 `sys.path`，无需设置 `PYTHONPATH=.`，即可在配置中直接引用当前目录下的构建函数和自定义速率类：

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
| Python 类点分路径 | `ising.IsingRateCalculator` | 通过 `pykmclib.cli.config.resolve_dotted` 加载 |
| `_class_` + 参数映射 | `{_class_: ising.IsingRateCalculator, kbt_over_j: 1.1}` | 通过 `pykmclib.configure_rate_calculator` 绑定参数 |
| `_target_` 工厂函数 | `{_target_: mymod.make_rate_calc, temp: 600}` | 通过 `pykmclib.cli.config.instantiate` 调用工厂返回子类 |

## 加载原版 KMCLib 风格脚本

```bash
pykmclib model=script configuration_script=config.py interactions_script=processes.py
```

相对脚本路径相对于执行 `pykmclib` 时的工作目录解析。
