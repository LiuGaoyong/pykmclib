# 快速上手

使用 `pykmclib` 构建并运行一次晶格 kMC 模拟只需清晰的五个步骤：

1. **几何结构**：定义原胞 `KMCUnitCell`，沿晶轴重复生成 `KMCLattice`。
2. **初始构型**：用 `KMCConfiguration` 指定每个格点上的物种占据。
3. **基元过程**：用 `KMCProcess` 描述跃迁/反应，并汇总到 `KMCInteractions`。
4. **组装模型**：将构型与相互作用绑定为 `KMCLatticeModel`。
5. **运行与观测**：配合内置分析插件与终止器运行，获取精确统计量。

## 示例：Langmuir 表面吸脱附

在 $20 \times 20$ 周期性方格点阵上模拟无侧向相互作用的分子吸附（`E -> A`，速率 $k_{\text{ads}} = 2.0$）与脱附（`A -> E`，速率 $k_{\text{des}} = 1.0$）。平衡覆盖度的解析解即 Langmuir 等温线：

$$\theta_{\text{eq}} = \frac{K}{1 + K} = \frac{2}{3} \approx 0.6667, \quad K = \frac{k_{\text{ads}}}{k_{\text{des}}}$$

```python
from pykmclib import (
    EventCounter,
    KMCConfiguration,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCUnitCell,
    TimeAveragedComposition,
    TimeLimitBreaker,
)

# 1. 定义原胞与 20x20 周期性方格晶格
cell = KMCUnitCell(
    cell_vectors=[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    basis_points=[[0, 0, 0]],
)
lattice = KMCLattice(
    unit_cell=cell,
    repetitions=(20, 20, 1),
    periodic=(True, True, False),
)

# 2. 初始化全空表面
config = KMCConfiguration.from_uniform(
    lattice=lattice,
    default_type="E",
    possible_types=["E", "A"],
)

# 3. 使用单格点反应工厂方法定义基元过程
adsorb = KMCProcess.site_reaction("E", "A", rate_constant=2.0)
desorb = KMCProcess.site_reaction("A", "E", rate_constant=1.0)
interactions = KMCInteractions(processes=[adsorb, desorb])

# 4. 组装模型与内置插件
model = KMCLatticeModel(configuration=config, interactions=interactions)
comp = TimeAveragedComposition(time_interval=5.0)
counter = EventCounter(processes=[0], skip_steps=5_000)
breaker = TimeLimitBreaker(max_time=120.0, interval=20)

# 5. 使用快捷参数直接运行
model.run(
    steps=500_000,
    dump_interval=500_000,
    analysis_interval=1,
    seed=42,
    analysis=[comp, counter],
    breakers=[breaker],
    quiet=True,
)

means = comp.mean_coverages(skip_blocks=2)
sems = comp.std_errors(skip_blocks=2)
print(
    f"结束时间 t = {model.simulation_time:.2f}（共执行 {model.steps_executed} 步）"
)
print(f"A 覆盖度 = {means['A']:.4f} +/- {sems['A']:.4f}  （理论值 0.6667）")
print(f"吸附 TOF = {counter.tof():.4f} site^-1 time^-1  （理论值 0.6667）")
```

## 交互式单步推进

在 Jupyter Notebook 调试或编写自定义外层控制逻辑时，可直接逐批步进并读取底层整数网格：

```python
print("初始总逃逸速率:", model.total_rate)
t1 = model.step(10)
print(f"推进 10 步后: t = {t1:.4f}, 物种计数 = {config.type_counts()}")
grid = config.type_indices(reshape=True)  # 形状 (20, 20, 1, 1), dtype int32
```

## 导出轨迹文件

向 `trajectory_filename` 传入字符串或 `pathlib.Path` 即可（传入 `Path` 时会自动创建父目录）：

```python
from pathlib import Path

model.run(
    steps=10_000,
    dump_interval=1_000,
    seed=7,
    trajectory_filename=Path("output/traj.xyz"),
    trajectory_type="xyz",
    quiet=True,
)
```

!!! tip "停留时间加权的重要性"
    在无拒绝（rejection-free）kMC 中，每一步的停留时间 $\Delta t \sim \text{Exp}(R_{\text{tot}})$ 与当前构型的总逃逸速率成反比。测量平衡覆盖度或序参量时，请务必配合 `analysis_interval=1` 使用 `TimeAveragedComposition`，避免按步等权平均带来的系统偏差。详见[分析插件与终止器](../user-guide/analysis-and-breakers.md)。
