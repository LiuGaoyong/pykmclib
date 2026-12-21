# 模拟运行与控制

`KMCLatticeModel` 负责驱动无拒绝（BKL / Gillespie）连续时间动力学蒙特卡洛主循环、管理随机数生成器、写出轨迹并协调分析插件与终止器。

## 控制参数与快捷 `run()`

既可沿用上游兼容的 `KMCControlParameters` 显式传参，也可直接向 `model.run(...)` 传入快捷关键字参数：

=== "快捷参数写法"

    ```python
    model.run(
        steps=100_000,
        dump_interval=10_000,
        analysis_interval=1,
        seed=42,
        quiet=True,
    )
    ```

=== "显式 `KMCControlParameters`"

    ```python
    from pykmclib import KMCControlParameters

    ctrl = KMCControlParameters(
        number_of_steps=100_000,
        dump_interval=10_000,
        analysis_interval=1,
        seed=42,
        rng_type="MT",
    )
    model.run(control_parameters=ctrl, quiet=True)
    ```

为避免歧义，同时传入 `control_parameters` 与快捷参数会抛出 `pykmclib.Error`。

### 支持的随机数引擎

| `rng_type` | C++ 实现 | 说明 |
| :--- | :--- | :--- |
| `"MT"`（默认） | `std::mt19937` | 速度快，固定 `seed` 完全可复现 |
| `"MINSTD"` | `std::minstd_rand` | 最小标准线性同余生成器 |
| `"RANLUX24"` | `std::ranlux24` | 高质量滞后 Fibonacci 生成器 |
| `"RANLUX48"` | `std::ranlux48` | 48 位高精度生成器 |
| `"DEVICE"` | `std::random_device` | 操作系统/硬件真随机熵源（不可复现） |

## 运行时诊断与交互式推进

`KMCLatticeModel` 提供安全的公开只读诊断属性，无需访问私有名称改写字段：

```python
print(model.simulation_time)  # 当前 kMC 物理时钟（运行前为 0.0）
print(model.steps_executed)  # 累计已执行的总步数
print(model.available_sites)  # 当前可发生事件的格点总数
print(model.total_rate)  # 当前总逃逸速率 R_tot（无可用事件时安全返回 0.0）
```

交互式推进 `n` 步并获取更新后的时钟：

```python
t = model.step(50)  # 在 C++ 内执行 50 步并返回最新 simulation_time
```

## 多阶段续跑

在同一 `KMCLatticeModel` 实例上连续调用多次 `model.run(...)` 会自然承接当前构型与 `model.simulation_time`：

```python
# 阶段 1：弛豫（不挂分析插件，全速走 C++ 批处理循环）
model.run(steps=100_000, dump_interval=100_000, seed=1, quiet=True)

# 阶段 2：稳态采样
model.run(
    steps=100_000,
    dump_interval=100_000,
    analysis_interval=1,
    seed=2,
    analysis=[comp, counter],
    quiet=True,
)
```

若需在两阶段之间切换过程集合（例如关闭台阶原子喷射后继续弛豫，见 [CO 诱导 Cu 团聚](../examples/co-induced-clustering.md)），只需用同一个 `KMCConfiguration` 对象构建新的 `KMCLatticeModel(configuration=config, interactions=stage2_interactions)` 即可。

## 轨迹导出与输出静默

- **`trajectory_type="lattice"`**（默认）：输出 Python 脚本格式格点物种快照。
- **`trajectory_type="xyz"`**：输出标准 XYZ 坐标，可直接导入 OVITO、ASE 或 VMD 可视化。
- **`dump_time_interval`**：按等间距物理时间间隔（而非固定步数间隔）写出轨迹。
- **`pathlib.Path` 支持**：传入 `Path` 对象时自动创建不存在的父目录。
- **`quiet=True`**：静默标准输出上的 `KMCLib:` 进度横幅（也可单独使用 `suppress_output()` 上下文管理器）。
