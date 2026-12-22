# 分析插件与终止器

`pykmclib` 通过在线插件机制在模拟进行期间实时采集统计量并按物理条件中止模拟，无需先将庞大轨迹落盘。

## 内置分析插件（`pykmclib.analysis`）

| 插件类 | 用途 | 推荐 `analysis_interval` |
| :--- | :--- | :--- |
| `TimeAveragedComposition` | 精确**停留时间加权**分块平均物种数、覆盖度及标准误 | `1`（精确） |
| `EventCounter` | 精确统计指定过程编号的执行次数、速率与转换频率（TOF） | `1`（必需） |
| `OnTheFlyMSD` | 在线均方位移（x、y、z、xy、xz、yz、xyz）与误差估计；支持 **C++ 融合循环** | `1`（保证短时延精度并启用 C++ 融合加速） |
| `Composition` | 上游按步等权平均组分插件（保持 KMCLib 兼容） | `1` |
| `ProcessStatistics` | 上游按时间分箱的过程统计（可选空间分辨） | `1` |
| `TimeStepDistribution` | kMC 停留时间步长 $\Delta t$ 直方图 | `1` |

### 为何必须采用停留时间加权？

在无拒绝 kMC 中，系统在构型 $i$ 中的平均停留时间为 $1 / R_{\text{tot}}(i)$。高能激发态通常具有更高的总逃逸速率，停留时间远短于低能态。

- **按步等权平均**（`Composition`）会过度采样短寿命激发态，引入系统偏差。
- **停留时间加权平均**（`TimeAveragedComposition`）严格按物理时间积分：

$$\langle O \rangle = \frac{\sum_k O(t_k)\,\Delta t_k}{\sum_k \Delta t_k}$$

```python
from pykmclib import TimeAveragedComposition

comp = TimeAveragedComposition(time_interval=5.0)
model.run(
    steps=200_000,
    dump_interval=200_000,
    analysis_interval=1,
    seed=1,
    analysis=[comp],
    quiet=True,
)

print("已完成分块数:", comp.n_blocks)
print("时间加权平均覆盖度:", comp.mean_coverages(skip_blocks=2))
print("分块标准误:", comp.std_errors(skip_blocks=2))
```

### 事件计数与转换频率（`EventCounter`）

```python
from pykmclib import EventCounter

counter = EventCounter(processes=[3, 4, 5, 6], skip_steps=50_000)
model.run(
    steps=150_000,
    dump_interval=150_000,
    analysis_interval=1,
    seed=1,
    analysis=[counter],
    quiet=True,
)

print("反应总次数:", counter.count)
print("各过程计数:", counter.per_process)
print("TOF (site^-1 time^-1):", counter.tof())
```

### 在线均方位移（`OnTheFlyMSD`）

```python
from pykmclib import OnTheFlyMSD

msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="B")
model.run(
    steps=200_000,
    dump_interval=200_000,
    analysis_interval=1,
    seed=2014,
    analysis=[msd],
    quiet=True,
)

cutoff = msd.safeCutoff()
t = msd.timeSteps()[:cutoff]
msd_x = msd.results()[0, :cutoff]  # 0:x, 1:y, 2:z, 3:xy, 4:xz, 5:yz, 6:xyz
std_x = msd.stdDev()[0, :cutoff]
```

!!! tip "自动 C++ 融合加速"
    当 `analysis` 由 `OnTheFlyMSD`、`TimeAveragedComposition` 和/或 `EventCounter` 的任意组合构成且 `analysis_interval=1`、`dump_time_interval=None` 时，`KMCLatticeModel.run()` 会自动把 `propagateTime()`、`singleStep()` 与插件统计融合进单次 C++ 循环（`runStepsWithMSD` / `runStepsFused`），几乎零开销且结果与 Python 路径逐 bit 完全一致。

## 编写自定义分析插件

继承 `KMCAnalysisPlugin` 并覆写 `setup`、`registerStep`（可选 `finalize` / `printResults`）：

```python
from pykmclib import KMCAnalysisPlugin


class MagnetizationTracker(KMCAnalysisPlugin):
    def setup(self, step, time, configuration):
        self.up_id = configuration.species_index("U")
        self.prev_time = time
        self.prev_m = self._magnetization(configuration)
        self.weighted_m = 0.0
        self.total_time = 0.0

    def _magnetization(self, configuration):
        ids = configuration.type_indices()  # 高速 int32 数组
        frac_up = (ids == self.up_id).mean()
        return abs(2.0 * frac_up - 1.0)

    def registerStep(self, step, time, configuration):
        dt = time - self.prev_time
        self.weighted_m += self.prev_m * dt
        self.total_time += dt
        self.prev_time = time
        self.prev_m = self._magnetization(configuration)

    @property
    def mean_magnetization(self):
        return (
            self.weighted_m / self.total_time
            if self.total_time > 0
            else self.prev_m
        )
```

## 循环终止器（`pykmclib.plugins`）

### 按物理时间停止（`TimeLimitBreaker`）

```python
from pykmclib import TimeLimitBreaker

breaker = TimeLimitBreaker(max_time=100.0, interval=50)
model.run(
    steps=10_000_000,
    dump_interval=100_000,
    seed=1,
    breakers=[breaker],
    quiet=True,
)

if breaker.triggered:
    print(f"在第 {breaker.stop_step} 步达到物理时间 t={breaker.stop_time:.3f}")
```

将 `interval` 设为适当正整数（如 `50`）可让 `KMCLatticeModel` 在两次时间检查之间于 C++ 内连续分块推进，几乎零开销。

### 自定义终止条件（`KMCBreakerPlugin`）

继承 `KMCBreakerPlugin` 可在表面中毒等物理条件下优雅停机（参考 [ZGB CO 氧化相变](../examples/zgb.md)）：

```python
from pykmclib import KMCBreakerPlugin


class PoisonedBreaker(KMCBreakerPlugin):
    def interval(self) -> int:
        # 吸收态终止器需每步检查，避免下一步因无可用过程而抛错
        return 1

    def evaluate(self, step, time, configuration) -> bool:
        counts = configuration.type_counts()
        return counts["E"] == 0 and (counts["CO"] == 0 or counts["O"] == 0)
```
