# 过程与速率计算器

`pykmclib` 使用 `KMCProcess`（单占位）或 `KMCBucketProcess`（多粒子桶）描述基元事件，汇总至 `KMCInteractions`，并可挂接自定义 `KMCRateCalculatorPlugin` 动态计算依赖局域环境的反应速率。

## 定义基元过程（`KMCProcess`）

### 常用工厂方法

针对最常见的三类晶格事件，可直接使用内置类方法减少样板代码：

```python
from pykmclib import KMCProcess

# 1. 单格点反应（吸附、脱附、自旋翻转）
adsorb = KMCProcess.site_reaction(
    "E", "CO", basis_sites=(0,), rate_constant=1.4e9
)

# 2. 两格点扩散跃迁（自动生成 move_vectors 以支持 OnTheFlyMSD 追踪）
hop_right = KMCProcess.hop(
    displacement=[1, 0, 0],
    species="A",
    vacancy="V",
    basis_sites=(0,),
    rate_constant=1.5,
    track_move=True,
)

# 3. 两格点反应（解离吸附或 Langmuir-Hinshelwood 反应）
react_co2 = KMCProcess.pair_reaction(
    displacement=[0.5, 0.0, 0.0],
    before=("CO", "O"),
    after=("E", "E"),
    basis_sites=(0,),
    rate_constant=1.2e6,
)
```

### 通用多格点构造

需要指定阻挡位或更复杂的局域模板时，可直接调用 `KMCProcess(...)`：

```python
process = KMCProcess(
    coordinates=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
    elements_before=["A", "V", "*"],
    elements_after=["V", "A", "*"],
    move_vectors=[(0, [1, 0, 0]), (1, [-1, 0, 0])],
    basis_sites=[0],
    rate_constant=2.5,
)
```

!!! note "避免重复计数对称格点对"
    对于对称的双格点事件（如方格点阵上的 $\text{O}_2$ 解离吸附 `E + E -> O + O`），只需列出半数键矢量（`[1, 0, 0]` 与 `[0, 1, 0]`），保证每条无向键只匹配一次；而对于不对称反应（`CO + O -> E + E`），则须列出全部四个方向（`±x`、`±y`）。

## 组装相互作用（`KMCInteractions`）

```python
from pykmclib import KMCInteractions

interactions = KMCInteractions(
    processes=[adsorb, hop_right, react_co2],
    implicit_wildcards=True,
)
```

默认 `implicit_wildcards=True` 表示匹配截断半径内未显式列出的格点自动视为通配符 `"*"`。

## 自定义速率计算器（`KMCRateCalculatorPlugin`）

当跃迁势垒或反应速率依赖局域近邻环境（如 Ising 耦合、集团展开哈密顿量或 BEP 关系）时，继承 `KMCRateCalculatorPlugin`：

```python
import math
from pykmclib import KMCRateCalculatorPlugin


class IsingRateCalculator(KMCRateCalculatorPlugin):
    kbt_over_j: float = 1.0

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ) -> float:
        # coords 已在 C++ 端通过 memcpy 直接构造成 (N, 3) float64 NumPy 数组
        s0 = 1 if types_before[0] == "U" else -1
        neighbors = sum(1 if sp == "U" else -1 for sp in types_before[1:])
        delta_e = 2.0 * s0 * neighbors
        return (
            rate_constant
            if delta_e <= 0.0
            else rate_constant * math.exp(-delta_e / self.kbt_over_j)
        )

    def cutoff(self) -> float:
        return 1.1  # 包含最近邻（距离 1.0）

    def cacheRates(self) -> bool:
        return True  # 在 C++ 端按局域环境哈希缓存速率
```

### 优雅绑定参数（无需手写包装子类）

上游 KMCLib 内部固定以 `calculator_cls(configuration)` 无参形式实例化速率类。`pykmclib` 提供三种简洁的参数绑定方式：

```python
# 方式 1：直接在 setRateCalculator 中传入关键字参数
interactions.setRateCalculator(IsingRateCalculator, kbt_over_j=1.2)

# 方式 2：使用 .configured(...) 派生参数化子类
WarmIsing = IsingRateCalculator.configured(kbt_over_j=1.2)
interactions = KMCInteractions(processes=processes, rate_calculator=WarmIsing)

# 方式 3：按名称调用内置 C++ 速率计算器
interactions.setRateCalculator("IsingTestCalculator")
```

### 速率缓存策略

- 只要 `rate()` 仅依赖局域几何与物种 `(coords, types_before, types_after, process_number)`（不依赖全局坐标或时间），就应让 `cacheRates()` 返回 `True`。C++ 引擎会对每种局域环境做哈希缓存，预热后几乎零 Python 回调，速度接近纯 C++。
- 若仅有少数过程依赖全局位置或外场，可在 `excludeFromCaching()` 中返回这些过程编号，其余过程继续享受缓存加速。
- 即使关闭缓存，`pykmclib` 在 `cxx/bindings/ratecalculator.cpp` 中也通过 `std::memcpy` 零拆装箱直接构造 `(N, 3)` NumPy 数组传入 `rate()`。
