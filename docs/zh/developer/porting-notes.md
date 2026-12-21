# pybind11 绑定移植笔记（SWIG → pybind11）

`pykmclib` 用 **pybind11** 完整替换了上游 KMCLib 的 SWIG 包装层，实现了 Linux / macOS / Windows（CPython 3.10–3.14）全平台预编译 wheel，并在零改动上游 C++ 源码的前提下加入了多项高性能桥接接口。

## 1. 目录布局

```text
cxx/bindings/                        每个 C++ 类对应一个独立编译单元
  common.h                           公共头文件与 bind_* 声明
  module.cpp                         PYBIND11_MODULE(_backend)
  coordinate.cpp typebucket.cpp configuration.cpp latticemap.cpp
  process.cpp interactions.cpp latticemodel.cpp timer.cpp
  ontheflymsd.cpp ratecalculator.cpp mpicommons.cpp random.cpp custom.cpp

src/pykmclib/core/backend/
  __init__.py                        导出 Backend、Custom、MPICommons
  Backend.py                         重导出 _backend 并提供 SWIG 兼容 StdVector/StdMap 门面
  Custom.py                          内置 C++ 示例速率计算器
  _backend.<abi>.so / .pyd           CMake 编译安装的 pybind11 扩展模块
  _backend.pyi                       由 scripts/gen_stubs.py 自动生成的类型存根
```

## 2. 核心语义适配与 C++ 快速路径

### 2.1 SWIG 容器门面（`Backend.py`）

上游 `_core` 代码直接构造 `Backend.StdVectorInt(...)` / `Backend.StdMapStringInt(...)` 并调用 `.size()` / `.push_back()`。`Backend.py` 使用 `list`/`dict` 子类模拟该接口，并在 `_StdVector` 中增加了 `type(value) is list` / `type(value) is int` 零 ABC 快路径，以及对不可变标量跳过 `copy.deepcopy` 的优化；对于可变元素（如 `TypeBucket`），仍保留独立深拷贝语义与 SWIG 保持一致。

### 2.2 零上游改动 C++ 加速绑定（`cxx/bindings/`）

全部在不改动 `third_party/KMCLib/` 任何一行的前提下实现：

- **`latticemodel.cpp`**：新增 `runSteps(max_steps)` 与 `runStepsWithMSD(max_steps, timer, msd)` 在 C++ 侧按块步进。**刻意保持 GIL 持有**，因为上游 `random.cpp` 使用进程级静态全局 RNG，且 `singleStep()` 可能回调 Python 速率计算器。
- **`configuration.cpp`**：
  - 新增接受 C 连续 `(N, 3)` `float64` NumPy 数组 + 扁平 `std::vector<std::string>` 的高速构造重载（首参标注 `.noconvert()`，保证原有列表调用零额外探测开销）。
  - 为嵌套列表构造器增加空格点校验，将上游 `elements_[i][0]` 越界段错误转为清晰的 Python `ValueError`。
  - 新增单遍扁平读取 `siteTypes(flat=True)` 与 1D 连续 `np.int32` 导出 `siteTypeIndices()`。
- **`ratecalculator.cpp`**：`PyRateCalculator::backendRateCallback` 直接用 `std::memcpy` 构造 `(len, 3)` `py::array_t<double>` 及 `py::tuple` of `py::str`，消除高频 Python 浮点列表拆装箱开销。

### 2.3 生命周期保持（`py::keep_alive`）

| C++ 内部持有的引用 | pybind11 生命周期策略 |
| :--- | :--- |
| `Interactions(..., const RateCalculator&)` | `py::keep_alive<1, 4>()` |
| `LatticeModel(Configuration&, SimulationTimer&, ..., Interactions&)` | `keep_alive<1, 2>()`、`keep_alive<1, 3>()`、`keep_alive<1, 5>()` |
| `OnTheFlyMSD(const Configuration&, ...)` | `py::keep_alive<1, 2>()` |
| `interactions()` / `configuration()` / `latticeMap()` / `rateCalculator()` / `processes()` | `py::return_value_policy::reference_internal` |

### 2.4 Linux `manylinux_2_28` 符号兼容垫片与构建期安全补丁

上游 `random.cpp` 调用 `std::random_device::entropy()` 引入了超出 `manylinux_2_28` 上限的 `GLIBCXX_3.4.25` 符号。发布 Linux wheel 时传入 `-DKMC_PORTABLE_LINUX_WHEEL=ON`，通过 `--wrap=_ZNKSt13random_device13_M_getentropyEv` 重定向至 `cxx/compat/random_device_entropy.cpp`（返回 32 bit 熵值以保持 `Backend.DEVICE` 可用）。

此外，上游 `hash.cpp`（`hashCustomRateInput`）与 `matcher.cpp`（`Matcher::updateSingleRate`）存在 `while ( (*it1).distance <= cutoff && it1 != config_match_list.end())` 越界读缺陷：当匹配列表所有格点均位于 `cutoff` 内时（例如二维六方晶格 `cutoff=1.5`，`range=1` 最大距离 $\sqrt{2} < 1.5$），会先解引用 `end()` 再判尾导致堆越界读甚至 `SIGSEGV`。为保持 `third_party/KMCLib/` 零改动，`cxx/CMakeLists.txt` 在构建目录生成副本并交换短路判断顺序（`it1 != config_match_list.end() && (*it1).distance <= cutoff`）后参与编译。

## 3. 上游测试已知跳过项

执行 `uv run python scripts/run_upstream_tests.py --units` 共运行 190 项上游单元测试，其中 **187 项通过**，**3 项为已知平台/NumPy/计时跳过项（`XFAIL`）**：

1. `CheckUtilitiesTest.testCheckCellVectors` — NumPy ≥ 1.24 拒绝不规则嵌套列表构造数组。
2. `KMCLatticeModelTest.testRunRngTypeDevice` — 现代系统 `std::random_device` 具备真实熵源，因此接受 `DEVICE`。
3. `TrajectoryTest.testAppendAndFlushTime` — 对两次追加的墙钟时间间隔 `< 0.1 s` 做硬断言，高负载下易抖动。

全部 **8 项上游端到端功能测试**（`--functests`）全部通过。
