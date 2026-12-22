# 性能与基准测试

`pykmclib` 在严格冻结上游 C++ 核心源码（`third_party/KMCLib/` 零改动）的前提下，于 `cxx/bindings/` 与 Python 封装层精准消除了跨语言边界热点。所有快速路径均经回归测试验证与 `pykmclib._core` **逐 bit 完全等价**。

## 实测基准结果

在仓库根目录运行以下命令即可复现全部基准与等价性校验：

```bash
uv run python benchmarks/bench_kmc.py
```

Apple Silicon（macOS arm64，Python 3.12）实测对比：

| 基准场景 | 优化前 | 当前版本 | 加速比 | 核心优化手段 |
| :--- | ---: | ---: | ---: | :--- |
| Langmuir 20×20 裸循环（20 万步） | 0.846 s（236.5 ksteps/s） | **0.677 s**（295.5 ksteps/s） | **1.25×** | C++ `runSteps()` 分块步进（逼近纯 C++ 上限） |
| Langmuir + `TimeAveragedComposition`（20 万步） | 1.578 s（126.8 ksteps/s） | **0.677 s**（295.6 ksteps/s） | **2.33×** | C++ `runStepsFused()` 融合循环与 $O(n_{\text{types}})$ 过程增量计数 |
| 1D 扩散 + `OnTheFlyMSD`（20 万步） | 0.691 s（289.4 ksteps/s） | **0.475 s**（420.7 ksteps/s） | **1.45×** | C++ `runStepsWithMSD()` 融合循环 |
| `config.types()`（40×40，2,000 次） | 0.241 s（120.5 µs/次） | **0.017 s**（8.5 µs/次） | **14.2×** | C++ `siteTypes()` 单遍扁平构造 |
| `config.type_indices()`（40×40，2,000 次） | 0.241 s（对比旧 `types()`） | **0.007 s**（3.4 µs/次） | **34.4×** | C++ `siteTypeIndices()` 连续 `int32` NumPy 数组 |
| 未缓存 Python 速率回调（40×40，2 万步） | 0.565 s（35.4 ksteps/s） | **0.374 s**（53.4 ksteps/s） | **1.51×** | `PyObject_VectorcallMethod`、物种字符串驻留与 `rate()` 直调 |
| 30³（27,000 格点）晶格与后端初始化 | 0.111 s（110.7 ms） | **0.048 s**（47.5 ms） | **2.31×** | C++ NumPy `Configuration` 重载构造 + `_StdVector` 零 `deepcopy` |

## 多核 MPI 对比加速

在仓库根目录执行以下命令可复现 1 核（串行）vs 2 核 vs 4 核 MPI 扩展性测试（需安装 `mpi4py` 与 `mpirun`/`mpiexec`）：

```bash
uv run python benchmarks/bench_mpi.py --repeats 3
```

Apple M2（4 性能核 + 4 能效核，macOS arm64，Python 3.12，Open MPI 5.0.11 + `mpi4py` 4.1.2，默认 `KMC_MPI_BACKEND=bridge`）实测结果：

| 测试负载 | 1 核（串行） | 2 核（加速比 / 效率） | 4 核（加速比 / 效率） | 结果一致性 |
| :--- | ---: | ---: | ---: | :--- |
| 单轨迹 3D 2+3 体簇展开速率（`10×10×10`，`cutoff=2.2`，40 步） | 0.965 s | 0.543 s（**1.78×**，89%） | 0.328 s（**2.94×**，74%） | 逐 bit 完全一致 |
| 单轨迹 2D 2+3 体簇展开速率（`20×20`，`cutoff=3.5`，80 步） | 0.891 s | 0.437 s（**2.04×**，102%） | 0.246 s（**3.63×**，91%） | 逐 bit 完全一致 |
| 单轨迹廉价固定速率 Langmuir（`20×20`，20,000 步） | 0.067 s | 0.097 s（**0.69×**，34%） | 0.112 s（**0.59×**，15%） | 逐 bit 完全一致 |
| 多副本 2D Ising 温度扫描（8 副本 × 12,000 步，`PYKMCLIB_MPI=0`） | 1.578 s | 0.794 s（**1.99×**，99%） | 0.456 s（**3.46×**，87%） | 逐 bit 完全一致 |

完整安装、激活策略与两级混合并行示例见 [MPI 并行计算指南](mpi.md)。

## 实用性能调优建议

1. **合理设置 `dump_interval` 与终止器 `interval()`**
   `KMCLatticeModel.run()` 会在相邻的轨迹写出、Python 分析回调或终止检查之间自动批量步进（单块上限 10,000 步以保证 `Ctrl+C` 响应）。弛豫阶段将 `dump_interval` 设为总步数即可全程留在 C++ 内执行。
2. **自定义 Python 速率计算器优先开启 `cacheRates() -> True`**
   只要速率仅取决于局域近邻环境，开启 C++ 哈希缓存即可在短时预热后消除绝大部分 Python 回调开销。
3. **在分析插件中用 `config.type_indices()` 替代 `config.types()`**
   直接获取 C++ 生成的连续 `int32` 数组并配合 NumPy 向量化归约，比构造 Python 字符串列表快一个数量级以上。
4. **将弛豫与采样分为两个阶段**
   弛豫阶段传 `analysis=None` 跑满 C++ 批处理速度，进入稳态后再挂载 `TimeAveragedComposition` 或 `EventCounter`。
5. **多任务并行请使用多进程而非多线程**
   上游 KMCLib 的 C++ 随机数引擎（`third_party/KMCLib/c++/src/random.cpp`）使用进程级全局静态状态。批量扫描参数请使用 `pykmclib -m ...` 或 Python `multiprocessing` 多进程。
