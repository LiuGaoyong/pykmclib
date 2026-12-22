# MPI 并行计算

`pykmclib` 面向 **Linux、macOS 与 Windows** 三端提供开箱即用的跨平台 MPI 并行支持，且不将预编译 PyPI wheel 绑定到任何特定 MPI 库或 ABI。

## 工作原理

上游 KMCLib 的 C++ 引擎实际只使用 7 个标准 C MPI 基础原语（`MPI_Init`、`MPI_Finalize`、`MPI_Comm_rank`、`MPI_Comm_size`、`MPI_Barrier`、`MPI_Bcast`、`MPI_Allreduce`），在全格点复制模型下将每步的局域构型匹配与自定义速率计算均匀分发到各个 MPI 进程执行。

`pykmclib` 提供两种构建后端（通过 CMake 参数 `KMC_MPI_BACKEND` 控制）：

1. **运行时 `mpi4py` 桥接（`KMC_MPI_BACKEND=bridge`，全部官方 PyPI wheel 默认模式）**：
   - `_backend` 扩展不硬链接任何 `libmpi` 动态库，普通串行用户零 MPI 依赖，也不会与外部 MPI 运行时发生符号或 ABI 冲突。
   - 激活后通过零拷贝 `memoryview` 缓冲将集合通信委托给 `mpi4py>=3.0`，天然兼容 **MPI 3.0 / 3.1 / 4.0 / 4.1 / 5.0** 运行时（Open MPI 3–5、MPICH 3–5、Intel MPI、HPE Cray MPICH、MVAPICH2 以及 Windows Microsoft MPI 10.x）。
   - 支持传入自定义子通信子（`comm.Split(...)`）实现“多副本 × 单轨迹多核”两级混合并行。
2. **原生 C MPI 编译（`-DKMC_ENABLE_MPI=ON` / `KMC_MPI_BACKEND=native`）**：
   - 直接链接系统 C MPI 库（`MPI::MPI_C`），适合超算集群追求极致零胶水开销的场景。
   - 通过构建树补丁校验 `MPI_Initialized` / `MPI_Finalized`，可与同一进程中先导入的 `mpi4py` 安全共存。

## 安装方式

安装 `pykmclib[mpi]` 并搭配适配当前操作系统的 MPI 运行时：

=== "Linux / macOS（PyPI 二进制 wheel）"

    ```bash
    pip install "pykmclib[mpi]" mpich     # 或：pip install "pykmclib[mpi]" openmpi
    ```

=== "Windows（PyPI 二进制 wheel）"

    ```powershell
    pip install "pykmclib[mpi]" impi-rt   # Intel MPI 官方 wheel（也可安装系统版 MS-MPI）
    ```

=== "conda-forge"

    ```bash
    conda install -c conda-forge mpi4py mpich   # Linux/macOS（或 openmpi）；Windows 可用 msmpi 或 impi_rt
    pip install pykmclib
    ```

=== "超算集群原生源码编译"

    ```bash
    module load mpi
    SKBUILD_CMAKE_DEFINE="KMC_ENABLE_MPI=ON" pip install --no-binary pykmclib pykmclib
    ```

!!! tip "关于 MPI 3.0–5.0 与 `mpi4py>=3.0` 兼容性"
    `pykmclib[mpi]` 声明依赖为 `mpi4py>=3.0`：全新环境执行 `pip install "pykmclib[mpi]"` 会自动装入覆盖三端的 `mpi4py 4.1.x` 预编译二进制 wheel（兼容 MPI 3.0–5.0 运行时）；而老超算集群或 conda 环境中已基于 MPI 3.0/3.1 预装的 `mpi4py 3.x` 也能直接无缝工作，不会被强行覆盖或触发源码重编译。

## 激活策略与控制接口

`pykmclib` **默认纯串行**（普通运行下绝不导入 `mpi4py`，`mpi_info().size == 1`，零性能开销），并遵循清晰的优先级策略：

1. **显式 Python API**（运行时最高优先级）：
   - `pykmclib.enable_mpi(comm=None)`：显式激活 MPI（默认绑定 `mpi4py.MPI.COMM_WORLD`，也支持传入 `comm.Split(...)` 子通信子）。
   - `pykmclib.disable_mpi()`：关闭运行时桥接，立即恢复串行模式。
   - `with pykmclib.use_mpi(comm=None):`：上下文管理器，退出时自动恢复进入前的通信子或串行状态。
   - `pykmclib.mpi_info()`：查询当前后端类型、激活状态、rank/size、检测到的启动器与 MPI 库版本（不会主动触发 `import mpi4py`）。
2. **环境变量 `PYKMCLIB_MPI`**：
   - `PYKMCLIB_MPI=1`（`true`/`on`/`yes`）：导入时强制激活（若缺少 `mpi4py` 直接抛 `Error`）。
   - `PYKMCLIB_MPI=0`（`false`/`off`/`no`）：即使运行在 `mpiexec` / `mpirun` / `srun` 下也强制保持串行（外层多副本参数扫描专用退避开关）。
   - `PYKMCLIB_MPI=auto`（未设置时默认）：自动探测 `OMPI_COMM_WORLD_SIZE`、`PMI_SIZE`、`PMIX_SIZE`、`MV2_COMM_WORLD_SIZE`、`MPI_LOCALNRANKS` 以及 Slurm `srun`（同时校验 `SLURM_PROCID`/`SLURM_STEP_ID` 且 `SLURM_NTASKS > 1`，避免单进程 `sbatch` 外壳误报）。若检测到多进程启动器但未装 `mpi4py`，发出 `RuntimeWarning` 并回退串行。
3. **命令行工具（CLI）**：
   - 通过 `mpi=auto`（默认）、`mpi=true`、`mpi=false` 控制单次命令行运行；
   - 在 `mpiexec`/`mpirun` 下运行 CLI 时建议显式指定 `-o ./run_out`（或 `output_dir=./run_out`）使各 rank 共享目录，仅主进程（rank 0）写出轨迹、`.pykmclib/config.yaml` 与 `analysis_*.txt`。

## 典型用法

### 1. 单轨迹并行（昂贵自定义速率计算器）

无需修改脚本代码，直接用启动器拉起多进程即可自动激活：

```bash
mpirun -n 4 python my_custom_rate_kmc.py
```

仅 rank 0（`MPICommons.isMaster()`）负责输出进度日志、轨迹文件与内置分析报告。

### 2. 外层参数扫描 / 多副本统计（`PYKMCLIB_MPI=0`）

批量扫描温度、压力或独立随机种子时，通过 `PYKMCLIB_MPI=0` 关闭轨迹内 MPI，让每个进程零通信开销地独立跑一条轨迹：

```bash
PYKMCLIB_MPI=0 mpirun -n 4 python sweep.py
```

```python
from mpi4py import MPI
import pykmclib

comm = MPI.COMM_WORLD
temperatures = [300.0, 400.0, 500.0, 600.0]
my_T = temperatures[comm.Get_rank()]
# 各 rank 独立构造并运行模型，绝不死锁且接近线性扩展。
```

### 3. 两级混合并行（`comm.Split` 子通信子）

将 `COMM_WORLD` 按副本拆分为子通信子后传给 `pykmclib.use_mpi(subcomm)`：

```python
from mpi4py import MPI
import pykmclib

world = MPI.COMM_WORLD
replica_id = world.Get_rank() // 2
subcomm = world.Split(color=replica_id, key=world.Get_rank())
try:
    with pykmclib.use_mpi(subcomm):
        model.run(steps=10_000, seed=100 + replica_id, quiet=True)
finally:
    subcomm.Free()
```

## 实测 1 核（串行）vs 2 核 vs 4 核对比加速

在仓库根目录执行 `uv run python benchmarks/bench_mpi.py --repeats 3` 可完整复现。以下数据实测于 Apple M2（4 性能核 + 4 能效核，macOS arm64，Python 3.12，Open MPI 5.0.11 + `mpi4py` 4.1.2，默认 `KMC_MPI_BACKEND=bridge`）：

| 测试负载 | 1 核（串行） | 2 核（加速比 / 效率） | 4 核（加速比 / 效率） | 结果一致性 |
| :--- | ---: | ---: | ---: | :--- |
| 单轨迹 3D 2+3 体簇展开速率（`10×10×10`，`cutoff=2.2`，40 步） | 0.965 s | 0.543 s（**1.78×**，89%） | 0.328 s（**2.94×**，74%） | 逐 bit 完全一致 |
| 单轨迹 2D 2+3 体簇展开速率（`20×20`，`cutoff=3.5`，80 步） | 0.891 s | 0.437 s（**2.04×**，102%） | 0.246 s（**3.63×**，91%） | 逐 bit 完全一致 |
| 单轨迹廉价固定速率 Langmuir（`20×20`，20,000 步） | 0.067 s | 0.097 s（**0.69×**，34%） | 0.112 s（**0.59×**，15%） | 逐 bit 完全一致 |
| 多副本 2D Ising 温度扫描（8 副本 × 12,000 步，`PYKMCLIB_MPI=0`） | 1.578 s | 0.794 s（**1.99×**，99%） | 0.456 s（**3.46×**，87%） | 逐 bit 完全一致 |

!!! warning "选型建议与注意事项"
    - **何时使用单轨迹 MPI**：适合单次评估昂贵的未缓存自定义速率计算器（多体簇展开、ML 势代理模型）或超大匹配列表；廉价固定速率 kMC 直接串行运行更快。
    - **固定 BLAS 线程数**：当自定义速率中调用 NumPy 矩阵运算时，建议设置 `OMP_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1`、`MKL_NUM_THREADS=1`、`VECLIB_MAXIMUM_THREADS=1`，避免多进程线程争抢。
    - **必须使用确定性 RNG**：当 `MPICommons.size() > 1` 时，`rng_type="DEVICE"`（硬件真随机）会被显式拒绝，因为各进程随机流无法同步；请使用 `"MT"`（默认）、`"MINSTD"`、`"RANLUX24"` 或 `"RANLUX48"`。
