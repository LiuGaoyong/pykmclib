# 安装指南

`pykmclib` 需要 **Python 3.10 及以上版本**，并在 PyPI 与 conda-forge 均提供预编译二进制 wheel。

## 常规安装

=== "pip"

    ```bash
    pip install pykmclib
    ```

=== "uv"

    ```bash
    uv add pykmclib
    ```

=== "conda-forge"

    ```bash
    conda install -c conda-forge pykmclib
    ```

## 可选依赖扩展（Extras）

| 扩展名 | 安装内容 | 用途 |
| :--- | :--- | :--- |
| `mpi` | `mpi4py>=3.0` | 跨平台运行时 MPI 并行计算（兼容 MPI 3.0–5.0） |
| `examples` | `matplotlib>=3.7` | 运行 `examples/` 脚本的 `--plot` 绘图功能 |
| `test` | `pytest>=8`, `pytest-cov` | 运行单元测试与覆盖率检查 |
| `docs` | `mkdocs<2`, `mkdocs-material`, `mkdocs-static-i18n`, `mkdocstrings[python]` | 在本地构建或预览本双语文档站 |

```bash
pip install "pykmclib[mpi]" mpich     # Linux / macOS（或 openmpi）
pip install "pykmclib[mpi]" impi-rt   # Windows（或安装系统 MS-MPI）
pip install "pykmclib[examples]"
```

## 预编译 Wheel 覆盖平台

面向 CPython **3.10–3.14** 发布预编译 wheel：

| 平台 | 架构 | 说明 |
| :--- | :--- | :--- |
| Linux | `x86_64`, `aarch64` | 同时提供 `manylinux2014`（glibc ≥ 2.17）与 `manylinux_2_28`（glibc ≥ 2.28）；不含 `musllinux` |
| macOS | `x86_64`（10.15+）、`arm64`（11.0+） | 原生支持 Apple Silicon 与 Intel |
| Windows | `x86_64` | 使用 MSVC C++17 构建 |

## 从源码编译

PyPI 源码包（sdist）完全自包含（已内置冻结的上游 C++ 源码）。源码编译需具备 **C++17 编译器**、**CMake ≥ 3.21**，推荐同时安装 **Ninja**。

```bash
# 从 PyPI sdist 编译
pip install --no-binary pykmclib pykmclib

# 从 Git 仓库使用 uv 搭建开发环境
git clone https://github.com/LiuGaoyong/pykmclib.git
cd pykmclib
uv sync --all-groups --extra examples
```

### 原生 C MPI 源码编译（超算集群）

官方预编译 PyPI wheel 已默认内置零 `libmpi` 依赖的运行时 `mpi4py` 桥接（`KMC_MPI_BACKEND=bridge`），安装 `pykmclib[mpi]` 与对应运行时即可直接三端运行。若希望在超算集群直接链接系统原生 C MPI 库（`MPI::MPI_C`）：

```bash
SKBUILD_CMAKE_DEFINE="KMC_ENABLE_MPI=ON" pip install --no-binary pykmclib pykmclib
```

详见 [MPI 并行计算指南](../user-guide/mpi.md)。

## 验证安装

```bash
python -c "import pykmclib; print(pykmclib.__version__)"
pykmclib model=diffusion1d control.number_of_steps=1000 quiet=true
```
