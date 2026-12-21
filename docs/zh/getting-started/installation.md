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
| `examples` | `matplotlib>=3.7` | 运行 `examples/` 脚本的 `--plot` 绘图功能 |
| `test` | `pytest>=8`, `pytest-cov` | 运行单元测试与覆盖率检查 |
| `docs` | `mkdocs<2`, `mkdocs-material`, `mkdocs-static-i18n`, `mkdocstrings[python]` | 在本地构建或预览本双语文档站 |

```bash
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

### 启用 MPI 并行（实验性）

默认构建为串行版本。若本地已安装 MPI 工具链，可通过 CMake 开关启用：

```bash
SKBUILD_CMAKE_DEFINE="KMC_ENABLE_MPI=ON" pip install --no-binary pykmclib pykmclib
```

!!! warning
    MPI 代码路径自上游 KMCLib 保留，但官方 wheel 均为串行版本，且 MPI 运行尚未在 CI 中进行自动化验证。

## 验证安装

```bash
python -c "import pykmclib; print(pykmclib.__version__)"
pykmclib model=diffusion1d control.number_of_steps=1000 quiet=true
```
