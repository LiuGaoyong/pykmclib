# Installation

`pykmclib` requires **Python 3.10 or newer** and ships prebuilt binary wheels on PyPI and conda-forge.

## Standard Installation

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

## Optional Extras

| Extra | Installs | Use case |
| :--- | :--- | :--- |
| `mpi` | `mpi4py>=3.0` | Cross-platform runtime MPI parallelism (MPI 3.0–5.0) |
| `examples` | `matplotlib>=3.7` | Plotting figures in `examples/` (`--plot`) |
| `test` | `pytest>=8`, `pytest-cov` | Running the test suite |
| `docs` | `mkdocs<2`, `mkdocs-material`, `mkdocs-static-i18n`, `mkdocstrings[python]` | Building this bilingual documentation site locally |

```bash
pip install "pykmclib[mpi]" mpich     # Linux / macOS (or openmpi)
pip install "pykmclib[mpi]" impi-rt   # Windows (or install system MS-MPI)
pip install "pykmclib[examples]"
```

## Supported Prebuilt Wheels

Prebuilt wheels are published for CPython **3.10–3.14**:

| Platform | Architectures | Notes |
| :--- | :--- | :--- |
| Linux | `x86_64`, `aarch64` | Both `manylinux2014` (glibc ≥ 2.17) and `manylinux_2_28` (glibc ≥ 2.28); no `musllinux` wheels |
| macOS | `x86_64` (10.15+), `arm64` (11.0+) | Native Apple Silicon and Intel wheels |
| Windows | `x86_64` | Built with MSVC C++17 |

## Building from Source

The sdist on PyPI is completely self-contained (includes the frozen upstream C++ sources). Source compilation requires a **C++17 compiler**, **CMake ≥ 3.21**, and **Ninja** (optional but recommended).

```bash
# Build from PyPI sdist
pip install --no-binary pykmclib pykmclib

# Build from a local checkout with uv
git clone https://github.com/LiuGaoyong/pykmclib.git
cd pykmclib
uv sync --all-groups --extra examples
```

### Native C MPI Build (HPC Clusters)

Prebuilt PyPI wheels already include the runtime `mpi4py` bridge (`KMC_MPI_BACKEND=bridge`) and work out of the box with `pip install "pykmclib[mpi]"`. If you prefer linking directly against a cluster's native C MPI library (`MPI::MPI_C`) without the Python bridge layer:

```bash
SKBUILD_CMAKE_DEFINE="KMC_ENABLE_MPI=ON" pip install --no-binary pykmclib pykmclib
```

See the [MPI Parallelism Guide](../user-guide/mpi.md) for activation rules, hybrid sub-communicators, and multi-core scaling benchmarks.

## Verifying Your Installation

```bash
python -c "import pykmclib; print(pykmclib.__version__)"
pykmclib model=diffusion1d control.number_of_steps=1000 quiet=true
```
