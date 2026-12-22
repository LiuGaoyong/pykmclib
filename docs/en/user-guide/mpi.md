# MPI Parallelism

`pykmclib` provides cross-platform MPI parallelism across **Linux, macOS, and Windows** without locking prebuilt PyPI wheels to any specific MPI library or ABI.

## How It Works

Upstream KMCLib's C++ engine uses only 7 standard C MPI primitives (`MPI_Init`, `MPI_Finalize`, `MPI_Comm_rank`, `MPI_Comm_size`, `MPI_Barrier`, `MPI_Bcast`, and `MPI_Allreduce`) to parallelize local configuration matching and custom rate evaluations while replicating the lattice across ranks.

`pykmclib` supports two MPI backends (selected at CMake build time via `KMC_MPI_BACKEND`):

1. **Runtime `mpi4py` bridge (`KMC_MPI_BACKEND=bridge`, default for all PyPI wheels)**:
   - Ships zero `libmpi` linkage inside `_backend`, so serial installs require no MPI libraries and never hit ABI or symbol conflicts.
   - Delegates collective calls via zero-copy `memoryview` buffers to `mpi4py>=3.0`, transparently supporting **MPI 3.0, 3.1, 4.0, 4.1, and 5.0** runtimes (Open MPI 3–5, MPICH 3–5, Intel MPI, HPE Cray MPICH, MVAPICH2, and Microsoft MPI 10.x).
   - Supports custom sub-communicators (`comm.Split(...)`) for hybrid two-level parallelism.
2. **Native C MPI (`-DKMC_ENABLE_MPI=ON` / `KMC_MPI_BACKEND=native`)**:
   - Links directly against the system C MPI library (`MPI::MPI_C`) for HPC clusters where zero Python wrapper overhead is desired.
   - Safely checks `MPI_Initialized` / `MPI_Finalized` so `pykmclib` coexists cleanly with `mpi4py`.

## Installation

Install `pykmclib[mpi]` together with an MPI runtime matching your platform:

=== "Linux / macOS (PyPI wheels)"

    ```bash
    pip install "pykmclib[mpi]" mpich     # or: pip install "pykmclib[mpi]" openmpi
    ```

=== "Windows (PyPI wheel)"

    ```powershell
    pip install "pykmclib[mpi]" impi-rt   # Intel MPI runtime wheel (or install system MS-MPI)
    ```

=== "conda-forge"

    ```bash
    conda install -c conda-forge mpi4py mpich   # Linux/macOS (or openmpi); Windows: msmpi or impi_rt
    pip install pykmclib
    ```

=== "HPC Native Source Build"

    ```bash
    module load mpi
    SKBUILD_CMAKE_DEFINE="KMC_ENABLE_MPI=ON" pip install --no-binary pykmclib pykmclib
    ```

!!! tip "MPI 3.0–5.0 & `mpi4py>=3.0` Compatibility"
    `pykmclib[mpi]` declares `mpi4py>=3.0`: fresh installs automatically resolve the latest `mpi4py 4.1.x` binary wheels on Linux, macOS, and Windows (compatible with MPI 3.0–5.0 runtimes), while existing HPC or conda environments with pre-installed `mpi4py 3.x` built against MPI 3.0/3.1 work without forced upgrades.

## Activation Policy & Controls

`pykmclib` stays **serial by default** (`mpi_info().size == 1`, never importing `mpi4py` and adding zero overhead to regular scripts), and follows a clear activation order:

1. **Explicit Python API** (highest runtime priority):
   - `pykmclib.enable_mpi(comm=None)` — activate MPI (defaults to `mpi4py.MPI.COMM_WORLD`, or accepts a custom `Intracomm` such as `comm.Split(...)`).
   - `pykmclib.disable_mpi()` — detach the runtime bridge and return to serial mode.
   - `with pykmclib.use_mpi(comm=None):` — scoped communicator context manager that restores the previous state on exit.
   - `pykmclib.mpi_info()` — inspect active backend, rank, size, detected launcher, and loaded MPI library version without importing `mpi4py`.
2. **Environment variable `PYKMCLIB_MPI`**:
   - `PYKMCLIB_MPI=1` (`true`/`on`/`yes`): force MPI activation at import time (raises `Error` if `mpi4py` is missing).
   - `PYKMCLIB_MPI=0` (`false`/`off`/`no`): force serial mode even under `mpiexec` / `mpirun` / `srun` (ideal for outer-loop parameter sweeps).
   - `PYKMCLIB_MPI=auto` (or unset, default): auto-activate when a multi-rank launcher (`size > 1`) is detected via `OMPI_COMM_WORLD_SIZE`, `PMI_SIZE`, `PMIX_SIZE`, `MV2_COMM_WORLD_SIZE`, `MPI_LOCALNRANKS`, or Slurm `srun` (`SLURM_PROCID`/`SLURM_STEP_ID` + `SLURM_NTASKS > 1`). If `mpi4py` is not installed, `pykmclib` warns and continues serially.
3. **Command Line Interface (CLI)**:
   - Control per run with `mpi=auto` (default), `mpi=true`, or `mpi=false`.
   - When running under `mpiexec` / `mpirun`, pass an explicit output directory (`-o ./run_out` or `output_dir=./run_out`) so all ranks share one directory; only rank 0 writes trajectories, `.pykmclib/config.yaml`, and `analysis_*.txt` files.

## Usage Patterns

### 1. Single-Trajectory Parallelism (Expensive Custom Rate Calculators)

No code changes are needed when running under `mpirun` / `mpiexec` / `srun`:

```bash
mpirun -n 4 python my_custom_rate_kmc.py
```

Only rank 0 (`MPICommons.isMaster()`) writes stdout banners, trajectories, and built-in analysis reports.

### 2. Outer-Loop Parameter Sweep / Ensemble Averaging (`PYKMCLIB_MPI=0`)

For independent temperatures, pressures, or random seeds, disable intra-trajectory MPI so each rank executes an independent trajectory with zero per-step communication:

```bash
PYKMCLIB_MPI=0 mpirun -n 4 python sweep.py
```

```python
from mpi4py import MPI
import pykmclib

comm = MPI.COMM_WORLD
temperatures = [300.0, 400.0, 500.0, 600.0]
my_T = temperatures[comm.Get_rank()]
# Build and run an independent model on every rank without deadlocks.
```

### 3. Hybrid Two-Level Parallelism (`comm.Split`)

Split `COMM_WORLD` into replica groups and pass each sub-communicator to `pykmclib.use_mpi(subcomm)`:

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

## Measured 1-Core vs 2-Core vs 4-Core Scaling

Reproducible locally with `uv run python benchmarks/bench_mpi.py --repeats 3`. Measured on Apple M2 (4 Performance + 4 Efficiency cores, macOS arm64, Python 3.12, Open MPI 5.0.11 + `mpi4py` 4.1.2, `KMC_MPI_BACKEND=bridge`):

| Workload | 1 core (serial) | 2 cores (speedup) | 4 cores (speedup) | Consistency |
| :--- | ---: | ---: | ---: | :--- |
| Single-traj 3D 2+3-body cluster rate (`10×10×10`, `cutoff=2.2`, 40 steps) | 0.965 s | 0.543 s (**1.78×**, 89%) | 0.328 s (**2.94×**, 74%) | bit-for-bit identical |
| Single-traj 2D 2+3-body cluster rate (`20×20`, `cutoff=3.5`, 80 steps) | 0.891 s | 0.437 s (**2.04×**, 102%) | 0.246 s (**3.63×**, 91%) | bit-for-bit identical |
| Single-traj fixed-rate Langmuir (`20×20`, 20,000 steps) | 0.067 s | 0.097 s (**0.69×**, 34%) | 0.112 s (**0.59×**, 15%) | bit-for-bit identical |
| Multi-replica 2D Ising sweep (8 replicas × 12,000 steps, `PYKMCLIB_MPI=0`) | 1.578 s | 0.794 s (**1.99×**, 99%) | 0.456 s (**3.46×**, 87%) | bit-for-bit identical |

!!! warning "Choosing the Right Parallelism Strategy & RNG"
    - **When to use single-trajectory MPI**: expensive uncached custom rate calculators (multi-body cluster expansions, ML potentials) or very large match lists. Cheap fixed-rate kMC runs faster serially.
    - **Pin BLAS threads**: set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, and `VECLIB_MAXIMUM_THREADS=1` when launching MPI ranks that invoke NumPy BLAS operations.
    - **Deterministic RNG required**: `rng_type="DEVICE"` (hardware entropy) is rejected whenever `MPICommons.size() > 1` because ranks would diverge. Use `"MT"` (default), `"MINSTD"`, `"RANLUX24"`, or `"RANLUX48"`.
