# Binding Layer Porting Notes: SWIG → pybind11

`pykmclib` replaces KMCLib's legacy SWIG wrapper with **pybind11** to enable reliable prebuilt wheels across Linux, macOS, and Windows (CPython 3.10–3.14) while adding zero-upstream-edit C++ fast paths.

## 1. Layout

```text
cxx/bindings/                        one translation unit per bound C++ class
  common.h                           shared includes + bind_* declarations
  module.cpp                         PYBIND11_MODULE(_backend)
  coordinate.cpp typebucket.cpp configuration.cpp latticemap.cpp
  process.cpp interactions.cpp latticemodel.cpp timer.cpp
  ontheflymsd.cpp ratecalculator.cpp mpicommons.cpp random.cpp custom.cpp

src/pykmclib/core/backend/
  __init__.py                        re-exports Backend, Custom, MPICommons
  Backend.py                         re-exports _backend + SWIG-compatible StdVector/StdMap façades
  Custom.py                          built-in C++ example rate calculators
  _backend.<abi>.so / .pyd           compiled pybind11 module (installed by CMake)
  _backend.pyi                       generated type stub (scripts/gen_stubs.py)
```

## 2. Key Semantic Decisions & Fast Paths

### 2.1 SWIG Container Façades (`Backend.py`)

Upstream `_core` constructs `Backend.StdVectorInt(...)` / `Backend.StdMapStringInt(...)` and calls `.size()` / `.push_back()`. `Backend.py` provides `list`/`dict` subclasses with fast paths avoiding `numbers.Integral` ABC virtual-subclass checks on C++-returned lists and avoiding `copy.deepcopy` on immutable Python scalars (`str`, `int`, `float`, `bool`). Mutable elements such as `TypeBucket` still receive independent copies via `deepcopy`, matching SWIG semantics.

### 2.2 C++ Fast-Path Bindings (`cxx/bindings/`)

All added without editing a single line under `third_party/KMCLib/`:

- **`latticemodel.cpp`**: `runSteps(max_steps)` and `runStepsWithMSD(max_steps, timer, msd)` execute chunked loops directly inside C++ while **keeping the GIL held** (required because upstream `random.cpp` uses process-global static RNG state and `singleStep()` may call Python rate calculators).
- **`configuration.cpp`**:
  - Fast `py::init` overload taking a C-contiguous `(N, 3)` `float64` NumPy array + flat `std::vector<std::string>` + `possible_types` (`.noconvert()` on the array argument so list inputs dispatch directly to the legacy overload with zero overhead).
  - Empty-site guard on the nested-list overload turning upstream `elements_[i][0]` segfaults into a clean Python `ValueError`.
  - `siteTypes(flat=True)` returning a flat `py::list` of `py::str` in one pass, and `siteTypeIndices()` returning a contiguous 1D `np.int32` array.
- **`ratecalculator.cpp`**: `PyRateCalculator::backendRateCallback` constructs a `(len, 3)` `py::array_t<double>` directly via `std::memcpy` and `py::tuple` of `py::str`, eliminating per-call Python float boxing.

### 2.3 Reference Lifetimes (`py::keep_alive`)

| C++ Reference Stored | Lifetime Policy |
| :--- | :--- |
| `Interactions(..., const RateCalculator&)` | `py::keep_alive<1, 4>()` |
| `LatticeModel(Configuration&, SimulationTimer&, ..., Interactions&)` | `keep_alive<1, 2>()`, `keep_alive<1, 3>()`, `keep_alive<1, 5>()` |
| `OnTheFlyMSD(const Configuration&, ...)` | `py::keep_alive<1, 2>()` |
| `interactions()` / `configuration()` / `latticeMap()` / `rateCalculator()` / `processes()` | `py::return_value_policy::reference_internal` |

### 2.4 Linux `manylinux_2_28` Portability Shim & Build-Time Safety Patches

Upstream `random.cpp` calls `std::random_device::entropy()`, which references `GLIBCXX_3.4.25` (exceeding `manylinux_2_28`'s `GLIBCXX_3.4.24` ceiling). Published Linux wheels pass `-DKMC_PORTABLE_LINUX_WHEEL=ON`, linking `--wrap=_ZNKSt13random_device13_M_getentropyEv` to `cxx/compat/random_device_entropy.cpp` (returning 32 bits of entropy so `Backend.DEVICE` remains enabled).

Additionally, upstream `hash.cpp` (`hashCustomRateInput`) and `matcher.cpp` (`Matcher::updateSingleRate`) evaluate `while ( (*it1).distance <= cutoff && it1 != config_match_list.end())`, dereferencing `end()` whenever every site in the match list falls inside `cutoff` (for example a 2D hexagonal lattice with `cutoff=1.5`, where `range=1` has maximum distance $\sqrt{2} < 1.5$). To keep `third_party/KMCLib/` completely untouched, `cxx/CMakeLists.txt` applies a build-tree copy of those two files with the short-circuit operands swapped (`it1 != config_match_list.end() && (*it1).distance <= cutoff`).

## 3. Known Failures in Upstream Unit Tests

Running `uv run python scripts/run_upstream_tests.py --units` executes 190 upstream tests: **187 pass** and **3 are known platform/NumPy/timing `XFAIL`s**:

1. `CheckUtilitiesTest.testCheckCellVectors` — NumPy ≥ 1.24 rejects ragged list-of-lists arrays.
2. `KMCLatticeModelTest.testRunRngTypeDevice` — `std::random_device` reports real entropy on modern OSes, so `DEVICE` is accepted.
3. `TrajectoryTest.testAppendAndFlushTime` — asserts wall-clock elapsed time `< 0.1 s` (flakes under CI load).

All **8 upstream end-to-end functional tests** (`--functests`) pass cleanly.
