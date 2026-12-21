# Upstream KMCLib: Snapshot, License, and Syncing

`third_party/KMCLib/` is a **git subtree snapshot** of [leetmaa/KMCLib](https://github.com/leetmaa/KMCLib). Look up the currently pinned commit at any time with:

```bash
uv run python scripts/upstream_info.py
```

Current pinned commit: `747ff805fd32308fd4b5e8d893bf58ad8670a814` (2020-12-29; 458 upstream commits, ~3.5 MB).

## 1. Why a Git Subtree Instead of a Submodule

| Aspect | Submodule | **Subtree (this repository)** |
| :--- | :--- | :--- |
| Self-contained sdist (PyPI / conda-forge) | ❌ scikit-build-core does not run `git submodule update` | ✅ Full C++ source included directly in the sdist |
| Reworking the upstream build (`mpiflag.h`, MD5, `-Werror`) | ❌ Edits pollute submodule working tree | ✅ All build glue lives cleanly under `cxx/` |
| Tracking upstream SHA | ✅ gitlink | ✅ Every sync commit records `git-subtree-split: <sha>` |
| Fresh clone / ZIP / offline CI | ❌ Extra init step required | ✅ Works out of the box |

## 2. Syncing Upstream

```bash
# Pull the latest upstream commit (one squash merge commit per sync)
git subtree pull --prefix=third_party/KMCLib https://github.com/leetmaa/KMCLib.git master --squash

# Regenerate the upstream Python mirror in src/pykmclib/_core/
uv run python scripts/gen_python_layer.py
git diff src/pykmclib/_core
```

## 3. Freeze Rules

1. **Never edit any file under `third_party/KMCLib/`.** All CMake adaptation, Linux compatibility shims, and pybind11 bindings live in `cxx/`.
2. **CI enforces zero drift**: both `git log --first-parent --no-merges --oneline -- third_party/KMCLib` and `git status --porcelain third_party/KMCLib` must be empty.
3. **Mechanical Python mirror (`src/pykmclib/_core/`)**: `scripts/gen_python_layer.py` mirrors `third_party/KMCLib/python/src/KMCLib/` verbatim while rewriting only imports (`KMCLib.Backend → pykmclib.core.backend`, all other `KMCLib.* → pykmclib._core.*`). CI verifies zero drift via `scripts/gen_python_layer.py --check`. All custom pykmclib classes live in `core/`, `analysis/`, `plugins/`, and `io/` as typed subclasses of `_core/`.

## 4. MD5 Handling

Upstream stores Solar Designer's public-domain MD5 implementation in `c++/externals/zip/md5.tar.gz` (`md5/{md5.h,md5.c}`), and `hash.cpp` includes `"externals/md5.h"`. CMake extracts it into the build directory at configure time and compiles `md5.c` **as C++** because `hash.cpp` links C++-mangled `MD5_*` symbols without `extern "C"`.

## 5. Why Upstream `CMakeLists.txt` Is Not Used

Upstream `c++/CMakeLists.txt` requires CMake 2.8 (rejected by CMake ≥ 4), uses the removed `cmake_force_cxx_compiler` module, enables global `-Werror -pedantic`, and writes generated headers back into the source tree (failing on read-only sdist/conda builds). `cxx/CMakeLists.txt` replaces it cleanly while keeping all generated files inside the build directory.
