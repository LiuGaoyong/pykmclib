# Build, Release & GitHub Pages Guide

This guide documents the local development workflow, PyPI / conda-forge release automation, and the complete setup tutorial for hosting this bilingual documentation at **<https://liugaoyong.github.io/pykmclib/>** synced automatically with GitHub Releases.

---

## 1. Build Pipeline

```text
pyproject.toml            PEP 517: scikit-build-core + pybind11
      │
      ▼
CMakeLists.txt            add_subdirectory(cxx)
      │
      ├── cxx/CMakeLists.txt
      │     ├─ gen/mpiflag.h           generated from cxx/mpiflag.h.in (in build dir)
      │     ├─ md5/                    extracted from c++/externals/zip/md5.tar.gz
      │     ├─ kmc_core                static lib ← third_party/KMCLib/c++/src/*.cpp + md5
      │     ├─ kmc_custom              static lib ← third_party/KMCLib/c++/custom/*.cpp
      │     └─ _backend.<soabi>        module ← cxx/bindings/*.cpp + pybind11
      │
      └── install() → pykmclib/core/backend/_backend.* inside the wheel
```

## 2. Local Development & Full CI Checklist

```bash
uv sync --all-groups --extra examples --extra docs
uv run ruff check .
uv run ruff format --check .
uv run pyright
uv run pytest -q --cov=pykmclib
uv run python scripts/run_upstream_tests.py --units
uv run python scripts/run_upstream_tests.py --functests
uv run python scripts/gen_python_layer.py --check
uv run python scripts/gen_stubs.py --check
uv run python benchmarks/bench_kmc.py
uv run mkdocs build --strict
uv build
```

Preview the bilingual documentation live with hot reload:

```bash
uv run mkdocs serve
# Open http://127.0.0.1:8000/ (English) and http://127.0.0.1:8000/zh/ (简体中文)
```

---

## 3. Releasing to PyPI & GitHub Releases

The single source of truth for version is `__version__` in `src/pykmclib/__init__.py`.

1. Update `__version__` and `CHANGELOG.md`, refresh `uv.lock` (`uv lock`), commit, and push `main` first so daily `CI` turns green.
2. Tag and push the release tag:
   ```bash
   git tag v0.2.0 && git push origin v0.2.0
   ```
3. Pushing a `v*` tag triggers two cleanly separated workflows:
   - **`.github/workflows/wheels.yml` (`Wheels & Release`)**: gates on `.github/workflows/ci.yml` and tag/`__version__` parity, builds CPython 3.10–3.14 wheels across Linux (`manylinux2014` & `manylinux_2_28`, `x86_64` & `aarch64`), macOS (`x86_64` & `arm64`), and Windows (`x86_64`) plus sdist, publishes to PyPI via Trusted Publishing (`environment: pypi`), and creates the GitHub Release with all 36 artifacts attached.
   - **`.github/workflows/docs.yml` (`Docs`)**: runs independently under **Actions → Docs** to build and deploy the bilingual MkDocs Material site to GitHub Pages.

---

## 4. Configuring GitHub Pages (`https://liugaoyong.github.io/pykmclib/`)

The repository separates CI, release packaging, and documentation deployment into three focused workflows:

- **`.github/workflows/ci.yml` (`CI`)**: runs Ruff, Pyright, Docs strict check, upstream checks, MPI tests, and multi-OS build/test (`ubuntu-latest` CPython 3.10–3.14; `ubuntu-24.04-arm`, `macos-15`, and `windows-latest` CPython 3.10, 3.12, 3.14) on code changes (skipping pure docs/Markdown edits).
- **`.github/workflows/wheels.yml` (`Wheels & Release`)**: runs on `v*` tag pushes, manual `workflow_dispatch`, and PRs touching C++/build files—never wasting `cibuildwheel` runners on routine `main` pushes.
- **`.github/workflows/docs.yml` (`Docs`)**: runs `mkdocs build --strict` on docs/API PRs (build only), and automatically builds and deploys the bilingual site (`/` for English, `/zh/` for Simplified Chinese) to `github-pages` (`actions/configure-pages@v6`, `actions/upload-pages-artifact@v5`, `actions/deploy-pages@v5`) on every `main` push touching `docs/**`, `mkdocs.yml`, or `src/pykmclib/**/*.py`, on every `v*` tag push, on manual GitHub Releases, and on `workflow_dispatch`.

### One-Time Repository Settings on GitHub

Complete these 3 steps once in the GitHub Web UI of **`LiuGaoyong/pykmclib`**:

#### Step 1: Set Pages Source to GitHub Actions

1. Open **Settings → Pages**.
2. Under **Build and deployment → Source**, choose **GitHub Actions** (do **not** choose "Deploy from a branch").

#### Step 2: Allow `v*` Tags on the `github-pages` Environment (Critical!)

By default, GitHub restricts the `github-pages` environment so only the `main` branch may deploy. Without allowing version tags, release-triggered deployments from `v*` tags fail with an environment protection error.

1. Open **Settings → Environments → `github-pages`**.
2. Under **Deployment branches and tags**, select **Selected branches and tags**.
3. Ensure **`main`** (branch) is listed (for manual `workflow_dispatch` runs), and click **Add deployment branch or tag rule** → choose **Tag** → enter **`v*`** → save.

#### Step 3: Trigger the Initial Deployment & Verify

1. Push your changes to `main`.
2. Open **Actions → Docs → Run workflow** (on branch `main`) to publish immediately without waiting for the next tag.
3. Once the `deploy` job finishes (~1 min), open:
   - English home: <https://liugaoyong.github.io/pykmclib/>
   - Chinese home: <https://liugaoyong.github.io/pykmclib/zh/>
4. Verify the top-right language switcher toggles smoothly between **English** and **简体中文**, search works in both languages, and LaTeX equations + example plots render properly.

From then on, every new tag release (`git tag vX.Y.Z && git push origin main --tags`) or manually published GitHub Release automatically refreshes `https://liugaoyong.github.io/pykmclib/`.
