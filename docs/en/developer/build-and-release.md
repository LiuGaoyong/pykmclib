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

1. Update `__version__` and `CHANGELOG.md`, then refresh `uv.lock` (`uv lock`).
2. Tag and push:
   ```bash
   git tag v0.1.0 && git push origin main --tags
   ```
3. Pushing a `v*` tag triggers `.github/workflows/wheels.yml`:
   - Gates on the full `.github/workflows/ci.yml` suite and verifies the tag matches `__version__`.
   - Builds CPython 3.10–3.14 wheels across Linux (`manylinux2014` & `manylinux_2_28`, `x86_64` & `aarch64`), macOS (`x86_64` & `arm64`), and Windows (`x86_64`), plus the self-contained sdist.
   - Publishes to PyPI via Trusted Publishing (`environment: pypi`).
   - Creates the GitHub Release and attaches all wheels + sdist (`github_release`).
   - Automatically invokes `.github/workflows/docs.yml` (`deploy_docs`) right after `github_release` succeeds so **GitHub Pages updates in lockstep with the Release**.

---

## 4. Configuring GitHub Pages (`https://liugaoyong.github.io/pykmclib/`)

The repository already ships the complete CI automation:

- **`.github/workflows/ci.yml`** (`docs` job): runs `mkdocs build --strict` on every push to `main` and every pull request to catch broken links or syntax issues before release.
- **`.github/workflows/docs.yml`**: builds the bilingual MkDocs Material site (`/` for English, `/zh/` for Simplified Chinese) and deploys to `github-pages` via `actions/configure-pages@v5`, `actions/upload-pages-artifact@v3`, and `actions/deploy-pages@v4`.
- **`.github/workflows/wheels.yml`** (`deploy_docs` job): calls `docs.yml` via `workflow_call` immediately after `github_release` succeeds — working around the GitHub Actions rule that releases created with `GITHUB_TOKEN` do not trigger standalone `on: release` workflows — while `docs.yml` also keeps `on: release: [published]` (for manual releases) and `workflow_dispatch` (for ad-hoc refreshes).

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
