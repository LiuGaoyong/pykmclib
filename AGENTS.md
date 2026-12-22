# AGENTS.md

Guidance for AI coding agents working in this repository.

## Hard rules

1. **Never commit.** Do not run `git commit`, `git push`, `git tag`,
   `git rebase`, `git reset --hard`, or anything that rewrites history.
   Leave every change in the working tree for the maintainer to review and
   commit. Do not bump `__version__` in `src/pykmclib/__init__.py` unless the
   maintainer explicitly requests a version change.
2. **Avoid modifying upstream C++ source code; keep the C++ core as close to
   upstream `leetmaa/KMCLib` as possible（尽量不更改 C++ 源码，C++ 源码跟随上游源仓库尽量一致）.**
   Never edit any file under `third_party/KMCLib/` (it is a frozen git subtree
   of `leetmaa/KMCLib`). All build adaptation (`cxx/CMakeLists.txt`,
   `cxx/mpiflag.h.in`), compatibility shims (`cxx/compat/`), and pybind11
   bindings (`cxx/bindings/`) must live under `cxx/`. Sync upstream only via
   `git subtree pull`.
3. **Keep `src/pykmclib/_core/` strictly aligned with the upstream Python front
   end.** Never hand-edit any module inside `src/pykmclib/_core/` (apart from
   its package docstring marker `__init__.py`). Every module there is
   mechanically mirrored from `third_party/KMCLib/python/src/KMCLib/` by
   `scripts/gen_python_layer.py` (rewriting only imports: `KMCLib.Backend` ->
   `pykmclib.core.backend`, all other `KMCLib.*` -> `pykmclib._core.*`),
   verified in CI by `scripts/gen_python_layer.py --check`, and excluded from
   both `ruff` and `pyright`.
4. **Implement custom `pykmclib` features as typed subclasses of
   `src/pykmclib/_core/`.** Every simulation, analysis, and plugin class in
   `src/pykmclib/{core,analysis,plugins}/` must subclass its corresponding class
   in `src/pykmclib/_core/` so Liskov compatibility with upstream KMCLib holds
   everywhere (`Error` is re-exported as the exact same exception class so
   `except pykmclib.Error:` catches errors raised by both layers). Never use
   double-underscore `self.__*` attributes in subclasses—use single-underscore
   `self._*` to avoid colliding with name-mangled attributes in same-named
   `_core/` base classes. Keep `src/pykmclib/core/__init__.py` lazily exported
   (PEP 562 `__getattr__`) so `_core -> core.backend` never triggers circular
   imports.
5. **Reply in Chinese by default.** Write conversation, analysis, summaries
   and reports in Simplified Chinese unless the maintainer asks otherwise.
   Keep code, identifiers, commands, paths, logs and error messages in their
   original form. Code comments and docstrings stay in English.
6. **Use `uv` for environments.** Create and use the virtual environment with
   `uv` only:

   ```bash
   uv sync --all-groups          # create / update .venv and compile _backend
   uv run pytest -q              # run anything inside the env
   ```

   Whenever `pyproject.toml` changes (including dependencies), refresh
   `uv.lock` (`uv lock`) in the same change. Whenever `cxx/bindings/` changes,
   rebuild the extension (`uv sync --all-groups --reinstall-package pykmclib`)
   and regenerate `src/pykmclib/core/backend/_backend.pyi`
   (`uv run python scripts/gen_stubs.py`).

## Checks (identical to CI)

Run all of these before reporting work as done:

```bash
uv run ruff check .
uv run ruff format --check .
uv run pyright
uv run pytest -q
uv run python scripts/run_upstream_tests.py --units
uv run python scripts/gen_python_layer.py --check
uv run python scripts/gen_stubs.py --check
NO_MKDOCS_2_WARNING=1 uv run mkdocs build --strict
git status --porcelain third_party/KMCLib
git log --first-parent --no-merges --oneline -- third_party/KMCLib
```

Both `git` commands above must produce empty output. Upstream end-to-end
functional tests (~3 min) and performance benchmarks also verify correctness:

```bash
uv run python scripts/run_upstream_tests.py --functests
uv run python benchmarks/bench_kmc.py
```

## Repository layout

```text
CMakeLists.txt             PEP 517 scikit-build-core entry point
mkdocs.yml                 Bilingual (EN/ZH) MkDocs Material documentation config
cxx/                       Build adaptation, compat shims and pybind11 bindings
  bindings/                One translation unit per bound C++ class + C++ fast paths
  compat/                  Linux manylinux_2_28 random_device entropy shim
third_party/KMCLib/        Frozen git subtree of upstream leetmaa/KMCLib (NEVER edit)
src/pykmclib/              Python package (the only thing shipped in wheels)
  _core/                   Mechanically synced mirror of upstream KMCLib Python
                           (excluded from ruff and pyright; NEVER hand-edit)
  core/                    Simulation kernel subclasses (lazy __getattr__ exports)
    backend/               Compiled _backend extension, SWIG façades, Custom, _backend.pyi
  analysis/                On-the-fly & post-run analysis plugins
  plugins/                 Custom rate calculators and loop breakers
  io/                      KMCLib-style Python script loaders
  cli/                     Multi-format CLI (config.py, app.py, __main__.py, conf/)
examples/                  Seven runnable scientific kMC examples with READMEs and configs
benchmarks/                Performance benchmarks and _core bit-for-bit equivalence checks
tests/                     pytest suite
scripts/                   gen_python_layer.py, gen_stubs.py, run_upstream_tests.py, upstream_info.py
docs/                      Bilingual (en/ & zh/) MkDocs documentation + assets/
```

## Conventions

- Python >= 3.10 (CI builds and tests CPython 3.10–3.14; `.python-version` and
  `pyright` target 3.12). Follow the Ruff configuration in `pyproject.toml`
  (line length 80).
- **License compliance**: Upstream `leetmaa/KMCLib` is licensed strictly under
  **GNU General Public License version 3 (`GPL-3.0-only`)**. As a derivative
  work, `pykmclib` must remain `GPL-3.0-only`; never change the SPDX identifier
  to `GPL-3.0-or-later` or another license, and keep `LICENSE` and
  `third_party/KMCLib/LICENSE.txt` in `license-files`.
- Every third-party module imported at runtime by `src/pykmclib` must be listed
  in `[project].dependencies` (or an optional extra such as `examples` / `docs`).
  Do not rely on transitive installs.
- `src/pykmclib/_core/` and `src/pykmclib/core/backend/_backend.pyi` are
  generated artifacts excluded from Ruff (`_core/` is also excluded from
  Pyright). Do not edit either by hand; regenerate them with
  `scripts/gen_python_layer.py` and `scripts/gen_stubs.py`.
- Validate user input in `src/pykmclib/{core,analysis,plugins,io,cli}/` with
  explicit exceptions (`Error`, `ValueError`, `TypeError`), not `assert`.
- Every bug fix comes with a regression test. Every scientific change in
  `examples/` must be verified numerically against theory or primary literature
  (and plots/README tables/bilingual docs refreshed together).
- Keep `README.md`, `CHANGELOG.md`, and bilingual `docs/{en,zh}/` in sync with
  public API, CLI, and license changes. Whenever updating `CHANGELOG.md`, check
  the published releases on PyPI (`https://pypi.org/pypi/pykmclib/json`) so
  released version headings, release dates (`YYYY-MM-DD`), and PyPI links
  (`https://pypi.org/project/pykmclib/<version>/`) match actual PyPI releases,
  while pending work stays under the planned next version / `Unreleased`
  heading.
