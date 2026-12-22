# 构建发布与 GitHub Pages 配置教程

本文档涵盖本地开发验证、PyPI / conda-forge 自动发布流水线，以及将本中英双语文档部署到 **<https://liugaoyong.github.io/pykmclib/>** 并随 GitHub Release 自动同步刷新的完整配置教程。

---

## 1. 构建管线总览

```text
pyproject.toml            PEP 517: scikit-build-core + pybind11
      │
      ▼
CMakeLists.txt            add_subdirectory(cxx)
      │
      ├── cxx/CMakeLists.txt
      │     ├─ gen/mpiflag.h           由 cxx/mpiflag.h.in 在构建目录生成
      │     ├─ md5/                    从 c++/externals/zip/md5.tar.gz 解压
      │     ├─ kmc_core                静态库 ← third_party/KMCLib/c++/src/*.cpp + md5
      │     ├─ kmc_custom              静态库 ← third_party/KMCLib/c++/custom/*.cpp
      │     └─ _backend.<soabi>        模块 ← cxx/bindings/*.cpp + pybind11
      │
      └── install() → pykmclib/core/backend/_backend.*（打入 wheel）
```

## 2. 本地开发与完整 CI 等价检查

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

本地实时预览双语文档（支持热重载）：

```bash
uv run mkdocs serve
# 浏览器访问 http://127.0.0.1:8000/（英文）与 http://127.0.0.1:8000/zh/（简体中文）
```

---

## 3. PyPI 与 GitHub Release 发布流程

版本号的唯一真源是 `src/pykmclib/__init__.py` 中的 `__version__`。

1. 更新 `__version__` 与 `CHANGELOG.md`，执行 `uv lock` 刷新锁文件，先提交并推送 `main` 待日常 `CI` 变绿。
2. 打标签并推送发版标签：
   ```bash
   git tag v0.2.0 && git push origin v0.2.0
   ```
3. 推送 `v*` 标签后会清晰触发两条独立工作流：
   - **`.github/workflows/wheels.yml`（`Wheels & Release`）**：先运行 `.github/workflows/ci.yml` 门禁并校验标签与 `__version__` 一致，在原生构建机上为 Linux（`manylinux2014` & `manylinux_2_28`，`x86_64`/`aarch64`）、macOS（`x86_64`/`arm64`）与 Windows（`x86_64`）构建 CPython 3.10–3.14 wheel 及 sdist，通过 Trusted Publishing（`environment: pypi`）发布到 PyPI，并创建 GitHub Release 上传全部 36 个分发文件；
   - **`.github/workflows/docs.yml`（`Docs`）**：在 **Actions → Docs** 中独立构建并部署双语文档至 GitHub Pages。

---

## 4. GitHub Pages 仓库配置教程（`liugaoyong.github.io/pykmclib`）

仓库将日常 CI、发版打包与双语文档部署清晰拆分为 3 个独立工作流：

- **`.github/workflows/ci.yml`（`CI`）**：仅在代码/配置变动时触发（纯文档与 Markdown 修改自动跳过 C++ 编译与测试），运行 Ruff、Pyright、Docs 严格校验、上游校验、MPI 测试与多平台测试矩阵（`ubuntu-latest` 覆盖 CPython 3.10–3.14，`ubuntu-24.04-arm` / `macos-15` / `windows-latest` 覆盖 3.10、3.12、3.14）。
- **`.github/workflows/wheels.yml`（`Wheels & Release`）**：仅在 `v*` 标签推送、手动 `workflow_dispatch` 以及修改 C++/构建文件的 PR 上运行，日常推 `main` 不再重复跑 `cibuildwheel`。
- **`.github/workflows/docs.yml`（`Docs`）**：文档或 API 源码 PR 上仅运行 `mkdocs build --strict` 校验不发布；在 `main` 推送修改 `docs/**`、`mkdocs.yml`、`src/pykmclib/**/*.py` 时，以及每次 `v*` 标签推送、网页发布 Release 或 `workflow_dispatch` 时，自动通过 `actions/configure-pages@v6`、`actions/upload-pages-artifact@v5`、`actions/deploy-pages@v5` 刷新中英双语站点（`/` 为英文，`/zh/` 为简体中文）。

### 在 GitHub 网页端执行一次即可生效的 3 个步骤

打开仓库 **`https://github.com/LiuGaoyong/pykmclib`**，依次完成：

#### 第 1 步：将 Pages 构建源设为 GitHub Actions

1. 进入 **Settings → Pages**。
2. 在 **Build and deployment → Source** 下拉框中选择 **GitHub Actions**（不要选 `Deploy from a branch`）。

#### 第 2 步：在 `github-pages` 环境中放行 `v*` 标签（关键避坑！）

GitHub 默认只允许 `main` 分支向 `github-pages` 环境部署；若不放行标签规则，推 `v*` tag 发版触发 `deploy_docs` 时会因环境保护规则报错被拒。

1. 进入 **Settings → Environments → `github-pages`**。
2. 在 **Deployment branches and tags** 栏选择 **Selected branches and tags**。
3. 保留 **`main`** 分支规则（便于日常手动点 `Run workflow` 刷新），然后点击 **Add deployment branch or tag rule** → 切换类型为 **Tag** → 输入 **`v*`** → 保存。

#### 第 3 步：首次上线与效果验证

1. 将本次改动提交并推送到 `main` 分支。
2. 若想在发新 Release 之前立刻看到线上站点，进入 **Actions → Docs → Run workflow**（分支选 `main`）手动触发一次。
3. 约 1 分钟部署完成后，打开并验证：
   - 英文首页：<https://liugaoyong.github.io/pykmclib/>
   - 中文首页：<https://liugaoyong.github.io/pykmclib/zh/>
4. 检查右上角语言切换（**English ↔ 简体中文**）、中英文站内搜索、LaTeX 物理公式以及 7 个科学案例结果图均正常渲染。

此后每次执行 `git tag vX.Y.Z && git push origin main --tags` 或在 GitHub 网页发布新 Release 时，文档站都会自动同步更新。
