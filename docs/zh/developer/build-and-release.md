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

1. 更新 `__version__` 与 `CHANGELOG.md`，执行 `uv lock` 刷新锁文件。
2. 打标签并推送：
   ```bash
   git tag v0.1.0 && git push origin main --tags
   ```
3. 推送 `v*` 标签后会自动触发 `.github/workflows/wheels.yml`：
   - 先运行完整的 `.github/workflows/ci.yml` 质量门禁并校验标签与 `__version__` 一致；
   - 在原生构建机上为 Linux（`manylinux2014` 与 `manylinux_2_28`，`x86_64`/`aarch64`）、macOS（`x86_64`/`arm64`）与 Windows（`x86_64`）构建 CPython 3.10–3.14 wheel 及自包含 sdist；
   - 通过 Trusted Publishing（`environment: pypi`）自动发布到 PyPI；
   - 自动创建 GitHub Release 并上传所有 wheel 与 sdist（`github_release`）；
   - `github_release` 成功后自动串联调用 `.github/workflows/docs.yml`（`deploy_docs`），**随 Release 同步刷新 GitHub Pages 文档**。

---

## 4. GitHub Pages 仓库配置教程（`liugaoyong.github.io/pykmclib`）

仓库已内置完整的自动化文档 CI：

- **`.github/workflows/ci.yml`（`docs` 任务）**：每次 PR 和 `main` 推送时执行 `mkdocs build --strict` 校验断链与语法，不发布站点。
- **`.github/workflows/docs.yml`**：构建中英双语 MkDocs Material 静态站点（根路径 `/` 为英文，`/zh/` 为简体中文），使用官方 `actions/configure-pages@v5`、`actions/upload-pages-artifact@v3` 与 `actions/deploy-pages@v4` 发布至 `github-pages`。
- **`.github/workflows/wheels.yml`（`deploy_docs` 任务）**：在 `github_release` 后通过 `workflow_call` 直接调用 `docs.yml`（解决 GitHub Actions 使用 `GITHUB_TOKEN` 创建 Release 时不触发其他工作流 `on: release` 事件的限制）；同时 `docs.yml` 也保留了 `on: release: [published]`（网页手动发版触发）与 `workflow_dispatch`（随时手动触发）。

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
