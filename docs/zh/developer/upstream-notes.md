# 上游 KMCLib 快照与同步说明

`third_party/KMCLib/` 是上游仓库 [leetmaa/KMCLib](https://github.com/leetmaa/KMCLib) 的 **只读 `git subtree` 快照**。随时可通过以下命令查询当前锁定的上游提交：

```bash
uv run python scripts/upstream_info.py
```

当前锁定提交：`747ff805fd32308fd4b5e8d893bf58ad8670a814`（2020-12-29，上游共 458 个提交，约 3.5 MB）。

## 1. 为何采用 Git Subtree 而非 Submodule

| 维度 | Submodule | **Subtree（本仓库方案）** |
| :--- | :--- | :--- |
| 自包含源码包 sdist（PyPI / conda-forge） | ❌ scikit-build-core 不会执行 `git submodule update` | ✅ 完整 C++ 源码直接打入 sdist |
| 构建适配（`mpiflag.h`、MD5、去 `-Werror`） | ❌ 容易弄脏子模块工作区 | ✅ 所有构建适配统一隔离在 `cxx/` |
| 追溯上游提交 SHA | ✅ gitlink | ✅ 每次同步均记录 `git-subtree-split: <sha>` |
| 裸克隆 / ZIP / 离线沙箱 CI | ❌ 需额外初始化子模块 | ✅ 开箱即用 |

## 2. 同步上游更新

```bash
# 拉取上游最新提交（单次同步对应一个 squash 合并提交）
git subtree pull --prefix=third_party/KMCLib https://github.com/leetmaa/KMCLib.git master --squash

# 重新生成 src/pykmclib/_core/ 镜像层
uv run python scripts/gen_python_layer.py
git diff src/pykmclib/_core
```

## 3. 冻结规范

1. **严禁修改 `third_party/KMCLib/` 下的任何文件。** 所有 CMake 构建适配、Linux 兼容垫片与 pybind11 绑定一律放在 `cxx/` 中。
2. **CI 强制校验**：`git log --first-parent --no-merges --oneline -- third_party/KMCLib` 与 `git status --porcelain third_party/KMCLib` 均须输出为空。
3. **机械同步上游 Python 前端（`src/pykmclib/_core/`）**：`scripts/gen_python_layer.py` 原样同步 `third_party/KMCLib/python/src/KMCLib/`，仅机械改写导入路径（`KMCLib.Backend → pykmclib.core.backend`，其余 `KMCLib.* → pykmclib._core.*`），CI 以 `--check` 校验零漂移。所有自定义功能作为 `_core/` 对应类的子类实现于 `core/`、`analysis/`、`plugins/` 与 `io/`。

## 4. MD5 处理说明

上游将 Solar Designer 公有领域 MD5 代码打包在 `c++/externals/zip/md5.tar.gz` 中，`hash.cpp` 通过 `#include "externals/md5.h"` 引用。CMake 在配置期将其解压至构建目录，并显式将 `md5.c` **按 C++ 编译**（因为 `hash.cpp` 未加 `extern "C"`，链接的是 C++ 修饰后的 `MD5_*` 符号）。

## 5. 为何不沿用上游 `CMakeLists.txt`

上游 `c++/CMakeLists.txt` 声明 `cmake_minimum_required(VERSION 2.8)`（CMake ≥ 4 直接报错）、使用已移除的 `cmake_force_cxx_compiler` 模块、全局启用 `-Werror -pedantic`，且会把生成的 `mpiflag.h` 写回源码树（导致只读 sdist / conda 构建失败）。`cxx/CMakeLists.txt` 彻底替换了该流程并保证所有产物均落入构建目录。
