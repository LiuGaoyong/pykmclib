# 许可证与文献引用

## 许可证（`GPL-3.0-only`）

`pykmclib` 严格遵循 **GNU General Public License version 3 only（`GPL-3.0-only`）** 开源许可。

- **与上游一致**：上游 [KMCLib](https://github.com/leetmaa/KMCLib)（Copyright © 2012–2016 Mikael Leetmaa）所有源文件均明确声明为 GNU General Public License version 3（不含“or any later version”条款，即 `GPL-3.0-only`）。作为链接并衍生自 KMCLib C++ 内核的作品，依据 GPLv3 §§5(c) 与 14，`pykmclib` 整体严格保持 `GPL-3.0-only`。
- **修改声明（GPLv3 §5(a)）**：`pykmclib` 中的打包系统、pybind11 绑定与 C++ 快速路径、强类型 Python 子类层、内置插件、命令行工具、科学案例与双语文档由 LiuGaoyong 维护与贡献（Copyright © 2026 LiuGaoyong）。
- **随包分发协议全文**：根目录 `LICENSE` 与上游 `third_party/KMCLib/LICENSE.txt` 均随每个 sdist 与 wheel 一并打包分发。
- **对应源码获取（GPLv3 §6(d)）**：所有已发布二进制 wheel 的完整对应源码均通过对应版本的 PyPI 源码包（`.tar.gz`）及 GitHub Release 标签发布页 <https://github.com/LiuGaoyong/pykmclib/releases> 提供。

### 第三方组件许可清单

| 组件 | 位置 / 用途 | 许可证 | 是否打入 sdist / wheel |
| :--- | :--- | :--- | :--- |
| KMCLib（Mikael Leetmaa） | `third_party/KMCLib/` 与 `src/pykmclib/_core/` | `GPL-3.0-only` | sdist 含 C++ 源码（wheel 含编译扩展）；两者均含 `_core/` |
| Solar Designer MD5 | `third_party/KMCLib/c++/externals/zip/md5.tar.gz` | Public Domain（宽松兜底许可） | sdist 包含；wheel 编入 `_backend` |
| pybind11 | 编译期 C++ 绑定头文件 | `BSD-3-Clause` | 仅编译期依赖 |
| CppUnit 1.12.1 | `third_party/KMCLib/c++/externals/zip/cppunit-1.12.1.tar.gz` | `LGPL-2.1` | 仅存于 Git 快照，不进入 sdist 与 wheel |
| NumPy / PyYAML / tomli | 运行期 Python 依赖（`numpy`、`pyyaml`，以及 Python 3.10 下的 `tomli`） | `BSD-3-Clause` / `MIT` | 作为独立依赖安装 |

## 文献引用

在科研论文中使用 `pykmclib` 时，请引用 KMCLib 原始文献：

```bibtex
@article{Leetmaa2014KMCLib,
  author  = {Leetmaa, Mikael and Skorodumova, Natalia V.},
  title   = {KMCLib: A general framework for lattice kinetic Monte Carlo (KMC) simulations},
  journal = {Computer Physics Communications},
  volume  = {185},
  number  = {9},
  pages   = {2340--2349},
  year    = {2014},
  doi     = {10.1016/j.cpc.2014.04.017}
}

@article{Leetmaa2015KMCLib11,
  author  = {Leetmaa, Mikael and Skorodumova, Natalia V.},
  title   = {KMCLib 1.1: Extended random number support and technical updates},
  journal = {Computer Physics Communications},
  volume  = {191},
  pages   = {119--124},
  year    = {2015},
  doi     = {10.1016/j.cpc.2015.06.016}
}
```

若使用了 `OnTheFlyMSD` 在线均方位移算法，建议同时引用：

```bibtex
@article{Leetmaa2015MSD,
  author  = {Leetmaa, Mikael and Skorodumova, Natalia V.},
  title   = {Mean square displacements with error estimates from non-equidistant time-step kinetic Monte Carlo simulations},
  journal = {Computer Physics Communications},
  volume  = {191},
  pages   = {119--124},
  year    = {2015},
  doi     = {10.1016/j.cpc.2015.02.006}
}
```
