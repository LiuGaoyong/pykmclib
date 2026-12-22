# 科学案例总览

`pykmclib` 在 `examples/` 目录下内置七个完整可运行的晶格 kMC 科学案例。每个案例都经过解析理论或原始权威文献的定量验证，并同时支持独立 Python 脚本运行与 `pykmclib` 命令行参数扫描。

| 案例 | 物理体系 | 校验依据 | 演示核心能力 |
| :--- | :--- | :--- | :--- |
| [一维示踪扩散](diffusion-1d.md) | 周期性一维链上的单粒子随机游走 | 精确 Palm 分布 MSD：$2ka^2t + a^2$ | 核心对象、`OnTheFlyMSD`、XYZ 轨迹、内置 CLI 模型 |
| [三维空位扩散](diffusion-3d.md) | 萤石型氧化物平板中的氧空位扩散 | 受限（$x$）、关联示踪扩散（$y$，Kehr et al. 1981）、精确 ASEP 漂移（$z$） | 双基点原胞、`"W"` 反射壁填充、分方向 `OnTheFlyMSD` |
| [二维 Ising 自旋模型](ising.md) | $T_c$ 以下铁磁畴粗化 | 精确 Onsager (1944) 与 Yang (1952) 平衡解析值 | Python 自定义速率计算器、速率缓存、内置 C++ 计算器、停留时间加权 |
| [Langmuir 吸脱附](langmuir.md) | 无侧向相互作用表面吸脱附 | 精确 Langmuir 等温线 $\theta = K/(1+K)$ | `TimeAveragedComposition`、分块标准误、纯 YAML CLI 模型 |
| [ZGB CO 氧化相变](zgb.md) | Ziff–Gulari–Barshad 催化氧化 | 动力学相变点 $y_1 = 0.3874$、$y_2 = 0.5256$、通量守恒 $\text{TOF} = y\theta_E$ | 双格点过程、C++ 融合 `TimeAveragedComposition` 与 `EventCounter`、自定义中毒 `KMCBreakerPlugin` |
| [$\text{RuO}_2(110)$ CO 氧化催化](ruo2-co-oxidation.md) | 第一性原理表面催化（22 类 DFT 基元过程） | Reuter & Scheffler (2006) TOF 与子晶格占据 | 双子晶格表面反应、跨越 30 个数量级速率、分块 TOF 误差估计 |
| [CO 诱导 Cu 团聚](co-induced-clustering.md) | Cu(111) 台面上 CO 驱动的原子迁移与团簇粗化 | Xu et al. (*Science* 2023) Table S2 精确四项约化、严格细致平衡、$\text{CO}/\text{atom} \approx 0.33$ | 集团展开速率计算器、两阶段续跑、`TimeLimitBreaker` |

## 运行方式

如需 `--plot` 输出图像，请安装可选 `examples` 依赖：

```bash
pip install "pykmclib[examples]"   # 仓库源码环境：uv sync --extra examples
python examples/langmuir/langmuir.py --plot
```

所有脚本均支持 `--seed`、`--output-dir`、`--plot` 和 `--help`，且均暴露 `build_configuration` 与 `build_interactions` 供配套 CLI YAML 配置复用。
