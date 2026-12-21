# Cu(111) 表面 CO 诱导 Cu 团聚

基于 L. Xu et al., *Science* **380**, 70 (2023) 的单子晶格精确约化集团展开 kMC 模型：气相 CO 将 Cu 台阶扭折原子拉出至 Cu(111) 台面，这些迁移原子扩散并粗化为 20–50 原子的裸核、边缘 CO 修饰团簇。

## Table S2 精确四项约化

在三角 Cu(111) fcc 空心格点（`"E"`、`"Cu"`、`"CuCO"`）上，直接从 Xu et al. (2023) 补充材料 Table S2 / Fig. S6A 的四个在位与最近邻集团项严格导出等效对相互作用哈密顿量：

| Table S2 集团编号 | 构型 | ECI (eV) | 等效对作用项 | 数值 (eV) |
| :--- | :--- | ---: | :--- | ---: |
| Fig. 5 | $\text{Cu}-\text{Cu}$ 最近邻对 | $-0.22$ | $\varepsilon_{\text{Cu}-\text{Cu}}$ | $-0.22$ |
| Fig. 6 | $\text{CuCO}$ 在位项 | $-1.93$ | 孤立 Cu 吸附原子 CO 结合能（$-1.93 + 6 \times 0.17$） | $-0.91$ |
| Fig. 19 | $\text{CuCO}-\text{CuCO}$ 最近邻对 | $+0.30$ | $\varepsilon_{\text{CuCO}-\text{CuCO}} = -2\text{Fig.21} + \text{Fig.19}$ | $-0.04$ |
| Fig. 21 | $\text{CuCO}$ 邻接空心近邻 | $+0.17$ | $\varepsilon_{\text{Cu}-\text{CuCO}} = -\text{Fig.21}$ | $-0.17$ |

所有等效对作用项均满足非正性（$\le 0$），脱附断键能 $E_{\text{kept}} - E_{\text{bind}}(\text{init})$ 无条件非负，从而保证**所有跃迁与 CO 吸脱附过程在机器精度下严格满足细致平衡**（已由 `tests/test_examples.py` 自动验证）。

## 定量校验结果

$30 \times 30$ 台面、$T = 298\text{ K}$、$p(\text{CO}) = 0.3\text{ Torr}$，两阶段续跑（第一阶段喷射至 $0.25\text{ ML}$，第二阶段关闭喷射弛豫）：

| 喷射势垒 (eV) | 耗时 | 模型时间 | 团簇数 | 最大团簇 | $\text{CO}/\text{atom}$ | 内部 CO 覆盖 | 边缘 CO 覆盖 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **0.20**（STM 默认） | 0.5 s | 57 µs | 6 | 50 | **0.33** | **0.02** | **0.42** |
| 0.25 | 1.2 s | 0.44 ms | 2 | 154 | 0.28 | 0.01 | 0.40 |
| 0.30 | 3.5 s | 2.8 ms | 1 | 225 | 0.24 | 0.05 | 0.42 |
| 0.35（DFT） | 9.2 s | 16.6 ms | 1 | 225 | 0.15 | 0.04 | 0.42 |

在默认 `0.20 eV` 势垒下，最终 6 个团簇尺寸为 `50, 46, 41, 37, 26, 25`，全部落在论文 20–50 原子区间内；$\text{CO}/\text{atom} = 0.33$ 与 Fig. S15（`0.33`）一致，且呈现清晰的“裸核（`0.02`）+ CO 修饰边缘（`0.42`）”特征。

![0.20 eV 势垒下 CO 诱导 Cu 团聚演化](../assets/figures/co_induced_clustering.png)

![0.30 eV 势垒下 CO 诱导 Cu 团聚演化](../assets/figures/co_induced_clustering_0.30eV.png)

## 运行命令

```bash
# 默认 STM 拟合势垒（0.20 eV，约 0.5 秒）
python examples/co_induced_clustering/co_induced_clustering.py --plot

# 较高势垒（0.30 eV）
python examples/co_induced_clustering/co_induced_clustering.py --ejection-barrier 0.30 --plot

# Hydra CLI 势垒扫描
cd examples/co_induced_clustering
pykmclib -m --config-dir conf model=co_induced_clustering model.rate_calculator.ejection_barrier=0.20,0.30,0.35
```

## 参考文献

- L. Xu, K. G. Papanikolaou, B. A. J. Lechner, L. Je, G. A. Somorjai, M. Salmeron, and M. Mavrikakis, *Science* **380**, 70 (2023). DOI: [10.1126/science.add0089](https://doi.org/10.1126/science.add0089)
