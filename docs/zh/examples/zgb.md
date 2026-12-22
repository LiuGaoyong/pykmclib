# ZGB CO 氧化动力学相变

Ziff–Gulari–Barshad（ZGB）不可逆 CO 催化氧化晶格模型是非平衡统计物理的经典基准，随气相 CO 摩尔分数 $y \in (0, 1)$ 变化呈现出两个动力学相变。

## 基元过程

在 $40 \times 40$ 周期性方格点阵（物种 `"E"`、`"CO"`、`"O"`）上包含三类过程：

1. **CO 吸附**：$\text{E} \to \text{CO}$，速率 $y$。
2. **$\text{O}_2$ 解离吸附**：$\text{E} + \text{E} \to \text{O} + \text{O}$，每对无向最近邻空位（`[1, 0, 0]`、`[0, 1, 0]`）速率 $(1 - y)/2$。
3. **快速 $\text{CO}_2$ 生成**：$\text{CO} + \text{O} \to \text{E} + \text{E}$，沿四个方向速率均为 $k_{\text{rxn}} = 1000$。

## 相图与校验结果

$40 \times 40$ 晶格，每个 $y$ 弛豫 $10^5$ 步后采样 $10^5$ 步，使用 C++ 融合的 `TimeAveragedComposition` 与 `EventCounter`（配合自定义 `Poisoned` 终止器在表面完全中毒时优雅停机）：

| $y$ | $\theta_{\text{CO}}$ | $\theta_{\text{O}}$ | $\text{CO}_2$ 产率 | 状态区间 |
| ---: | ---: | ---: | ---: | :--- |
| 0.30–0.37 | 0.0000 | 1.0000 | 0.0000 | 氧中毒 |
| 0.39 | 0.0003 | 0.9510 | 0.0190 | 活性相（临近 $y_1 = 0.3874$；$y\theta_E = 0.0190$） |
| 0.44 | 0.0037 | 0.7616 | 0.1030 | 活性相 |
| 0.50 | 0.0186 | 0.5779 | 0.2016 | 活性相（通量自洽校验：$y\theta_E = 0.2018$） |
| 0.52 | 0.0547 | 0.4641 | 0.2499 | 活性相（临近 $y_2 = 0.5256$ 峰值） |
| 0.54–0.60 | 1.0000 | 0.0000 | 0.0000 | CO 中毒 |

![ZGB 表面覆盖度与 CO2 产率随 y 变化相图](../assets/figures/zgb.png)

!!! tip "刚性 ZGB 中的停留时间加权"
    由于反应速率 $k_{\text{rxn}} = 1000 \gg 1$，紧邻氧原子的瞬态 CO 寿命极短；按步平均的 `Composition` 会过度计入这些反应前瞬态，在 $y = 0.39$ 处将 $\theta_{\text{CO}}$ 高估约 75%（`0.0005` vs 精确值 `0.0003`）。改用 `TimeAveragedComposition` 可完全消除该偏差并精确恢复稳态通量守恒 $\text{TOF} = y\,\theta_E$。

文献无限大晶格临界点位于 $y_1 = 0.3874$（连续相变，Voigt & Ziff 1997）与 $y_2 = 0.5256$（一级相变，Ziff & Brosilow 1992）。

## 运行命令

```bash
# 独立脚本运行（约 30 秒）
python examples/zgb/zgb.py --plot

# CLI 参数扫描
cd examples/zgb
pykmclib -m --config-dir conf model=zgb model.interactions.y=0.35,0.45,0.50,0.55
```

## 参考文献

- R. M. Ziff, E. Gulari, and Y. Barshad, *Phys. Rev. Lett.* **56**, 2553 (1986). DOI: [10.1103/PhysRevLett.56.2553](https://doi.org/10.1103/PhysRevLett.56.2553)
- A. P. J. Jansen, *An Introduction to Kinetic Monte Carlo Simulations of Surface Reactions*, Springer (2012). DOI: [10.1007/978-3-642-29488-4](https://doi.org/10.1007/978-3-642-29488-4)
