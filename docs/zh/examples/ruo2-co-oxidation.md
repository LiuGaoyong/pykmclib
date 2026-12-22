# $\text{RuO}_2(110)$ 表面 CO 氧化催化

复现经典第一性原理多相催化 kMC 标杆工作：K. Reuter and M. Scheffler, *Phys. Rev. B* **73**, 045433 (2006)。

## 表面结构与 DFT 动力学参数

矩形表面原胞（$6.43\text{ \AA} \times 3.12\text{ \AA}$）包含两类交替排列的吸附位：

- **基点 0（`"br"`）**：桥位（bridge）。
- **基点 1（`"cus"`）**：配位不饱和位（coordinatively unsaturated site）。

全部 22 类基元过程（36 条方向化 `KMCProcess`）速率跨越近 **30 个数量级**（$8 \times 10^{-21}\text{ s}^{-1}$ 至 $1.4 \times 10^9\text{ s}^{-1}$），直接由论文 Table III DFT 结合能与势垒经统计力学导出：

- **吸附**：气体碰撞速率 $k_{\text{ads}} = p A_{\text{st}} / \sqrt{2\pi m k_B T}$（$A_{\text{st}} = 0.5 A_{\text{uc}}$）。
- **脱附**：严格细致平衡 $k_{\text{des}} = k_{\text{ads}} \exp\!\big((E_b - \mu_{\text{gas}})/k_B T\big)$。
- **扩散与反应**：谐振过渡态理论 $f\,(k_B T / h)\exp(-\Delta E / k_B T)$（跃迁 $f = 1$，$\text{CO}_2$ 反应 $f^{\text{des,TST}} = 0.5$）。

## 定量校验结果

$T = 600\text{ K}$、$p(\text{O}_2) = 1\text{ atm}$、$10 \times 10$ 原胞（200 格点），弛豫 250,000 步 + 采样 250,000 步（按 10 等步块估计 TOF 标准误）：

| 最优活性条件（$600\text{ K}, 1\text{ atm O}_2, 7\text{ atm CO}$） | `pykmclib` | Reuter & Scheffler (2006) |
| :--- | ---: | ---: |
| 转换频率 TOF（$\text{site}^{-1}\text{s}^{-1}$） | $(2.08 \pm 0.06) \times 10^4$ | $2.2 \times 10^4$ |
| 桥位占据（$\text{O} / \text{CO}$） | $0.97 / 0.03$ | $0.94 / 0.06$ |
| CUS 位占据（$\text{O} / \text{CO}$） | $0.23 / 0.76$ | $0.26 / 0.73$ |
| $\text{CO}_{\text{cus}} + \text{O}_{\text{cus}}$ 路径占比 | 0.90 | 0.86 |
| $\text{CO}_{\text{br}} + \text{O}_{\text{cus}}$ 路径占比 | 0.08 | 0.13 |

![RuO2(110) TOF 与子晶格覆盖度随 CO 分压变化](../assets/figures/ruo2_co_oxidation.png)

!!! note "比值估计分块误差的重要性"
    在活性跃变边界（$p(\text{CO}) = 4\text{ atm}$）附近，表面覆盖度涨落引发强关联反应爆发，使 10 个等步分块对应的物理时长 $\Delta t_b$ 跨越超过 20 倍。采用比值估计量 $\sum N_b / (S \sum \Delta t_b)$ 的精确 delta 方法标准误得到无偏不确定度（$\pm 2.5 \times 10^2$），既避免了独立泊松计数的严重低估（$\pm 29$），也消除了对不等时长分块速率直接求无权方差的畸变（$\pm 8.3 \times 10^2$）。

## 运行命令

```bash
# 扫描 p(CO) 分压（约 1 分钟）
python examples/ruo2_co_oxidation/ruo2_co_oxidation.py --plot

# 单点长时模拟
python examples/ruo2_co_oxidation/ruo2_co_oxidation.py --p-co 7 --steps 1000000

# CLI 分压扫描
cd examples/ruo2_co_oxidation
pykmclib -m --config-dir conf model=ruo2_co_oxidation model.interactions.p_co=2,7,15
```

## 参考文献

- K. Reuter and M. Scheffler, *Phys. Rev. B* **73**, 045433 (2006). DOI: [10.1103/PhysRevB.73.045433](https://doi.org/10.1103/PhysRevB.73.045433)
- M. Andersen, C. Panosetti, and K. Reuter, *Front. Chem.* **7**, 202 (2019). DOI: [10.3389/fchem.2019.00202](https://doi.org/10.3389/fchem.2019.00202)
