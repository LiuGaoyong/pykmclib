# 二维 Ising 自旋模型

源自引入无拒绝（“n-fold way”，Bortz–Kalos–Lebowitz 1975）动力学蒙特卡洛算法的经典二维 Ising 模型，展示自定义 Python 速率计算器（`KMCRateCalculatorPlugin`）、速率缓存、内置 C++ 计算器以及停留时间加权平衡统计。

## 模型与精确临界行为

周期性方格点阵上每个格点携带自旋 `"U"`（$s_i = +1$）或 `"D"`（$s_i = -1$），最近邻铁磁哈密顿量及 Onsager 临界温度为：

$$H = -\frac{J}{2} \sum_{\langle i,j \rangle} s_i s_j, \qquad \frac{k_B T_c}{J} = \frac{1}{\ln(1 + \sqrt{2})} \approx 1.1346$$

翻转单个自旋引起的能量变化为 $\Delta E = J\,(n_{\text{同向}} - n_{\text{反向}})$，采用 Metropolis 翻转速率：

$$r = \min\!\left(1,\, \exp\!\left(-\frac{\Delta E}{k_B T}\right)\right)$$

## 定量校验结果

$40 \times 40$ 晶格，$k_B T / J = 1.0 < k_B T_c / J$，$10^6$ 步，种子 `2014`：

| 物理量 | 初始态 | 稳态（停留时间加权） | 无限大晶格精确解（Onsager / Yang） |
| :--- | ---: | ---: | ---: |
| 磁化强度 $|M|$ | 0.000 | **0.915** | 0.911 |
| 同向近邻自旋对比例 | 0.512 | **0.938** | 0.936 |

![Ising 自旋演化快照与序参量随时间变化](../assets/figures/ising.png)

### 关键要点

- **停留时间加权**：少数自旋翻转速率远高于体相自旋，导致高能激发态寿命极短。`SpinOrder` 在 `analysis_interval=1` 下按单步精确停留时间 $\Delta t$ 加权，消除了按步平均造成的低估偏差。
- **Python 与 C++ 计算器等价**：开启 `cacheRates() -> True` 后，每种 5 格点局域环境仅回调 Python 一次，与内置 `"IsingTestCalculator"` 在相同种子下产生完全一致的轨迹且速度几乎相同。

## 运行命令

```bash
# Python 自定义速率计算器（约 12 秒）
python examples/ising/ising.py --plot

# 内置 C++ 计算器
python examples/ising/ising.py --calculator cpp

# Hydra CLI 温度扫描
cd examples/ising
pykmclib -m --config-dir conf model=ising model.rate_calculator.kbt_over_j=0.9,1.0,1.1,1.3
```

## 参考文献

- A. B. Bortz, M. H. Kalos, and J. L. Lebowitz, *J. Comput. Phys.* **17**, 10 (1975). DOI: [10.1016/0021-9991(75)90060-1](https://doi.org/10.1016/0021-9991(75)90060-1)
- L. Onsager, *Phys. Rev.* **65**, 117 (1944). DOI: [10.1103/PhysRev.65.117](https://doi.org/10.1103/PhysRev.65.117)
- C. N. Yang, *Phys. Rev.* **85**, 808 (1952). DOI: [10.1103/PhysRev.85.808](https://doi.org/10.1103/PhysRev.85.808)
