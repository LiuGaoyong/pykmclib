# Langmuir 吸脱附

具有严格解析等温线的最简表面动力学基准：无侧向相互作用的分子在 $20 \times 20$ 周期性方格点阵上吸附（`E -> A`，速率 $k_{\text{ads}}$）与脱附（`A -> E`，速率 $k_{\text{des}}$）。

## 解析等温线

$$\theta_{\text{eq}} = \frac{K}{1 + K}, \qquad K = \frac{k_{\text{ads}}}{k_{\text{des}}}$$

## 定量校验结果

$20 \times 20$ 格点，每个 $K$ 运行 $10^5$ 步，采用精确停留时间加权分块平均（`TimeAveragedCoverage` / `pykmclib.TimeAveragedComposition`）：

| $K$ | kMC 覆盖度 | 精确 Langmuir 值 | 偏差 |
| ---: | :---: | ---: | ---: |
| 0.10 | $0.0911 \pm 0.0005$ | 0.0909 | $+0.0002$ |
| 0.25 | $0.1989 \pm 0.0009$ | 0.2000 | $-0.0011$ |
| 0.50 | $0.3334 \pm 0.0013$ | 0.3333 | $+0.0001$ |
| 1.00 | $0.5015 \pm 0.0014$ | 0.5000 | $+0.0015$ |
| 2.00 | $0.6691 \pm 0.0013$ | 0.6667 | $+0.0024$ |
| 4.00 | $0.7996 \pm 0.0009$ | 0.8000 | $-0.0004$ |
| 10.0 | $0.9099 \pm 0.0005$ | 0.9091 | $+0.0009$ |

![Langmuir 覆盖度模拟结果与精确等温线](../assets/figures/langmuir.png)

!!! tip "时间加权 vs 按步平均"
    在 $K = 0.1$ 或 $10$ 处，总逃逸速率随覆盖度显著变化。按步平均的 `Composition` 会产生约 $\pm 0.001$（两倍于统计标准误）的系统偏移；`TimeAveragedComposition` 则完全消除了该偏差。

## 运行命令

```bash
# 独立脚本运行（约 5 秒）
python examples/langmuir/langmuir.py --plot

# 纯 YAML 配置 Hydra 批量扫描（任意目录均可执行）
pykmclib -m --config-dir examples/langmuir/conf model=langmuir adsorption_rate=0.1,1.0,10.0
```

## 参考文献

- I. Langmuir, *J. Am. Chem. Soc.* **40**, 1361 (1918). DOI: [10.1021/ja02242a004](https://doi.org/10.1021/ja02242a004)
