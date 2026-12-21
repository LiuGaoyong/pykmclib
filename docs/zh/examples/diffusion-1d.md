# 一维示踪扩散

改编自 KMCLib 手册第一个示例：在间距 $a = 5.2\text{ \AA}$ 的 10 格点周期性一维链上，单个 `"B"` 粒子在 `"A"` 背景中以双向等速率 $k = 1.5$ 做无偏连续时间随机游走，在线统计均方位移（MSD）。

## 解析理论

对于在事件发生时刻采样（Palm 分布）的一维无偏连续时间随机游走，均方位移随时间滞后 $t$ 严格呈线性关系：

$$\text{MSD}(t) = 2 k a^2 t + a^2, \qquad D = k a^2 = 40.56\text{ \AA}^2/\text{time}$$

常数截距 $+a^2$ 源于采样时刻总落在跃迁瞬间：两事件之间除时间区间 $t$ 内的 $2kt$ 次泊松跃迁外，必然包含终止该区间的一次跃迁。

## 定量校验结果

默认种子 `2014`、$10^6$ 步（`analysis_interval=1`）：

| 物理量 | 精确理论值 | kMC 模拟值 |
| :--- | ---: | ---: |
| 斜率（$\text{\AA}^2/\text{time}$） | 81.12 | 80.41 |
| 截距（$\text{\AA}^2$） | 27.04 | 27.40 |
| 扩散系数 $D$（$\text{\AA}^2/\text{time}$） | 40.56 | 40.20 |

![一维扩散 MSD 模拟结果与理论直线对比](../assets/figures/diffusion_1d.png)

!!! note "拟合精度要点"
    1. 使用 `OnTheFlyMSD` 时必须设置 `analysis_interval=1`，隔步采样会扭曲短时间滞后区间。
    2. 由于 `OnTheFlyMSD` 估算的误差与实测值成正比，直接按实测误差加权会偏向下波动数据点；示例脚本按精确模型比例 $t + 1/(2k)$ 构造最小二乘权重以消除该偏差。

## 运行命令

```bash
# 独立脚本运行（约 5 秒）
python examples/diffusion_1d/diffusion_1d.py --plot

# 使用内置 Hydra 配置运行
pykmclib model=diffusion1d control.number_of_steps=200000 control.seed=2014
```

## 参考文献

- M. Leetmaa and N. V. Skorodumova, *Comput. Phys. Commun.* **185**, 2340 (2014). DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- M. Leetmaa and N. V. Skorodumova, *Comput. Phys. Commun.* **191**, 119 (2015). DOI: [10.1016/j.cpc.2015.02.006](https://doi.org/10.1016/j.cpc.2015.02.006)
