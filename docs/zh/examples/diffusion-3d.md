# 三维空位扩散

模拟氧空位在双基点萤石型氧化物平板中的三维迁移（晶格间距 $a = 2.782\text{ \AA}$，空位浓度 $c = 0.40$），在同一模拟中同时展示三个笛卡尔方向截然不同的输运行为。

## 模型设计

原胞包含两个基点：

- **基点 0** `(0, 0, 0)`：可迁移氧子晶格，容纳氧离子 `"O"` 或空位 `"V"`（6 最近邻跃迁）。
- **基点 1** `(0.5, 0.5, 0.5)`：静态金属/掺杂阳离子棋盘格背景（`"M"`、`"D"`、`"E"`）。

| 方向 | 边界条件与跃迁速率 | 输运特征 |
| :--- | :--- | :--- |
| $x$ | 非周期性平板（两侧反射壁） | 受限扩散（MSD 趋于饱和） |
| $y$ | 周期性，双向对称 $k = 1.0$ | 关联示踪自扩散 |
| $z$ | 周期性，非对称 $k_{\text{down}} = 1.1$、$k_{\text{up}} = 0.9$ | 扩散叠加集体 ASEP 漂移 |

### $x = 0$ 反射壁边界填充

由于金属基点 $(0.5, 0.5, 0.5)$ 距氧格点仅 $\sqrt{3}/2 \approx 0.866 < 1.0$，半径 $1.0$ 的氧近邻跃迁匹配壳层包含周围 8 个金属格点。若在非周期 $x$ 方向不加填充，$x = 0$ 层的氧格点缺少 $x = -0.5$ 侧的 4 个金属近邻，将导致 `Matcher` 匹配数为零而形成单向空位陷阱。`build_configuration` 在 $(\text{size}+1)\times\text{size}\times\text{size}$ 网格（要求偶数 $\text{size}\ge 4$）的 $x = 0$ 处填充惰性反射壁层 `"W"`，使全部活性氧层 $x = 1\dots\text{size}$ 拥有完整对称的 8 配位金属壳层。

## 定量校验结果

$12^3$ 活性晶胞（含 $x = 0$ 反射壁共 $13 \times 12 \times 12$），500,000 步，种子 `2014`：

| 物理量 | kMC 模拟值 | 解析理论值 | 理论公式 |
| :--- | ---: | ---: | :--- |
| $y$ 方向 MSD 斜率（$\text{\AA}^2/\text{time}$） | **7.89** | **8.20**（体相；无关联：9.29） | $2 k a^2 (1 - c) f_{\text{SC}}(c)$，$f_{\text{SC}}(0.4) = 0.883$ |
| $z$ 方向漂移速度 $v_z$（$\text{\AA}/\text{time}$） | **0.343** | **0.334** | $(k_{\text{down}} - k_{\text{up}})\, a\, (1 - c)$ |
| $x$ 方向长/短时延斜率比 | **0.33** | $< 1$ | 受壁面限制 |

![三维氧空位沿 x、y、z 三个方向的 MSD](../assets/figures/diffusion_3d.png)

沿 $y$ 方向的标记空位自扩散受回跳关联因子 $f_{\text{SC}}(c) < 1$ 抑制，`sc_correlation_factor` 采用 Nakazato–Kitahara (1980) / Tahir-Kheli–Elliott (1983) 解析公式（$f_{\text{SC}}(0.4) = 0.883$，与 Kehr, Kutner & Binder 1981 蒙特卡罗结果符合在 ~1% 内；有限 12 层平板两侧 5 配位壁面层使关联效应略强于体相）。沿 $z$ 方向的集体漂移则严格服从平均场 ASEP 阻塞因子 $(1 - c)$，可由 $\text{MSD}_z(t) - \text{MSD}_y(t) = (v_z t)^2$ 提取。

## 运行命令

```bash
# 独立脚本运行（约 30 秒）
python examples/diffusion_3d/diffusion_3d.py --plot

# CLI 参数扫描
cd examples/diffusion_3d
pykmclib -m --config-dir conf model=diffusion_3d model.interactions.rate_constant_down=1.0,1.1,1.3
```

## 参考文献

- M. Leetmaa and N. V. Skorodumova, *Comput. Phys. Commun.* **185**, 2340 (2014). DOI: [10.1016/j.cpc.2014.04.017](https://doi.org/10.1016/j.cpc.2014.04.017)
- K. Nakazato and K. Kitahara, *Prog. Theor. Phys.* **64**, 2261 (1980). DOI: [10.1143/PTP.64.2261](https://doi.org/10.1143/PTP.64.2261)
- K. W. Kehr, R. Kutner, and K. Binder, *Phys. Rev. B* **23**, 4931 (1981). DOI: [10.1103/PhysRevB.23.4931](https://doi.org/10.1103/PhysRevB.23.4931)
- R. A. Tahir-Kheli and R. J. Elliott, *Phys. Rev. B* **27**, 844 (1983). DOI: [10.1103/PhysRevB.27.844](https://doi.org/10.1103/PhysRevB.27.844)
