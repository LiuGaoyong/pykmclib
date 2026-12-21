# 晶格与构型

本节介绍如何通过 `KMCUnitCell` 与 `KMCLattice` 构建周期性/表面晶格，以及如何通过 `KMCConfiguration` 初始化并高速查询格点物种占据。

## 原胞（`KMCUnitCell`）

`KMCUnitCell` 用行向量定义三个原胞基矢（$\mathbf{a}, \mathbf{b}, \mathbf{c}$）以及 $[0, 1)^3$ 内的分数坐标基点（支持直接传入整数矩阵，内部自动安全转换为浮点）：

```python
from pykmclib import KMCUnitCell

# RuO2(110) 表面双基点原胞：桥位（br）与配位不饱和位（cus）
cell = KMCUnitCell(
    cell_vectors=[
        [6.43, 0.0, 0.0],
        [0.0, 3.12, 0.0],
        [0.0, 0.0, 10.0],
    ],
    basis_points=[
        [0.0, 0.0, 0.0],  # 基点 0：br
        [0.5, 0.0, 0.0],  # 基点 1：cus
    ],
)

print(cell.n_basis)  # 2
print(cell.volume)  # 200.616
print(cell.cell_vectors)  # (3, 3) float64 ndarray
print(cell.basis_points)  # (2, 3) float64 ndarray
```

## 周期性与平板晶格（`KMCLattice`）

沿三个晶轴按 `(na, nb, nc)` 重复原胞并指定各方向周期性 `(pa, pb, pc)`：

```python
from pykmclib import KMCLattice

lattice = KMCLattice(
    unit_cell=cell,
    repetitions=(10, 10, 1),
    periodic=(True, True, False),
)

print(len(lattice))  # 200
print(lattice.shape)  # (10, 10, 1, 2)
print(lattice.global_index(3, 4, 0, b=1))  # 一维全局格点编号
```

格点按 C 顺序 `(i, j, k, b)` 展平：基点下标 `b` 变化最快，`a` 方向晶胞下标 `i` 变化最慢。

!!! warning "多基点原胞的非周期边界注意事项"
    当某一方向设为非周期且原胞存在内部偏移基点（如氧在 `(0, 0, 0)`、金属在 `(0.5, 0.5, 0.5)`）时，`i = 0` 边界层缺少负方向近邻金属位，可能导致匹配壳层不完整而无法触发跃迁。建议在 `i = 0` 外侧填充一层惰性反射壁物种（如 `"W"`），详见[三维空位扩散](../examples/diffusion-3d.md)。

## 构型初始化（`KMCConfiguration`）

### 均匀填充 + 局部覆盖（`from_uniform`）

大多数场景可使用 `KMCConfiguration.from_uniform`，避免手写冗长的物种列表：

```python
from pykmclib import KMCConfiguration

config = KMCConfiguration.from_uniform(
    lattice=lattice,
    default_type="E",
    overrides={0: "O", 1: "CO"},
    possible_types=["E", "O", "CO"],
)
```

### 标准格式与 NumPy 数组输入

`KMCConfiguration` 完整支持上游三种格式，并新增 1D/多维字符串 `np.ndarray` 直接输入：

1. **短格式（Short）**：长度为 `len(lattice)` 的列表或任意形状的字符串 NumPy 数组（自动展平）：
   ```python
   import numpy as np

   grid = np.full((10, 10, 1, 2), "E", dtype="<U2")
   grid[:, :, 0, 0] = "O"  # 桥位初始全覆氧
   config = KMCConfiguration(
       lattice=lattice, types=grid, possible_types=["E", "O", "CO"]
   )
   ```
2. **长格式（Long）**：稀疏 `(i, j, k, b, species)` 元组列表 + `default_type`。
3. **多粒子桶格式（Buckets）**：每个格点可容纳多个粒子，例如 `[[(2, "A")], [(1, "B")], ...]`（每个格点须至少包含一个物种项，空位请用显式空位物种如 `"V"` 表示）。

## 高速查询与向量化网格接口

| 方法 / 属性 | 返回类型 | 说明 |
| :--- | :--- | :--- |
| `config.n_sites` / `len(config)` | `int` | 晶格总格点数 |
| `config.species` | `tuple[str, ...]` | 注册物种元组（不含通配符 `"*"`） |
| `config.type_names()` | `tuple[str, ...]` | 按底层整数类型编号排序的物种名元组 |
| `config.species_index("CO")` | `int` | 返回 `"CO"` 对应的底层整数编号（与 `type_indices()` 一致） |
| `config.type_counts()` | `dict[str, int]` | 当前各物种粒子计数（不含 `"*"`） |
| `config.coverages()` | `dict[str, float]` | 当前各物种覆盖度（`count / n_sites`） |
| `config.types()` | `list[str]` | 当前各格点物种列表（走 C++ `siteTypes()` 快路径，提速 **10.5×**） |
| `config.type_indices(reshape=False)` | `np.ndarray`（`int32`） | 连续整数类型数组（较旧版 `types()` 提速 **24.1×**） |
| `config.types_grid()` | `np.ndarray` | 重塑为 `(na, nb, nc, n_basis)` 的物种数组 |

### 示例：使用 `type_indices()` 高速计算子晶格覆盖度

```python
grid_ids = config.type_indices(reshape=True)  # 形状 (10, 10, 1, 2), dtype int32
o_id = config.species_index("O")
co_id = config.species_index("CO")

theta_o_br = (grid_ids[:, :, 0, 0] == o_id).mean()
theta_co_cus = (grid_ids[:, :, 0, 1] == co_id).mean()
```
