# 项目3：二维经典伊辛模型的量子-经典映射

**难度**: 进阶
**预计时间**: 3-4个月
**目标**: 将2D经典伊辛模型映射为1D量子系统，用DMRG研究相变

## 理论背景

### 量子-经典对应
通过路径积分形式，d维经典统计系统等价于(d-1)维量子系统：

$$
Z_{\text{classical}}^{(d)} = \text{Tr}\left[e^{-\beta H_{\text{2D}}}\right] \Leftrightarrow Z_{\text{quantum}}^{(d-1)}
$$

### 2D伊辛模型
经典哈密顿量：

$$
H = -J \sum_{\langle i,j \rangle} \sigma_i \sigma_j
$$

其中 $\sigma_i = \pm 1$，$\langle i,j \rangle$ 表示最近邻格点。

**Onsager精确解**（1944）：
- 临界温度：$T_c = \frac{2J}{k_B \ln(1+\sqrt{2})} \approx 2.269 J/k_B$
- 临界指数：$\beta = 1/8$, $\nu = 1$, $\gamma = 7/4$

### 传递矩阵方法
将2D系统分解为1D行的连续乘积：

$$
Z = \text{Tr}\left[T^{N_y}\right]
$$

其中传递矩阵 $T$ 描述相邻两行的相互作用。

### Trotter分解
将虚时间演化分解为小步：

$$
e^{-\beta H} \approx \prod_{n=1}^{M} e^{-\Delta\tau H_n}
$$

其中 $\Delta\tau = \beta/M$ 是Trotter步长。

## 研究内容

### 1. 构建有效1D量子伊辛链

**映射关系**：
- 2D经典自旋 $\sigma_{x,y}$ → 1D量子算符 $\hat{\sigma}^z_x$
- 虚时间方向 → 量子横场方向 $\hat{\sigma}^x$

**有效哈密顿量**：

$$
H_{\text{eff}} = -J \sum_i \sigma^z_i \sigma^z_{i+1} - h \sum_i \sigma^x_i
$$

其中横场 $h$ 与温度相关。

**任务**：
- 推导映射关系
- 确定有效参数 $h(T)$
- 实现传递矩阵构建

### 2. Trotter分解实现

**步骤**：
1. 将2D格子按行分解
2. 每行内相互作用：$H_{\text{row}} = -J \sum_x \sigma_{x,y} \sigma_{x+1,y}$
3. 行间相互作用：$H_{\text{col}} = -J \sum_x \sigma_{x,y} \sigma_{x,y+1}$
4. Trotter近似：$e^{-\beta(H_{\text{row}} + H_{\text{col}})} \approx [e^{-\Delta\tau H_{\text{row}}} e^{-\Delta\tau H_{\text{col}}}]^M$

**任务**：
- 实现Trotter分解算法
- 研究Trotter误差随 $\Delta\tau$ 的依赖
- 外推到 $\Delta\tau \to 0$ 极限

### 3. DMRG计算自由能与磁化率

**物理量**：

**自由能**：
$$
F = -k_B T \ln Z
$$

**磁化强度**：
$$
m = \frac{1}{N} \sum_i \langle \sigma_i \rangle
$$

**磁化率**：
$$
\chi = \frac{\partial m}{\partial h}\Big|_{h=0} = \beta (⟨m^2⟩ - ⟨m⟩^2)
$$

**任务**：
- 计算不同温度下的自由能
- 测量序参量（磁化强度）
- 计算磁化率找相变点

### 4. 临界点定位与有限尺寸标度

**有限尺寸标度理论**：

在临界点附近，物理量满足标度律：

$$
m(T, L) = L^{-\beta/\nu} \tilde{m}\left(|T-T_c|L^{1/\nu}\right)
$$

$$
\chi(T, L) = L^{\gamma/\nu} \tilde{\chi}\left(|T-T_c|L^{1/\nu}\right)
$$

**数据塌缩（Data Collapse）**：
通过调整 $T_c$, $\beta$, $\nu$ 使不同系统尺寸的曲线塌缩到一条通用曲线上。

**任务**：
- 计算多个系统尺寸 $L = 8, 16, 32, 64, 128$
- 绘制 $m(T)$ 和 $\chi(T)$ 曲线
- 进行有限尺寸标度分析
- 提取临界指数

## 代码结构

```python
project_3_2d_ising/
├── quantum_classical_mapping.py  # 量子-经典映射实现
├── trotter_decomposition.py      # Trotter分解算法
├── phase_transition.py           # 相变分析
├── finite_size_scaling.py        # 有限尺寸标度
└── results/
    ├── free_energy.dat
    ├── magnetization.dat
    ├── susceptibility.dat
    └── phase_diagram.png
```

## 使用示例

### 1. 构建传递矩阵
```python
from quantum_classical_mapping import build_transfer_matrix

# 参数
Lx = 32          # 横向尺寸
T = 2.5          # 温度
J = 1.0          # 耦合常数

# 构建传递矩阵
T_matrix = build_transfer_matrix(Lx, T, J)
print(f"Transfer matrix dimension: {T_matrix.shape}")
```

### 2. Trotter分解计算配分函数
```python
from trotter_decomposition import compute_partition_function

# Trotter参数
Ly = 32          # 纵向尺寸（虚时间层数）
n_trotter = 10   # Trotter步数

# 计算配分函数
Z = compute_partition_function(Lx, Ly, T, J, n_trotter)
F = -T * np.log(Z) / (Lx * Ly)  # 自由能密度
print(f"Free energy per site: {F:.6f}")
```

### 3. 相变分析
```python
from phase_transition import find_critical_temperature

# 温度扫描
T_values = np.linspace(1.5, 3.5, 50)

# 寻找临界点
T_c, chi_max = find_critical_temperature(Lx, Ly, T_values, J)
print(f"Critical temperature: T_c = {T_c:.4f}")
print(f"Exact value: T_c = {2.269:.4f}")
```

### 4. 有限尺寸标度
```python
from finite_size_scaling import perform_scaling_analysis

# 系统尺寸列表
L_values = [8, 16, 32, 64]

# 标度分析
results = perform_scaling_analysis(L_values, T_values, J)

# 提取临界指数
beta_over_nu = results['beta_over_nu']
print(f"β/ν = {beta_over_nu:.4f} (Expected: 0.125)")
```

## 预期结果

### 1. 临界温度
- DMRG结果：$T_c \approx 2.269 \pm 0.001$
- Onsager精确解：$T_c = 2.269...$
- 相对误差 < 0.1%

### 2. 临界指数
| 指数 | DMRG | 精确值 | Ising普适类 |
|------|------|--------|-------------|
| β    | ~0.125 | 1/8 | 1/8 |
| ν    | ~1.0 | 1 | 1 |
| γ    | ~1.75 | 7/4 | 7/4 |

### 3. 自由能
- 高温相（T > T_c）：顺磁，无序
- 低温相（T < T_c）：铁磁，有序
- 临界点：对数奇点

### 4. 磁化率
- 临界点处：$\chi \sim L^{\gamma/\nu} = L^{7/4}$
- 发散行为清晰可见

## 技术细节

### DMRG参数建议

```python
dmrg_params = {
    'chi_max': 200,           # 2D映射需要较大键维度
    'svd_min': 1e-12,        # 高精度截断
    'max_sweeps': 50,        # 确保收敛
    'mixer': True,           # 避免局部极小
}
```

### Trotter误差控制

**外推公式**：
$$
F(\Delta\tau) = F_{\text{exact}} + a \Delta\tau^2 + O(\Delta\tau^4)
$$

使用多个 $\Delta\tau$ 值进行外推。

### 计算资源
- **小系统** (L=8-16): 个人电脑，数小时
- **中等系统** (L=32-64): 工作站，1-2天
- **大系统** (L>64): HPC集群，数天

## 常见问题

**Q: Trotter误差如何估计？**
A: 使用不同Trotter步数M，绘制结果随 $1/M$ 的变化，外推到 $M\to\infty$。

**Q: 如何加速计算？**
A:
1. 利用Z2对称性（自旋翻转对称）
2. 使用MPS的规范形式
3. 并行化温度扫描

**Q: 为什么结果与精确解有偏差？**
A: 检查：
- Trotter步数是否足够
- 键维度chi是否饱和
- 系统尺寸有限尺寸效应

## 扩展研究方向

1. **三角格子伊辛模型**: 研究几何阻挫
2. **横场伊辛模型**: 量子相变
3. **Potts模型**: q态系统
4. **O(n)模型**: 推广到连续对称性
5. **2D Heisenberg模型**: 完全量子系统

## 理论深化

### 重整化群流
临界点附近的重整化群方程：

$$
\frac{dK}{dl} = K - \frac{1}{2}K^2 + O(K^3)
$$

其中 $K = J/(k_B T)$ 是约化耦合常数。

### 共形场论
在临界点，2D伊辛模型由最小模型 $\mathcal{M}(3,4)$ 描述，中心荷 $c=1/2$。

## 参考文献

1. Onsager, L. "Crystal statistics. I. A two-dimensional model with an order-disorder transition" (1944)
2. Cardy, J. "Scaling and Renormalization in Statistical Physics" (1996)
3. Verstraete, F. & Cirac, J.I. "Matrix product states represent ground states faithfully" (2006)
4. Corboz, P. et al. "Simulation of strongly correlated fermions in two spatial dimensions with fermionic PEPS" (2010)

## 学习资源

- Kardar, M. "Statistical Physics of Fields" - MIT课程
- Lectures on 2D critical phenomena - Barkeshli
- TeNPy documentation on transfer matrices

---

**下一步**: 完成本项目后，进入[项目4：Hubbard模型Mott相变](../project_4_hubbard_mott/)
