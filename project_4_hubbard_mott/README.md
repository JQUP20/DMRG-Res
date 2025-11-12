# 项目4：一维Hubbard模型的Mott绝缘体相变

**难度**: 前沿
**预计时间**: 4-6个月
**目标**: 研究电子强关联下的金属-绝缘体转变

## 理论背景

### Hubbard模型
一维Hubbard模型描述窄能带电子系统：

$$
H = -t \sum_{\langle i,j \rangle, \sigma} (c_{i\sigma}^\dagger c_{j\sigma} + h.c.) + U \sum_i n_{i\uparrow} n_{i\downarrow}
$$

**参数**:
- $t$: 跃迁积分（动能）
- $U$: 在位Coulomb排斥（势能）
- $c_{i\sigma}^\dagger$: 创建算符（格点i，自旋σ）
- $n_{i\sigma} = c_{i\sigma}^\dagger c_{i\sigma}$: 粒子数算符

### Mott金属-绝缘体相变

**物理图像**:
- **$U \ll t$**: 金属相，电子巡游，无能隙
- **$U \gg t$**: Mott绝缘体相，电子局域化，有电荷能隙
- **临界点**: $U_c \approx 3.5t$（半满填充）

### Bethe Ansatz精确解
Lieb和Wu（1968）给出了一维Hubbard模型的精确解。

**关键结果**:
- 基态能量（半填充，$n=1$）：
  $$
  E_0/L = -4t \int_0^\infty \frac{J_0(x) J_1(x)}{x[1+e^{xU/(2t)}]} dx
  $$

- 电荷能隙：
  $$
  \Delta_c = E(N+2) + E(N-2) - 2E(N)
  $$

- Mott相变条件：$\Delta_c > 0$ 当 $U > 0$（任意U）

### Luttinger液体理论
金属相由Luttinger液体理论描述，关键参数：

$$
K_\rho = \frac{\pi}{2} \left[\arccos(-U/(4t))\right]^{-1}
$$

- $U=0$: $K_\rho = 1$（自由费米子）
- $U \to \infty$: $K_\rho \to 0$（强关联）

## 研究内容

### 1. 使用对称性加速DMRG

**U(1)对称性**: 粒子数守恒
$$
[H, N] = 0, \quad N = \sum_{i\sigma} n_{i\sigma}
$$

**SU(2)对称性**: 自旋旋转不变
$$
[H, S^2] = 0, \quad \mathbf{S} = \sum_i \mathbf{S}_i
$$

**优势**:
- 键维度大幅减小（~10-100倍）
- 计算速度提升
- 自动得到量子数本征态

### 2. 计算电荷能隙

**定义**:
$$
\Delta_c = E_0(N+2, S=0) + E_0(N-2, S=0) - 2E_0(N, S=0)
$$

**物理意义**:
- 添加/移除一对电荷的能量代价
- $\Delta_c > 0$: 绝缘体
- $\Delta_c = 0$: 金属

**任务**:
- 计算不同U值下的电荷能隙
- 确定Mott相变点$U_c$
- 研究有限尺寸效应

### 3. 绘制U-t相图

**相边界**:
- 半填充（$n=1$）：任意$U>0$为Mott绝缘体
- 远离半填充：金属相扩展

**相图特征**:
```
        n (filling)
        ^
    2   |     Metal
        |
    1   |--- Mott ---
        |
    0   |     Metal
        +-------------> U/t
          0    3.5
```

**任务**:
- 扫描$(U, n)$参数空间
- 计算序参量（双占据数、电荷能隙）
- 绘制相图

### 4. 计算Luttinger液体参数

**Luttinger参数$K_\rho$**测量方法:

**方法1**: 密度-密度关联
$$
\langle n_i n_j \rangle \sim |i-j|^{-2K_\rho}
$$

**方法2**: 纠缠熵
$$
S(L) = \frac{c}{6} \ln L + \text{const}
$$
其中$c = 1 + 1/K_\rho$（中心荷）

**任务**:
- 计算关联函数
- 拟合幂律衰减
- 提取$K_\rho$值

## 代码结构

```python
project_4_hubbard_mott/
├── hubbard_model.py        # Hubbard模型实现
├── charge_gap.py           # 电荷能隙计算
├── phase_diagram.py        # 相图绘制
├── luttinger_parameter.py  # Luttinger参数提取
└── results/
    ├── ground_state_energy.dat
    ├── charge_gap.dat
    ├── phase_diagram.png
    └── correlations.dat
```

## 使用示例

### 1. 基态能量计算
```python
from hubbard_model import run_dmrg_hubbard

# 参数
L = 60          # 链长
U = 4.0         # 在位排斥
t = 1.0         # 跃迁
n = 1.0         # 填充（半填充）
chi_max = 200   # 键维度

# 运行DMRG
results = run_dmrg_hubbard(L, U, t, n, chi_max)
print(f"Ground state energy: {results['energy']:.8f}")
print(f"Double occupancy: {results['double_occ']:.6f}")
```

### 2. 电荷能隙计算
```python
from charge_gap import compute_charge_gap

# 计算能隙
gap = compute_charge_gap(L, U, t, n=1.0, chi_max=200)
print(f"Charge gap: {gap:.6e}")

if gap > 1e-4:
    print("System is a Mott insulator")
else:
    print("System is metallic")
```

### 3. 相图绘制
```python
from phase_diagram import plot_phase_diagram

# U扫描
U_values = np.linspace(0, 10, 50)
n_values = np.linspace(0.5, 1.5, 30)

# 绘制相图
plot_phase_diagram(L, U_values, n_values, t, chi_max=200)
```

### 4. Luttinger参数
```python
from luttinger_parameter import extract_luttinger_K

# 金属相（U < U_c）
K_rho = extract_luttinger_K(L, U=2.0, t=1.0, n=1.0)
print(f"Luttinger parameter: K_ρ = {K_rho:.4f}")
```

## 预期结果

### 1. 基态能量（半填充）
| U/t | E₀/L (DMRG) | E₀/L (Bethe) |
|-----|-------------|--------------|
| 0   | -1.2732     | -1.2732      |
| 2   | -1.0946     | -1.0946      |
| 4   | -0.8628     | -0.8628      |
| 8   | -0.5434     | -0.5434      |

精度：< 10⁻⁵

### 2. 电荷能隙
- **U = 0**: $\Delta_c = 0$（自由费米子）
- **U = 2t**: $\Delta_c \approx 0.15t$
- **U = 4t**: $\Delta_c \approx 0.67t$
- **U → ∞**: $\Delta_c \to U$（原子极限）

### 3. 双占据数
$$
D = \frac{1}{L} \sum_i \langle n_{i\uparrow} n_{i\downarrow} \rangle
$$

- **U = 0**: $D = 0.25$（半填充）
- **U → ∞**: $D \to 0$（双占据被抑制）

### 4. Luttinger参数
- **U = 0**: $K_\rho = 1$
- **U = 2t**: $K_\rho \approx 0.65$
- **U = 4t**: $K_\rho \approx 0.35$

## 技术细节

### DMRG参数（使用对称性）

```python
model_params = {
    'L': 60,
    'conserve': 'N',      # 或 'Sz' 或 'parity'
    'U': 4.0,
    't': 1.0,
    'filling': 1.0,
}

dmrg_params = {
    'trunc_params': {
        'chi_max': 200,     # 对称性使chi_eff更大
        'svd_min': 1e-12,
    },
    'max_sweeps': 50,
    'mixer': True,
}
```

### 收敛判据
- 能量变化：$|\Delta E| < 10^{-10}$
- 键维度饱和：$\chi < \chi_{\max}$
- 截断误差：$\epsilon_{\text{trunc}} < 10^{-12}$

### 计算资源
- **L = 40-60**: 工作站，数小时
- **L = 80-100**: HPC，1-2天
- **相图扫描**: 并行化，数天

## 常见问题

**Q: 为什么需要这么大的键维度？**
A: Hubbard模型的纠缠熵对数增长，$S \sim \ln L$，需要$\chi \sim L^\alpha$。

**Q: 如何处理不同粒子数扇区？**
A: 使用TeNPy的`conserve='N'`，分别计算N, N±2粒子扇区。

**Q: 如何验证结果正确性？**
A:
1. 与Bethe Ansatz精确解对比
2. 检查Ward恒等式
3. 外推有限尺寸到热力学极限

## 扩展研究方向

1. **掺杂效应**: 远离半填充的行为
2. **长程相互作用**: $V \sum_i n_i n_{i+1}$
3. **自旋轨道耦合**: 拓扑Mott绝缘体
4. **梯子系统**: 准2D系统
5. **时间反演对称破缺**: 磁场下的相图

## 高级主题

### 动力学性质
- **光电导谱**: $\sigma(\omega)$
- **光发射谱**: $A(\mathbf{k}, \omega)$
- **密度结构因子**: $S(\mathbf{q}, \omega)$

### 拓扑性质
- **Berry相位**
- **边界态**（开放边界）
- **纠缠谱的拓扑不变量**

## 参考文献

1. Hubbard, J. "Electron correlations in narrow energy bands" (1963)
2. Lieb, E.H. & Wu, F.Y. "Absence of Mott transition in an exact solution" (1968)
3. White, S.R. & Affleck, I. "Spectral function for the S=1 Heisenberg antiferromagnet" (2008)
4. Giamarchi, T. "Quantum Physics in One Dimension" (2003)
5. Essler, F.H.L. et al. "The One-Dimensional Hubbard Model" (2005)

## 学习资源

- Boulder summer school lectures on DMRG
- TeNPy examples: Fermionic systems
- Correlations in 1D quantum systems - Giamarchi

---

**下一步**: 完成本项目后，进入[项目5：时间演化DMRG](../project_5_tdmrg_dynamics/)
