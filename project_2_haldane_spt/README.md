# 项目2：Haldane相的SPT保护与边缘态

**难度**: 中级
**预计时间**: 2-3个月
**目标**: 用DMRG验证Symmetry-Protected Topological (SPT) 相的边缘简并

## 理论背景

### Haldane猜想
1983年，F.D.M. Haldane提出：
- **整数自旋**反铁磁海森堡链：有能隙，指数衰减关联
- **半整数自旋**反铁磁海森堡链：无能隙，幂律衰减关联

这一猜想后来被证实，并成为拓扑相分类的基石。

### AKLT模型
自旋-1 AKLT（Affleck-Kennedy-Lieb-Tasaki）模型提供了Haldane相的精确可解例子：

$$
H = J \sum_i \left( \mathbf{S}_i \cdot \mathbf{S}_{i+1} + \frac{1}{3} (\mathbf{S}_i \cdot \mathbf{S}_{i+1})^2 \right)
$$

**关键性质**:
- 基态为唯一的MPS态（键维度χ=2）
- 能隙Δ ≈ 0.41J
- **弦序参数** ≠ 0（隐藏的拓扑序）

## 研究内容

### 1. 基态计算（开放边界条件）

**哈密顿量**: 自旋-1海森堡链
$$
H = J \sum_{i=1}^{L-1} \mathbf{S}_i \cdot \mathbf{S}_{i+1}
$$

**任务**:
- 使用DMRG计算基态能量（L=20, 40, 60, 80, 100）
- 验证有限尺寸标度：$E_0/L \to E_{\infty}$
- 计算纠缠谱，观察边缘态简并度

### 2. SPT边缘态观测

**四重简并**:
在开放边界条件下，两端的有效自旋-1/2自由度导致基态近似四重简并：

$$
|\Psi\rangle \approx |\alpha\rangle_L \otimes |\text{bulk}\rangle \otimes |\beta\rangle_R
$$

其中 $|\alpha\rangle, |\beta\rangle \in \{|\uparrow\rangle, |\downarrow\rangle\}$

**任务**:
- 计算低激发态能谱
- 验证 $E_1 - E_0 \sim e^{-L/\xi}$ （ξ为关联长度）
- 计算边缘自旋密度分布

### 3. 弦序参数计算

弦序参数是SPT相的非局域序参量：

$$
O_{\text{string}} = \lim_{|i-j|\to\infty} \langle S_i^z e^{i\pi \sum_{k=i+1}^{j-1} S_k^z} S_j^z \rangle
$$

**物理意义**:
- 在Haldane相：$O_{\text{string}} \neq 0$
- 在平庸相：$O_{\text{string}} = 0$

**任务**:
- 实现弦序参数测量
- 绘制 $O_{\text{string}}(L)$ 随系统尺寸的变化
- 外推 $L\to\infty$ 极限

### 4. 对称性破缺分析

**各向异性扰动**:
$$
H' = H + D \sum_i (S_i^z)^2
$$

**任务**:
- 研究单轴各向异性D如何影响拓扑性质
- 确定拓扑相变点 $D_c$
- 观察简并如何被解除

## 代码结构

```python
project_2_haldane_spt/
├── aklt_model.py          # AKLT/Heisenberg模型实现
├── string_order.py        # 弦序参数计算
├── edge_states.py         # 边缘态分析
├── symmetry_breaking.py   # 对称性破缺研究
└── results/               # 结果输出目录
    ├── ground_state_energy.dat
    ├── entanglement_spectrum.dat
    ├── string_order.dat
    └── phase_diagram.png
```

## 使用示例

### 1. 计算基态能量
```python
from aklt_model import run_dmrg_heisenberg

# 系统参数
L = 60          # 链长
J = 1.0         # 交换耦合
chi_max = 100   # 最大键维度

# 运行DMRG
results = run_dmrg_heisenberg(L, J, chi_max)
print(f"Ground state energy per site: {results['energy']/L:.6f}")
```

### 2. 计算弦序参数
```python
from string_order import calculate_string_order

# 加载基态
psi = results['state']

# 计算弦序参数
O_string = calculate_string_order(psi, i=0, j=L-1)
print(f"String order parameter: {O_string:.6f}")
```

### 3. 分析边缘态
```python
from edge_states import analyze_edge_states

# 计算低能谱
energies = analyze_edge_states(L, J, n_states=10)

# 打印能隙
gap = energies[1] - energies[0]
print(f"Energy gap: {gap:.6e}")
```

## 预期结果

### 1. 基态能量
- 理论值（精确对角化）: $E_0/L \approx -1.401484$
- DMRG误差应 < 10^-6

### 2. 弦序参数
- Haldane相：$O_{\text{string}} \approx 0.374$ (S=1)
- 随系统尺寸缓慢收敛

### 3. 边缘态简并
- 四个几乎简并的低能态
- 能量分裂：$\Delta E \sim 10^{-4}$ (L=100)

### 4. 纠缠谱
- 两个主导特征值（对应边缘自旋-1/2）
- 比值接近1:1

## 技术细节

### DMRG参数建议
```python
dmrg_params = {
    'trunc_params': {
        'chi_max': 100,           # 足够捕获相关性
        'svd_min': 1e-10,         # 截断阈值
    },
    'mixer': True,                # 避免局部极小
    'max_E_err': 1e-10,          # 能量收敛
    'max_sweeps': 20,
}
```

### 边界条件
- **开放边界**: 观察边缘态
- **周期边界**: 验证体态性质

## 常见问题

**Q: 为什么观察不到四重简并？**
A: 检查是否使用开放边界条件，链长是否足够大（建议L>40）。

**Q: 弦序参数计算结果震荡？**
A: 增大键维度chi_max，确保DMRG充分收敛。

**Q: 如何加速计算？**
A: 利用U(1)对称性（总Sz守恒）和Z2对称性（空间反射）。

## 扩展研究方向

1. **更高自旋**: 研究S=2, 3的Haldane相
2. **掺杂效应**: 加入非磁性杂质的影响
3. **投影纠缠对态（PEPS）**: 推广到2D系统
4. **有限温度**: 使用纯化DMRG研究热效应

## 参考文献

1. Haldane, F.D.M. "Nonlinear field theory of large-spin Heisenberg antiferromagnets" (1983)
2. Affleck, I. et al. "Rigorous results on valence-bond ground states in antiferromagnets" (1987)
3. White, S.R. "Density matrix renormalization group algorithms with a single center site" (2005)
4. Pollmann, F. et al. "Entanglement spectrum of a topological phase in one dimension" (2010)

## 联系与讨论

完成本项目后，建议撰写短报告，包含：
- 数值结果与理论对比
- 计算方法的优化经验
- 遇到的困难及解决方案

---

**下一步**: 完成本项目后，进入[项目3：二维伊辛模型量子映射](../project_3_2d_ising/)
