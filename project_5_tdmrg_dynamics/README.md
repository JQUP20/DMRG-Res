# 项目5：时间演化DMRG（tDMRG）与非平衡动力学

**难度**: 前沿
**预计时间**: 6-12个月
**目标**: 研究量子猝灭（quench）后的实时演化

## 理论背景

### 量子猝灭（Quantum Quench）
突然改变哈密顿量参数，研究系统的非平衡演化：

$$
H(t) = \begin{cases}
H_0 & t < 0 \\
H_1 & t \geq 0
\end{cases}
$$

初态为 $H_0$ 的基态 $|\psi_0\rangle$，在 $t>0$ 按 $H_1$ 演化。

### 时间演化算法

**薛定谔方程**：
$$
i\hbar \frac{\partial}{\partial t} |\psi(t)\rangle = H_1 |\psi(t)\rangle
$$

**形式解**：
$$
|\psi(t)\rangle = e^{-iH_1 t/\hbar} |\psi_0\rangle
$$

### 时间演化块抽取（TEBD）
将时间演化算符Trotter分解：

$$
e^{-iHt} \approx \prod_{n=1}^{M} e^{-iH_{\text{odd}}\delta t} e^{-iH_{\text{even}}\delta t}
$$

其中：
- $H_{\text{odd}} = \sum_{i \text{ odd}} h_{i,i+1}$
- $H_{\text{even}} = \sum_{i \text{ even}} h_{i,i+1}$

**优势**：
- MPS态自然表示
- 线性时间复杂度
- 可控的Trotter误差

### Mott绝缘体猝灭
从Mott绝缘体（大U）猝灭到金属相（小U）：

$$
U/t: 8 \to 2
$$

**物理过程**：
1. **初始态**：局域化，双占据被抑制
2. **猝灭后**：电荷自由度被释放
3. **弛豫**：系统趋向新的热平衡态或展现预热化（prethermalization）

## 研究内容

### 1. 时间演化算法实现

**TEBD算法**：
```
1. 初始化：ψ₀ = 基态(H₀)
2. 时间步进：
   for n = 1 to N_steps:
       ψ(t+δt) = e^(-iH₁δt) ψ(t)
       计算可观测量 ⟨O⟩(t)
       截断MPS保持χ ≤ χ_max
3. 输出：{⟨O⟩(t)}
```

**tDMRG算法**：
使用扫描方式时间演化，保持MPS规范形式。

**任务**：
- 实现TEBD算法
- 选择合适时间步长 $\delta t$
- 控制Trotter误差和截断误差

### 2. 双占据数演化

$$
D(t) = \frac{1}{L} \sum_i \langle n_{i\uparrow}(t) n_{i\downarrow}(t) \rangle
$$

**物理图像**：
- $t=0$: $D(0)$ 小（Mott态）
- $t>0$: $D(t)$ 增长（双占据形成）
- $t\to\infty$: $D(\infty)$ 趋向新平衡值

**任务**：
- 计算 $D(t)$ 的时间演化
- 拟合弛豫时间 $\tau_{\text{relax}}$
- 分析振荡模式

### 3. 纠缠熵增长与Page曲线

**纠缠熵定义**：
$$
S(t) = -\text{Tr}[\rho_A(t) \ln \rho_A(t)]
$$

**期望行为**：
- **线性增长**：$S(t) \sim v_E t$（纠缠传播）
- **饱和**：$S_{\max} \sim \ln(\chi)$（MPS容量限制）
- **Page曲线**：热化后 $S \sim L$（体积律）

**任务**：
- 测量纠缠熵随时间演化
- 提取纠缠传播速度 $v_E$
- 验证是否达到热化

### 4. 光发射谱（LEPS）

$$
A(\omega) = \int_{-\infty}^{\infty} dt\, e^{i\omega t} \langle c^\dagger(t) c(0) \rangle
$$

**物理意义**：
- 单粒子激发谱
- 可与ARPES实验对比

**计算方法**：
1. 演化算符 $c|\psi_0\rangle$
2. 计算 $G(t) = \langle \psi_0| c^\dagger(t) c(0) |\psi_0\rangle$
3. 傅里叶变换得 $A(\omega)$

**任务**：
- 实现Green函数计算
- 分析谱权重随猝灭的变化
- 识别准粒子峰的演化

## 代码结构

```python
project_5_tdmrg_dynamics/
├── tebd_evolution.py         # TEBD算法实现
├── quench_dynamics.py        # 猝灭动力学模拟
├── entanglement_entropy.py   # 纠缠熵分析
├── spectral_function.py      # 谱函数计算
└── results/
    ├── double_occupancy_time.dat
    ├── entanglement_growth.dat
    ├── spectral_function.dat
    └── quench_dynamics.mp4   # 动画
```

## 使用示例

### 1. 简单猝灭模拟
```python
from quench_dynamics import quantum_quench_simulation

# 猝灭参数
L = 60
U_initial = 8.0  # Mott相
U_final = 2.0    # 金属相
t_max = 20.0     # 演化时间
dt = 0.05        # 时间步长

# 运行模拟
results = quantum_quench_simulation(L, U_initial, U_final, t_max, dt)

# 绘制双占据数
import matplotlib.pyplot as plt
plt.plot(results['times'], results['double_occupancy'])
plt.xlabel('Time (ħ/t)')
plt.ylabel('⟨n↑n↓⟩')
plt.title('Double Occupancy Evolution')
plt.show()
```

### 2. 纠缠熵分析
```python
from entanglement_entropy import analyze_entanglement_growth

# 分析纠缠传播
S_t = results['entanglement_entropy']
times = results['times']

# 拟合线性增长
v_E = analyze_entanglement_growth(times, S_t)
print(f"Entanglement velocity: v_E = {v_E:.4f}")
```

### 3. 光发射谱计算
```python
from spectral_function import compute_spectral_function

# 计算单粒子谱
omega, A_omega = compute_spectral_function(
    L, U_final, t_max, dt,
    site=L//2,  # 中心格点
    spin='up'
)

plt.plot(omega, A_omega)
plt.xlabel('Frequency ω/t')
plt.ylabel('A(ω)')
plt.title('Single-Particle Spectral Function')
plt.show()
```

## 预期结果

### 1. 双占据数演化
```
Time     ⟨n↑n↓⟩
0.0      0.05     (Mott initial)
5.0      0.15     (Growing)
10.0     0.18     (Oscillating)
20.0     0.20     (Approaching equilibrium)
```

### 2. 纠缠熵增长
- 初期：$S(t) \approx v_E t$，$v_E \sim 1-2$
- 中期：振荡结构
- 后期：饱和到 $S_{\max} \sim \ln(\chi)$

### 3. 弛豫动力学
- **快速弛豫**：$\tau_1 \sim 2-5$ (局域过程)
- **慢速弛豫**：$\tau_2 \sim 20-50$ (集体模式)
- **预热化平台**：中间准稳态

### 4. 热化判据
- **ETH假设**：可观测量趋向热力学值
- **对角系综**：$\langle O \rangle_{\text{DE}} = \text{Tr}[\rho_{\text{DE}} O]$
- **验证**：比较长时间平均与DE预测

## 技术细节

### TEBD参数建议

```python
tebd_params = {
    'dt': 0.05,              # 时间步长
    'N_steps': 400,          # 总步数（t_max=20）
    'order': 2,              # Trotter阶数
    'trunc_params': {
        'chi_max': 300,      # 需要较大χ
        'svd_min': 1e-10,
        'trunc_cut': 1e-10,
    },
}
```

### 误差控制

**Trotter误差**：
$$
\epsilon_{\text{Trotter}} \sim (\delta t)^{p+1}
$$
其中 $p$ 是Trotter阶数。

**截断误差**：
纠缠增长导致 $\chi$ 指数增长，需要：
- 使用自适应 $\chi(t)$
- 或限制演化时间

### 计算资源
- **短时演化** ($t<10$): 工作站，数小时
- **中时演化** ($t\sim 20$): HPC，1-2天
- **长时演化** ($t>50$): 需GPU加速

## 常见问题

**Q: 为什么纠缠熵饱和？**
A: MPS截断限制了可表示的纠缠。这是算法局限，真实系统纠缠继续增长。

**Q: 如何延长可模拟时间？**
A:
1. 增大 $\chi_{\max}$
2. 使用更高阶Trotter分解
3. 局部观测量可能更稳定

**Q: 如何判断是否热化？**
A: 检查：
- 长时间平均是否收敛
- 不同可观测量是否满足热力学关系
- 对比对角系综预测

## 扩展研究方向

1. **周期性驱动（Floquet）**：$H(t+T) = H(t)$
2. **多体局域化（MBL）**：无热化情况
3. **开放系统**：耗散动力学
4. **拓扑猝灭**：拓扑不变量演化
5. **多点关联函数**：高阶相干性

## 高级主题

### Loschmidt Echo
$$
L(t) = |\langle \psi_0 | \psi(t) \rangle|^2
$$
测量量子态保真度的时间演化。

### Kibble-Zurek机制
缓慢猝灭（$U(t)$ 随时间变化）中的缺陷形成。

### 纠缠哈密顿量
$$
H_E = -\ln(\rho_A)
$$
纠缠谱的时间演化。

## 参考文献

1. Vidal, G. "Efficient classical simulation of slightly entangled quantum computations" (2003)
2. Calabrese, P. & Cardy, J. "Evolution of entanglement entropy in one-dimensional systems" (2005)
3. Polkovnikov, A. et al. "Colloquium: Nonequilibrium dynamics of closed interacting quantum systems" (2011)
4. Schreiber, M. et al. "Observation of many-body localization of interacting fermions in a quasirandom optical lattice" (2015)
5. Essler, F.H.L. & Fagotti, M. "Quench dynamics and relaxation in isolated integrable quantum spin chains" (2016)

## 与实验的联系

**冷原子系统**：
- 光晶格深度猝灭
- 可调控U/t比值
- 实时成像技术

**量子模拟器**：
- 超导量子比特
- 离子阱系统

**凝聚态材料**：
- 泵浦-探测光谱
- 时间分辨ARPES

---

**项目总结**: 完成本项目后，您将掌握从静态到动态、从平衡到非平衡的完整DMRG方法体系，为前沿研究打下坚实基础。
