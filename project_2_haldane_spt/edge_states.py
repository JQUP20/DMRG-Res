"""
Edge States Analysis for Haldane Phase
边缘态分析 - 验证SPT相的四重简并
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import Dict, List, Tuple

try:
    from tenpy.networks.mps import MPS
    from tenpy.models.spins import SpinChain
    from tenpy.algorithms import dmrg
    TENPY_AVAILABLE = True
except ImportError:
    print("Warning: TeNPy not installed")
    TENPY_AVAILABLE = False


def analyze_edge_states(
    L: int,
    J: float = 1.0,
    chi_max: int = 100,
    n_states: int = 10,
    verbose: bool = True
) -> np.ndarray:
    """
    分析开放边界条件下的低能激发谱

    参数:
        L: 链长
        J: 交换耦合
        chi_max: 最大键维度
        n_states: 计算的激发态数量
        verbose: 是否打印详细信息

    返回:
        energies: 低能量本征值数组
    """
    if not TENPY_AVAILABLE:
        raise ImportError("TeNPy is required")

    # 模型参数
    model_params = {
        'L': L,
        'S': 1.0,  # 自旋-1
        'conserve': None,  # 不使用对称性以观察所有简并态
        'Jxx': J,
        'Jyy': J,
        'Jzz': J,
        'bc_MPS': 'finite',  # 开放边界条件
    }

    model = SpinChain(model_params)

    energies = []

    # 计算多个低能态
    for n in range(n_states):
        if verbose:
            print(f"Computing state {n+1}/{n_states}...")

        # 初始态
        if n == 0:
            # 基态：从全|0⟩态开始
            psi = MPS.from_product_state(
                model.lat.mps_sites(),
                [0] * L,
                bc='finite'
            )
        else:
            # 激发态：使用随机初态避免收敛到已计算的态
            psi = MPS.from_product_state(
                model.lat.mps_sites(),
                np.random.choice([0, 1, 2], size=L),
                bc='finite'
            )

        # DMRG参数
        dmrg_params = {
            'trunc_params': {
                'chi_max': chi_max,
                'svd_min': 1e-10,
            },
            'mixer': True,
            'max_E_err': 1e-10,
            'max_sweeps': 30,
            'verbose': verbose > 1,
        }

        # 运行DMRG
        info = dmrg.run(psi, model, dmrg_params)
        energies.append(info['E'])

    energies = np.sort(energies)

    if verbose:
        print(f"\n{'='*50}")
        print(f"Low-Energy Spectrum (L={L})")
        print(f"{'='*50}")
        for i, E in enumerate(energies[:min(10, len(energies))]):
            if i == 0:
                print(f"E₀ = {E:.8f}")
            else:
                gap = E - energies[0]
                print(f"E₁ - E₀ = {gap:.8e}")
        print(f"{'='*50}\n")

    return np.array(energies)


def compute_entanglement_spectrum(
    psi,
    bond: int = None
) -> np.ndarray:
    """
    计算纠缠谱（奇异值谱）

    参数:
        psi: MPS态
        bond: 键的位置（默认为中心）

    返回:
        spectrum: 纠缠谱（按降序排列）
    """
    if bond is None:
        bond = psi.L // 2

    # 获取该键的奇异值
    S = psi.get_SL(bond)

    # 转换为numpy数组
    if hasattr(S, 'to_ndarray'):
        spectrum = S.to_ndarray()
    else:
        spectrum = np.array(S)

    # 排序（降序）
    spectrum = np.sort(spectrum)[::-1]

    return spectrum


def plot_entanglement_spectrum(
    psi,
    save_path: str = None
) -> None:
    """
    绘制纠缠谱

    参数:
        psi: MPS态
        save_path: 保存路径
    """
    L = psi.L

    # 计算所有键的纠缠谱
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    # 左图：中心键的纠缠谱
    bond_center = L // 2
    spectrum_center = compute_entanglement_spectrum(psi, bond_center)

    ax1.semilogy(range(len(spectrum_center)), spectrum_center, 'o-', markersize=6)
    ax1.set_xlabel('Index', fontsize=12)
    ax1.set_ylabel('Singular Value', fontsize=12)
    ax1.set_title(f'Entanglement Spectrum at Bond {bond_center}', fontsize=14)
    ax1.grid(True, alpha=0.3)

    # 标注前几个特征值
    for i in range(min(4, len(spectrum_center))):
        ax1.text(i, spectrum_center[i] * 1.2, f'{spectrum_center[i]:.4f}',
                ha='center', fontsize=9)

    # 右图：纠缠熵沿链的分布
    entanglement_entropy = psi.entanglement_entropy()
    positions = range(1, L)

    ax2.plot(positions, entanglement_entropy, 'o-', markersize=6, linewidth=2)
    ax2.set_xlabel('Bond Position', fontsize=12)
    ax2.set_ylabel('Entanglement Entropy', fontsize=12)
    ax2.set_title('Entanglement Entropy Profile', fontsize=14)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        print(f"Plot saved to {save_path}")

    plt.show()


def analyze_edge_spin_density(
    psi,
    edge_size: int = 5
) -> Dict:
    """
    分析边缘自旋密度分布

    参数:
        psi: MPS态
        edge_size: 边缘区域大小

    返回:
        edge_data: 包含左右边缘自旋密度的字典
    """
    L = psi.L

    # 计算⟨Sᶻ⟩在每个格点
    Sz_expectation = []
    for i in range(L):
        Sz = psi.expectation_value('Sz', sites=[i])
        Sz_expectation.append(Sz)

    Sz_expectation = np.array(Sz_expectation)

    # 分离左右边缘
    left_edge = Sz_expectation[:edge_size]
    right_edge = Sz_expectation[-edge_size:]

    edge_data = {
        'full_profile': Sz_expectation,
        'left_edge': left_edge,
        'right_edge': right_edge,
        'positions': np.arange(L)
    }

    return edge_data


def plot_edge_spin_density(
    psi,
    edge_size: int = 10,
    save_path: str = None
) -> None:
    """
    绘制边缘自旋密度

    参数:
        psi: MPS态
        edge_size: 边缘区域大小
        save_path: 保存路径
    """
    edge_data = analyze_edge_spin_density(psi, edge_size)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))

    # 上图：完整的⟨Sᶻ⟩分布
    ax1.plot(edge_data['positions'], edge_data['full_profile'], 'o-', markersize=4)
    ax1.axhline(y=0, color='r', linestyle='--', alpha=0.5)
    ax1.set_xlabel('Site', fontsize=12)
    ax1.set_ylabel('⟨Sᶻ⟩', fontsize=12)
    ax1.set_title('Spin Density Profile', fontsize=14)
    ax1.grid(True, alpha=0.3)

    # 标记边缘区域
    ax1.axvspan(0, edge_size, alpha=0.2, color='blue', label='Left edge')
    ax1.axvspan(psi.L - edge_size, psi.L, alpha=0.2, color='red', label='Right edge')
    ax1.legend()

    # 下图：边缘放大
    ax2_left = ax2
    ax2_right = ax2.twinx()

    ax2_left.plot(range(edge_size), edge_data['left_edge'], 'bo-',
                 markersize=8, label='Left edge', linewidth=2)
    ax2_right.plot(range(edge_size), edge_data['right_edge'][::-1], 'ro-',
                  markersize=8, label='Right edge', linewidth=2)

    ax2_left.set_xlabel('Distance from Edge', fontsize=12)
    ax2_left.set_ylabel('⟨Sᶻ⟩ (Left)', fontsize=12, color='blue')
    ax2_right.set_ylabel('⟨Sᶻ⟩ (Right)', fontsize=12, color='red')
    ax2_left.set_title('Edge Spin Density (Zoomed)', fontsize=14)
    ax2_left.grid(True, alpha=0.3)

    ax2_left.legend(loc='upper left')
    ax2_right.legend(loc='upper right')

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        print(f"Plot saved to {save_path}")

    plt.show()


def gap_scaling_analysis(
    L_values: List[int],
    J: float = 1.0,
    chi_max: int = 100
) -> None:
    """
    分析能隙随系统尺寸的标度行为

    ΔE ∼ exp(-L/ξ)

    参数:
        L_values: 链长列表
        J: 耦合常数
        chi_max: 键维度
    """
    gaps = []

    print("Computing energy gap scaling...")

    for L in L_values:
        print(f"L = {L}...")
        energies = analyze_edge_states(L, J, chi_max, n_states=5, verbose=False)
        gap = energies[1] - energies[0]  # 第一激发能隙
        gaps.append(gap)
        print(f"  Gap: {gap:.6e}")

    gaps = np.array(gaps)

    # 绘制结果
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    # 线性刻度
    ax1.plot(L_values, gaps, 'o-', markersize=8, linewidth=2)
    ax1.set_xlabel('System Size L', fontsize=12)
    ax1.set_ylabel('Energy Gap ΔE', fontsize=12)
    ax1.set_title('Energy Gap vs System Size', fontsize=14)
    ax1.grid(True, alpha=0.3)

    # 对数刻度（验证指数衰减）
    ax2.semilogy(L_values, gaps, 'o-', markersize=8, linewidth=2)
    ax2.set_xlabel('System Size L', fontsize=12)
    ax2.set_ylabel('Energy Gap ΔE (log scale)', fontsize=12)
    ax2.set_title('Exponential Decay of Edge Gap', fontsize=14)
    ax2.grid(True, alpha=0.3)

    # 拟合 ΔE = A * exp(-L/ξ)
    from scipy.optimize import curve_fit

    def exp_decay(L, A, xi):
        return A * np.exp(-L / xi)

    try:
        popt, _ = curve_fit(exp_decay, L_values, gaps, p0=[1.0, 10.0])
        A_fit, xi_fit = popt

        L_fit = np.linspace(min(L_values), max(L_values), 100)
        ax2.plot(L_fit, exp_decay(L_fit, A_fit, xi_fit), '--',
                label=f'Fit: ξ = {xi_fit:.2f}', color='red', linewidth=2)
        ax2.legend(fontsize=12)

        print(f"\nFit results:")
        print(f"  Correlation length ξ = {xi_fit:.2f}")
        print(f"  Prefactor A = {A_fit:.4e}")

    except Exception as e:
        print(f"Fitting failed: {e}")

    plt.tight_layout()
    plt.savefig('results/gap_scaling.png', dpi=300)
    plt.show()

    print("Plot saved to results/gap_scaling.png")


def main():
    """主函数示例"""

    import os
    os.makedirs('results', exist_ok=True)

    print("Edge States Analysis for Haldane Phase\n")

    if not TENPY_AVAILABLE:
        print("TeNPy is not installed. Please install it to run this module.")
        return

    # 示例1：低能谱分析
    print("Example 1: Low-energy spectrum")
    L = 60
    energies = analyze_edge_states(L, chi_max=100, n_states=10, verbose=True)

    # 示例2：纠缠谱
    print("\nExample 2: Entanglement spectrum")
    from aklt_model import run_dmrg_heisenberg
    results = run_dmrg_heisenberg(L, chi_max=100, verbose=False)
    psi = results['state']

    plot_entanglement_spectrum(psi, save_path='results/entanglement_spectrum.png')

    # 示例3：边缘自旋密度
    print("\nExample 3: Edge spin density")
    plot_edge_spin_density(psi, edge_size=10, save_path='results/edge_spin_density.png')

    # 示例4：能隙标度分析
    print("\nExample 4: Gap scaling analysis")
    L_values = [20, 30, 40, 50, 60]
    gap_scaling_analysis(L_values, chi_max=100)

    print("\nEdge states analysis complete!")


if __name__ == "__main__":
    main()
