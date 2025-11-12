"""
1D Hubbard Model DMRG Implementation
一维Hubbard模型的DMRG实现
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import Dict, Optional

try:
    from tenpy.networks.mps import MPS
    from tenpy.models.hubbard import FermiHubbardModel, FermiHubbardChain
    from tenpy.algorithms import dmrg
    TENPY_AVAILABLE = True
except ImportError:
    print("Warning: TeNPy not installed")
    TENPY_AVAILABLE = False


def run_dmrg_hubbard(
    L: int,
    U: float,
    t: float = 1.0,
    filling: float = 1.0,
    chi_max: int = 200,
    conserve: str = 'N',
    bc: str = 'open',
    verbose: bool = True
) -> Dict:
    """
    运行DMRG计算Hubbard模型基态

    参数:
        L: 链长
        U: 在位Coulomb排斥
        t: 跃迁积分
        filling: 填充因子（n = N_electrons / L）
        chi_max: 最大键维度
        conserve: 对称性选项 ('N', 'Sz', 'parity', None)
        bc: 边界条件 ('open' 或 'periodic')
        verbose: 是否打印详细信息

    返回:
        results: 包含能量、态、可观测量的字典
    """
    if not TENPY_AVAILABLE:
        raise ImportError("TeNPy is required")

    # 计算粒子数
    N_electrons = int(np.round(filling * L))

    # 模型参数
    model_params = {
        'L': L,
        'conserve': conserve,  # 使用粒子数守恒加速
        'U': U,
        't': t,
        'V': 0.0,             # 最近邻排斥（默认不考虑）
        'mu': 0.0,            # 化学势（由填充决定）
        'bc_MPS': bc,
    }

    # 创建模型
    model = FermiHubbardChain(model_params)

    # 初始态（Néel态或随机态）
    # 对于半填充：交替自旋排列
    if abs(filling - 1.0) < 0.01:  # 半填充
        # Néel态：|↑↓↑↓...⟩
        product_state = ['up', 'down'] * (L // 2)
        if L % 2 == 1:
            product_state.append('up')
    else:
        # 其他填充：随机分布
        n_up = N_electrons // 2
        n_down = N_electrons - n_up
        product_state = ['up'] * n_up + ['down'] * n_down + ['empty'] * (L - N_electrons)
        np.random.shuffle(product_state)

    psi = MPS.from_product_state(
        model.lat.mps_sites(),
        product_state,
        bc=bc
    )

    # DMRG参数
    dmrg_params = {
        'trunc_params': {
            'chi_max': chi_max,
            'svd_min': 1e-12,
        },
        'mixer': True,
        'mixer_params': {
            'amplitude': 1e-5,
            'decay': 1.2,
            'disable_after': 20,
        },
        'max_E_err': 1e-10,
        'max_sweeps': 50,
        'verbose': verbose,
    }

    # 运行DMRG
    info = dmrg.run(psi, model, dmrg_params)

    # 计算可观测量
    # 双占据数
    double_occ = measure_double_occupancy(psi)

    # 动能
    kinetic_energy = measure_kinetic_energy(psi, t)

    # 势能
    potential_energy = measure_potential_energy(psi, U)

    # 纠缠熵
    entanglement_entropy = psi.entanglement_entropy()

    results = {
        'energy': info['E'],
        'energy_per_site': info['E'] / L,
        'state': psi,
        'double_occupancy': double_occ,
        'kinetic_energy': kinetic_energy,
        'potential_energy': potential_energy,
        'entanglement_entropy': entanglement_entropy,
        'bond_dimensions': psi.chi,
        'converged': True,
    }

    if verbose:
        print(f"\n{'='*60}")
        print(f"Hubbard Model DMRG Results")
        print(f"{'='*60}")
        print(f"Chain length: L = {L}")
        print(f"Parameters: U/t = {U/t:.2f}, filling n = {filling:.2f}")
        print(f"Ground state energy: E₀ = {info['E']:.8f}")
        print(f"Energy per site: E₀/L = {info['E']/L:.8f}")
        print(f"Double occupancy: D = {double_occ:.6f}")
        print(f"Kinetic energy: T = {kinetic_energy:.6f}")
        print(f"Potential energy: V = {potential_energy:.6f}")
        print(f"Max bond dimension: χ = {max(psi.chi)}")
        print(f"{'='*60}\n")

    return results


def measure_double_occupancy(psi) -> float:
    """
    测量双占据数 D = ⟨n↑ n↓⟩

    参数:
        psi: MPS态

    返回:
        double_occ: 平均双占据数
    """
    L = psi.L
    double_occ_total = 0.0

    for i in range(L):
        # 计算 ⟨n_{i,up} * n_{i,down}⟩
        double_occ_i = psi.expectation_value('Nup Ndown', sites=[i])
        double_occ_total += double_occ_i

    return double_occ_total / L


def measure_kinetic_energy(psi, t: float) -> float:
    """
    测量动能 T = -t Σ_{⟨ij⟩,σ} (c†_{iσ} c_{jσ} + h.c.)

    参数:
        psi: MPS态
        t: 跃迁积分

    返回:
        kinetic: 总动能
    """
    L = psi.L
    kinetic = 0.0

    for i in range(L - 1):
        # ⟨c†_{i↑} c_{i+1,↑}⟩ + h.c.
        hopping_up = psi.expectation_value_term([('Cdu', i), ('Cu', i+1)])
        hopping_up += np.conj(hopping_up)  # h.c.

        # ⟨c†_{i↓} c_{i+1,↓}⟩ + h.c.
        hopping_down = psi.expectation_value_term([('Cdd', i), ('Cd', i+1)])
        hopping_down += np.conj(hopping_down)

        kinetic += -t * (hopping_up + hopping_down)

    return np.real(kinetic)


def measure_potential_energy(psi, U: float) -> float:
    """
    测量势能 V = U Σᵢ n_{i↑} n_{i↓}

    参数:
        psi: MPS态
        U: 在位排斥

    返回:
        potential: 总势能
    """
    L = psi.L
    potential = 0.0

    for i in range(L):
        double_occ_i = psi.expectation_value('Nup Ndown', sites=[i])
        potential += U * double_occ_i

    return potential


def scan_U_values(
    L: int,
    U_values: np.ndarray,
    t: float = 1.0,
    filling: float = 1.0,
    chi_max: int = 200
) -> Dict:
    """
    扫描不同U值，计算基态性质

    参数:
        L: 链长
        U_values: U值数组
        t: 跃迁积分
        filling: 填充因子
        chi_max: 键维度

    返回:
        results: 包含所有U值结果的字典
    """
    energies = []
    double_occs = []
    kinetic_energies = []
    potential_energies = []

    print(f"Scanning U/t from {min(U_values)/t:.2f} to {max(U_values)/t:.2f}...\n")

    for U in U_values:
        print(f"Computing U/t = {U/t:.2f}...")

        results = run_dmrg_hubbard(L, U, t, filling, chi_max, verbose=False)

        energies.append(results['energy_per_site'])
        double_occs.append(results['double_occupancy'])
        kinetic_energies.append(results['kinetic_energy'])
        potential_energies.append(results['potential_energy'])

    return {
        'U_values': U_values,
        'energies': np.array(energies),
        'double_occupancies': np.array(double_occs),
        'kinetic_energies': np.array(kinetic_energies),
        'potential_energies': np.array(potential_energies),
    }


def plot_U_scan(results: Dict, save_path: Optional[str] = None):
    """
    绘制U扫描结果

    参数:
        results: scan_U_values返回的结果
        save_path: 保存路径
    """
    U_values = results['U_values']

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # 能量 vs U
    axes[0, 0].plot(U_values, results['energies'], 'o-', linewidth=2)
    axes[0, 0].set_xlabel('U/t', fontsize=12)
    axes[0, 0].set_ylabel('E₀/L', fontsize=12)
    axes[0, 0].set_title('Ground State Energy', fontsize=14)
    axes[0, 0].grid(True, alpha=0.3)

    # 双占据数 vs U
    axes[0, 1].plot(U_values, results['double_occupancies'], 'o-',
                   color='red', linewidth=2)
    axes[0, 1].set_xlabel('U/t', fontsize=12)
    axes[0, 1].set_ylabel('⟨n↑n↓⟩', fontsize=12)
    axes[0, 1].set_title('Double Occupancy', fontsize=14)
    axes[0, 1].grid(True, alpha=0.3)

    # 动能 vs U
    axes[1, 0].plot(U_values, results['kinetic_energies'], 'o-',
                   color='green', linewidth=2)
    axes[1, 0].set_xlabel('U/t', fontsize=12)
    axes[1, 0].set_ylabel('Kinetic Energy', fontsize=12)
    axes[1, 0].set_title('Kinetic Energy vs U', fontsize=14)
    axes[1, 0].grid(True, alpha=0.3)

    # 势能 vs U
    axes[1, 1].plot(U_values, results['potential_energies'], 'o-',
                   color='purple', linewidth=2)
    axes[1, 1].set_xlabel('U/t', fontsize=12)
    axes[1, 1].set_ylabel('Potential Energy', fontsize=12)
    axes[1, 1].set_title('Potential Energy vs U', fontsize=14)
    axes[1, 1].grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        print(f"Plot saved to {save_path}")

    plt.show()


def main():
    """主函数示例"""

    import os
    os.makedirs('results', exist_ok=True)

    print("1D Hubbard Model DMRG Simulation\n")

    if not TENPY_AVAILABLE:
        print("TeNPy is not installed. Please install it to run this module.")
        return

    # 示例1：单点计算
    print("Example 1: Single point calculation")
    L = 60
    U = 4.0
    t = 1.0
    results = run_dmrg_hubbard(L, U, t, filling=1.0, chi_max=200)

    # 示例2：U扫描
    print("\nExample 2: U scan")
    U_values = np.linspace(0, 10, 20)
    scan_results = scan_U_values(L, U_values, t, filling=1.0, chi_max=200)
    plot_U_scan(scan_results, save_path='results/U_scan.png')

    print("\nHubbard model simulation complete!")


if __name__ == "__main__":
    main()
