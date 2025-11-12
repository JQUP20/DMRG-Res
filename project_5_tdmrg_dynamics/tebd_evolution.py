"""
Time-Evolving Block Decimation (TEBD) Implementation
时间演化块抽取算法实现
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import Dict, List, Optional, Tuple

try:
    from tenpy.networks.mps import MPS
    from tenpy.models.hubbard import FermiHubbardChain
    from tenpy.algorithms import tebd
    import tenpy.linalg.np_conserved as npc
    TENPY_AVAILABLE = True
except ImportError:
    print("Warning: TeNPy not installed")
    TENPY_AVAILABLE = False


def prepare_initial_state(
    L: int,
    U: float,
    t: float = 1.0,
    filling: float = 1.0,
    chi_max: int = 200
):
    """
    准备初态（基态）

    参数:
        L: 链长
        U: 初始在位排斥
        t: 跃迁积分
        filling: 填充因子
        chi_max: 键维度

    返回:
        psi0: 初态MPS
        model: 对应的模型
    """
    if not TENPY_AVAILABLE:
        raise ImportError("TeNPy is required")

    from project_4_hubbard_mott.hubbard_model import run_dmrg_hubbard

    # 计算初态基态
    print(f"Preparing initial state with U/t = {U/t:.2f}...")
    results = run_dmrg_hubbard(L, U, t, filling, chi_max, verbose=False)

    psi0 = results['state']
    print(f"Initial energy: E₀ = {results['energy']:.6f}")
    print(f"Initial double occupancy: D = {results['double_occupancy']:.6f}")

    # 创建模型（用于时间演化）
    model_params = {
        'L': L,
        'conserve': 'N',
        'U': U,  # 注意：这里是初始U，演化时会使用新的U
        't': t,
        'bc_MPS': 'finite',
    }

    model = FermiHubbardChain(model_params)

    return psi0, model


def run_tebd_evolution(
    psi0,
    U_final: float,
    t: float,
    t_max: float,
    dt: float,
    chi_max: int = 300,
    measure_every: int = 1,
    verbose: bool = True
) -> Dict:
    """
    使用TEBD算法进行实时演化

    参数:
        psi0: 初态MPS
        U_final: 猝灭后的U值
        t: 跃迁积分
        t_max: 最大演化时间
        dt: 时间步长
        chi_max: 最大键维度
        measure_every: 测量间隔（步数）
        verbose: 是否打印信息

    返回:
        results: 包含时间序列和可观测量的字典
    """
    if not TENPY_AVAILABLE:
        raise ImportError("TeNPy is required")

    L = psi0.L

    # 创建演化后的模型
    model_params = {
        'L': L,
        'conserve': 'N',
        'U': U_final,
        't': t,
        'bc_MPS': 'finite',
    }

    model = FermiHubbardChain(model_params)

    # TEBD参数
    tebd_params = {
        'N_steps': 1,
        'dt': dt,
        'order': 2,          # 二阶Trotter分解
        'trunc_params': {
            'chi_max': chi_max,
            'svd_min': 1e-10,
            'trunc_cut': None,
        },
        'verbose': verbose > 1,
    }

    # 初始化TEBD引擎
    eng = tebd.TEBDEngine(psi0.copy(), model, tebd_params)

    # 存储结果
    times = [0.0]
    energies = []
    double_occs = []
    entanglement_entropies = []
    bond_dimensions = []

    # 测量初态
    from project_4_hubbard_mott.hubbard_model import measure_double_occupancy

    energies.append(np.real(eng.model.H_MPO.expectation_value(eng.psi)))
    double_occs.append(measure_double_occupancy(eng.psi))
    entanglement_entropies.append(eng.psi.entanglement_entropy())
    bond_dimensions.append(eng.psi.chi.copy())

    # 时间演化
    N_steps = int(t_max / dt)

    if verbose:
        print(f"\nStarting time evolution...")
        print(f"Total time: t_max = {t_max}")
        print(f"Time step: dt = {dt}")
        print(f"Total steps: {N_steps}")
        print(f"Max bond dimension: χ_max = {chi_max}\n")

    for step in range(N_steps):
        # 演化一步
        eng.run()

        # 测量可观测量
        if (step + 1) % measure_every == 0:
            t = (step + 1) * dt
            times.append(t)

            E = np.real(eng.model.H_MPO.expectation_value(eng.psi))
            D = measure_double_occupancy(eng.psi)
            S = eng.psi.entanglement_entropy()
            chi = eng.psi.chi.copy()

            energies.append(E)
            double_occs.append(D)
            entanglement_entropies.append(S)
            bond_dimensions.append(chi)

            if verbose and (step + 1) % 10 == 0:
                print(f"t = {t:.2f}: E = {E:.6f}, D = {D:.6f}, "
                      f"S_max = {np.max(S):.4f}, χ_max = {np.max(chi)}")

    results = {
        'times': np.array(times),
        'energies': np.array(energies),
        'double_occupancy': np.array(double_occs),
        'entanglement_entropy': entanglement_entropies,
        'bond_dimensions': bond_dimensions,
        'final_state': eng.psi,
    }

    if verbose:
        print(f"\nTime evolution complete!")
        print(f"Final time: t = {times[-1]:.2f}")
        print(f"Final double occupancy: D = {double_occs[-1]:.6f}")
        print(f"Max entanglement entropy: S = {np.max(entanglement_entropies[-1]):.4f}")

    return results


def plot_time_evolution(
    results: Dict,
    save_path: Optional[str] = None
):
    """
    绘制时间演化结果

    参数:
        results: run_tebd_evolution返回的结果
        save_path: 保存路径
    """
    times = results['times']

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # 能量 vs 时间
    axes[0, 0].plot(times, results['energies'], linewidth=2)
    axes[0, 0].set_xlabel('Time (ħ/t)', fontsize=12)
    axes[0, 0].set_ylabel('Energy', fontsize=12)
    axes[0, 0].set_title('Energy Evolution', fontsize=14)
    axes[0, 0].grid(True, alpha=0.3)

    # 双占据数 vs 时间
    axes[0, 1].plot(times, results['double_occupancy'], color='red', linewidth=2)
    axes[0, 1].set_xlabel('Time (ħ/t)', fontsize=12)
    axes[0, 1].set_ylabel('⟨n↑n↓⟩', fontsize=12)
    axes[0, 1].set_title('Double Occupancy Evolution', fontsize=14)
    axes[0, 1].grid(True, alpha=0.3)

    # 纠缠熵 vs 时间
    S_max = [np.max(S) for S in results['entanglement_entropy']]
    axes[1, 0].plot(times, S_max, color='green', linewidth=2)
    axes[1, 0].set_xlabel('Time (ħ/t)', fontsize=12)
    axes[1, 0].set_ylabel('Max Entanglement Entropy', fontsize=12)
    axes[1, 0].set_title('Entanglement Growth', fontsize=14)
    axes[1, 0].grid(True, alpha=0.3)

    # 键维度 vs 时间
    chi_max_time = [np.max(chi) for chi in results['bond_dimensions']]
    axes[1, 1].plot(times, chi_max_time, color='purple', linewidth=2)
    axes[1, 1].set_xlabel('Time (ħ/t)', fontsize=12)
    axes[1, 1].set_ylabel('Max Bond Dimension', fontsize=12)
    axes[1, 1].set_title('Bond Dimension Growth', fontsize=14)
    axes[1, 1].grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        print(f"Plot saved to {save_path}")

    plt.show()


def analyze_relaxation(
    times: np.ndarray,
    observable: np.ndarray,
    save_plot: bool = True
) -> Dict:
    """
    分析弛豫动力学

    拟合指数衰减：O(t) = O_∞ + A * exp(-t/τ)

    参数:
        times: 时间数组
        observable: 可观测量数组
        save_plot: 是否保存图像

    返回:
        fit_params: 拟合参数
    """
    from scipy.optimize import curve_fit

    def exp_decay(t, O_inf, A, tau):
        return O_inf + A * np.exp(-t / tau)

    # 拟合（使用后半段数据）
    mid_idx = len(times) // 3
    try:
        popt, pcov = curve_fit(
            exp_decay,
            times[mid_idx:],
            observable[mid_idx:],
            p0=[observable[-1], observable[0] - observable[-1], 5.0],
            maxfev=5000
        )

        O_inf, A, tau = popt
        perr = np.sqrt(np.diag(pcov))

        print(f"\nRelaxation Analysis:")
        print(f"  Equilibrium value: O_∞ = {O_inf:.6f} ± {perr[0]:.6f}")
        print(f"  Amplitude: A = {A:.6f} ± {perr[1]:.6f}")
        print(f"  Relaxation time: τ = {tau:.4f} ± {perr[2]:.4f}")

        if save_plot:
            plt.figure(figsize=(10, 6))
            plt.plot(times, observable, 'o', label='Data', markersize=4)
            plt.plot(times[mid_idx:], exp_decay(times[mid_idx:], *popt), '--',
                    label=f'Fit: τ = {tau:.2f}', linewidth=2, color='red')
            plt.xlabel('Time (ħ/t)', fontsize=14)
            plt.ylabel('Observable', fontsize=14)
            plt.title('Relaxation Dynamics', fontsize=16)
            plt.legend(fontsize=12)
            plt.grid(True, alpha=0.3)
            plt.tight_layout()
            plt.savefig('results/relaxation_fit.png', dpi=300)
            plt.show()

        return {
            'O_infinity': O_inf,
            'amplitude': A,
            'tau': tau,
            'errors': perr,
        }

    except Exception as e:
        print(f"Fitting failed: {e}")
        return None


def main():
    """主函数示例"""

    import os
    os.makedirs('results', exist_ok=True)

    print("Time-Evolving Block Decimation (TEBD) Simulation\n")

    if not TENPY_AVAILABLE:
        print("TeNPy is not installed. Please install it to run this module.")
        return

    # 参数设置
    L = 40            # 链长（小系统以节省时间）
    U_initial = 8.0   # Mott相
    U_final = 2.0     # 金属相
    t = 1.0
    t_max = 10.0      # 演化时间
    dt = 0.05         # 时间步长

    # 准备初态
    psi0, _ = prepare_initial_state(L, U_initial, t, filling=1.0, chi_max=200)

    # 时间演化
    print(f"\nQuantum quench: U/t = {U_initial/t:.1f} → {U_final/t:.1f}")
    results = run_tebd_evolution(
        psi0, U_final, t, t_max, dt,
        chi_max=200,
        measure_every=1,
        verbose=True
    )

    # 绘制结果
    plot_time_evolution(results, save_path='results/time_evolution.png')

    # 分析弛豫
    analyze_relaxation(
        results['times'],
        results['double_occupancy'],
        save_plot=True
    )

    print("\nTEBD simulation complete!")


if __name__ == "__main__":
    main()
