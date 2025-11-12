"""
DMRG Helper Functions
通用DMRG辅助函数
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import List, Dict, Tuple, Optional
from scipy.optimize import curve_fit


def finite_size_extrapolation(
    L_values: np.ndarray,
    observables: np.ndarray,
    fit_function: str = 'linear'
) -> Tuple[float, float]:
    """
    有限尺寸外推

    参数:
        L_values: 系统尺寸数组
        observables: 可观测量数组
        fit_function: 拟合函数类型 ('linear', 'exponential', 'power')

    返回:
        O_inf: 外推到L→∞的值
        error: 拟合误差
    """
    x = 1.0 / L_values  # 使用1/L作为自变量

    if fit_function == 'linear':
        # O(L) = O_∞ + a/L
        def func(x, O_inf, a):
            return O_inf + a * x

        p0 = [observables[-1], 1.0]

    elif fit_function == 'exponential':
        # O(L) = O_∞ + a*exp(-b*L)
        def func(x, O_inf, a, b):
            return O_inf + a * np.exp(-b / x)

        p0 = [observables[-1], 1.0, 1.0]

    elif fit_function == 'power':
        # O(L) = O_∞ + a*L^(-b)
        def func(x, O_inf, a, b):
            return O_inf + a * (x ** b)

        p0 = [observables[-1], 1.0, 1.0]

    else:
        raise ValueError(f"Unknown fit function: {fit_function}")

    try:
        popt, pcov = curve_fit(func, x, observables, p0=p0)
        O_inf = popt[0]
        error = np.sqrt(pcov[0, 0])

        # 绘图
        plt.figure(figsize=(8, 6))
        plt.plot(x, observables, 'o', markersize=8, label='Data')

        x_fit = np.linspace(0, max(x), 100)
        plt.plot(x_fit, func(x_fit, *popt), '--', linewidth=2,
                label=f'Fit: O∞ = {O_inf:.6f}')

        plt.xlabel('1/L', fontsize=14)
        plt.ylabel('Observable', fontsize=14)
        plt.title('Finite-Size Extrapolation', fontsize=16)
        plt.legend(fontsize=12)
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.show()

        print(f"Extrapolated value: O∞ = {O_inf:.8f} ± {error:.8f}")

        return O_inf, error

    except Exception as e:
        print(f"Fitting failed: {e}")
        return np.nan, np.nan


def calculate_correlation_length(
    distances: np.ndarray,
    correlations: np.ndarray,
    plot: bool = True
) -> float:
    """
    从关联函数提取关联长度

    C(r) ~ exp(-r/ξ)

    参数:
        distances: 距离数组
        correlations: 关联函数值
        plot: 是否绘图

    返回:
        xi: 关联长度
    """
    # 取对数
    log_corr = np.log(np.abs(correlations))

    # 线性拟合
    def linear_func(r, log_C0, xi_inv):
        return log_C0 - r * xi_inv

    try:
        popt, _ = curve_fit(linear_func, distances, log_corr)
        log_C0, xi_inv = popt
        xi = 1.0 / xi_inv

        if plot:
            plt.figure(figsize=(10, 6))

            plt.subplot(1, 2, 1)
            plt.plot(distances, correlations, 'o-', markersize=6)
            plt.xlabel('Distance r', fontsize=12)
            plt.ylabel('C(r)', fontsize=12)
            plt.title('Correlation Function', fontsize=14)
            plt.grid(True, alpha=0.3)

            plt.subplot(1, 2, 2)
            plt.plot(distances, log_corr, 'o', markersize=6, label='Data')
            plt.plot(distances, linear_func(distances, *popt), '--',
                    linewidth=2, label=f'Fit: ξ = {xi:.2f}')
            plt.xlabel('Distance r', fontsize=12)
            plt.ylabel('ln|C(r)|', fontsize=12)
            plt.title('Log Correlation', fontsize=14)
            plt.legend(fontsize=12)
            plt.grid(True, alpha=0.3)

            plt.tight_layout()
            plt.show()

        print(f"Correlation length: ξ = {xi:.4f}")

        return xi

    except Exception as e:
        print(f"Fitting failed: {e}")
        return np.nan


def critical_scaling_analysis(
    L_values: List[int],
    T_values: np.ndarray,
    observables: np.ndarray,
    T_c_guess: float,
    beta_over_nu: float = 0.125
) -> Dict:
    """
    临界标度分析（数据塌缩）

    O(T, L) = L^(-β/ν) f((T-T_c)*L^(1/ν))

    参数:
        L_values: 系统尺寸列表
        T_values: 温度数组（每个L对应一个）
        observables: 可观测量（每个L对应一个数组）
        T_c_guess: 临界温度初猜
        beta_over_nu: 临界指数比

    返回:
        results: 包含T_c和标度曲线的字典
    """
    # 简化版本：绘制标度后的曲线
    plt.figure(figsize=(10, 6))

    colors = plt.cm.viridis(np.linspace(0, 1, len(L_values)))

    for i, L in enumerate(L_values):
        # 标度变量
        x_scaled = (T_values - T_c_guess) * L
        y_scaled = observables[i] * (L ** beta_over_nu)

        plt.plot(x_scaled, y_scaled, 'o-', color=colors[i],
                label=f'L = {L}', markersize=4)

    plt.xlabel('$(T - T_c) L^{1/\\nu}$', fontsize=14)
    plt.ylabel('$O(T,L) L^{\\beta/\\nu}$', fontsize=14)
    plt.title(f'Critical Scaling (T_c = {T_c_guess:.4f})', fontsize=16)
    plt.legend(fontsize=10)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()

    return {
        'T_c': T_c_guess,
        'beta_over_nu': beta_over_nu,
    }


def plot_entanglement_spectrum(
    singular_values: np.ndarray,
    title: str = 'Entanglement Spectrum',
    save_path: Optional[str] = None
):
    """
    绘制纠缠谱

    参数:
        singular_values: 奇异值数组
        title: 图标题
        save_path: 保存路径
    """
    # 转换为纠缠谱
    entanglement_energies = -2 * np.log(singular_values[singular_values > 1e-15])

    plt.figure(figsize=(10, 6))

    plt.subplot(1, 2, 1)
    plt.semilogy(range(len(singular_values)), singular_values, 'o-', markersize=6)
    plt.xlabel('Index', fontsize=12)
    plt.ylabel('Singular Value', fontsize=12)
    plt.title('Singular Values', fontsize=14)
    plt.grid(True, alpha=0.3)

    plt.subplot(1, 2, 2)
    plt.plot(range(len(entanglement_energies)), entanglement_energies, 'o-',
            markersize=6, color='red')
    plt.xlabel('Index', fontsize=12)
    plt.ylabel('Entanglement Energy', fontsize=12)
    plt.title('Entanglement Spectrum', fontsize=14)
    plt.grid(True, alpha=0.3)

    plt.suptitle(title, fontsize=16)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        print(f"Plot saved to {save_path}")

    plt.show()


def save_data(
    filename: str,
    data: Dict,
    header: Optional[str] = None
):
    """
    保存数据到文件

    参数:
        filename: 文件名
        data: 数据字典
        header: 文件头（可选）
    """
    # 转换为numpy数组
    arrays = [np.array(v).flatten() for v in data.values()]

    # 检查长度一致性
    lengths = [len(arr) for arr in arrays]
    if len(set(lengths)) > 1:
        raise ValueError("All arrays must have the same length")

    # 组合数据
    combined = np.column_stack(arrays)

    # 生成头信息
    if header is None:
        header = ' '.join(data.keys())

    # 保存
    np.savetxt(filename, combined, header=header, fmt='%.10e')
    print(f"Data saved to {filename}")


def load_data(filename: str) -> np.ndarray:
    """
    从文件加载数据

    参数:
        filename: 文件名

    返回:
        data: 数据数组
    """
    data = np.loadtxt(filename)
    print(f"Data loaded from {filename}")
    return data


def benchmark_dmrg_performance(
    L_values: List[int],
    chi_values: List[int],
    run_function,
    **kwargs
) -> Dict:
    """
    DMRG性能基准测试

    参数:
        L_values: 系统尺寸列表
        chi_values: 键维度列表
        run_function: 运行DMRG的函数
        **kwargs: 传递给run_function的其他参数

    返回:
        results: 性能数据
    """
    import time

    results = {
        'L_values': [],
        'chi_values': [],
        'times': [],
        'energies': [],
        'accuracies': [],
    }

    for L in L_values:
        for chi in chi_values:
            print(f"Benchmarking L={L}, χ={chi}...")

            start_time = time.time()

            try:
                output = run_function(L=L, chi_max=chi, verbose=False, **kwargs)
                elapsed = time.time() - start_time

                results['L_values'].append(L)
                results['chi_values'].append(chi)
                results['times'].append(elapsed)
                results['energies'].append(output.get('energy', np.nan))
                results['accuracies'].append(output.get('truncation_error', np.nan))

                print(f"  Time: {elapsed:.2f}s, E = {output.get('energy', 'N/A')}")

            except Exception as e:
                print(f"  Failed: {e}")
                continue

    # 绘制性能图
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    for chi in chi_values:
        mask = np.array(results['chi_values']) == chi
        ax1.plot(np.array(results['L_values'])[mask],
                np.array(results['times'])[mask],
                'o-', label=f'χ = {chi}', markersize=6)

    ax1.set_xlabel('System Size L', fontsize=12)
    ax1.set_ylabel('Computation Time (s)', fontsize=12)
    ax1.set_title('DMRG Performance', fontsize=14)
    ax1.legend(fontsize=10)
    ax1.grid(True, alpha=0.3)
    ax1.set_yscale('log')

    for chi in chi_values:
        mask = np.array(results['chi_values']) == chi
        ax2.plot(np.array(results['L_values'])[mask],
                np.array(results['energies'])[mask],
                'o-', label=f'χ = {chi}', markersize=6)

    ax2.set_xlabel('System Size L', fontsize=12)
    ax2.set_ylabel('Ground State Energy', fontsize=12)
    ax2.set_title('Energy Convergence', fontsize=14)
    ax2.legend(fontsize=10)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('benchmark_results.png', dpi=300)
    plt.show()

    return results


# 常用物理常数
CONSTANTS = {
    'hbar': 1.0,          # 约化普朗克常数（设为1）
    'k_B': 1.0,           # 玻尔兹曼常数（设为1）
    'pauli_x': np.array([[0, 1], [1, 0]]),
    'pauli_y': np.array([[0, -1j], [1j, 0]]),
    'pauli_z': np.array([[1, 0], [0, -1]]),
}


if __name__ == "__main__":
    print("DMRG Helper Functions Module")
    print(f"Version: {__version__ if '__version__' in dir() else '1.0.0'}")
