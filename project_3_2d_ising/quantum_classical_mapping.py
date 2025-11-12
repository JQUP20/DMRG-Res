"""
Quantum-Classical Mapping for 2D Ising Model
2D经典伊辛模型到1D量子系统的映射
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import Tuple, Dict
from scipy.sparse import kron, eye, csr_matrix
from scipy.sparse.linalg import eigsh


def pauli_matrices() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    返回泡利矩阵

    返回:
        sigma_x, sigma_y, sigma_z: 泡利矩阵
    """
    sigma_x = np.array([[0, 1], [1, 0]], dtype=complex)
    sigma_y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sigma_z = np.array([[1, 0], [0, -1]], dtype=complex)

    return sigma_x, sigma_y, sigma_z


def build_transfer_matrix(
    Lx: int,
    T: float,
    J: float = 1.0,
    h: float = 0.0
) -> np.ndarray:
    """
    构建2D伊辛模型的传递矩阵

    传递矩阵描述相邻两行自旋配置之间的权重。

    参数:
        Lx: 横向系统尺寸
        T: 温度
        J: 耦合常数
        h: 外磁场

    返回:
        T_matrix: 传递矩阵 (2^Lx × 2^Lx)
    """
    beta = 1.0 / T

    # 对于小系统，可以显式构建传递矩阵
    if Lx > 10:
        print(f"Warning: Transfer matrix dimension 2^{Lx} = {2**Lx} is very large!")
        print("Consider using sparse matrix or MPS representation")

    # 传递矩阵元素
    # T[s, s'] = exp(K * Σᵢ sᵢ s'ᵢ + K * Σᵢ sᵢ sᵢ₊₁)

    K = beta * J  # 约化耦合常数

    dim = 2 ** Lx  # 希尔伯特空间维度
    T_matrix = np.zeros((dim, dim), dtype=float)

    # 遍历所有自旋配置
    for s in range(dim):
        spins_s = [(s >> i) & 1 for i in range(Lx)]  # 配置s的自旋
        spins_s = [2 * spin - 1 for spin in spins_s]  # 转换为±1

        for s_prime in range(dim):
            spins_sp = [(s_prime >> i) & 1 for i in range(Lx)]
            spins_sp = [2 * spin - 1 for spin in spins_sp]

            # 计算传递矩阵元素
            # 行内相互作用
            E_row = -J * sum(spins_s[i] * spins_s[(i+1) % Lx] for i in range(Lx))

            # 行间相互作用
            E_col = -J * sum(spins_s[i] * spins_sp[i] for i in range(Lx))

            # 磁场项
            E_field = -h * sum(spins_s)

            T_matrix[s, s_prime] = np.exp(-beta * (E_row + E_col + E_field))

    return T_matrix


def compute_free_energy_exact(
    Lx: int,
    Ly: int,
    T: float,
    J: float = 1.0
) -> float:
    """
    使用传递矩阵精确计算自由能（小系统）

    参数:
        Lx: 横向尺寸
        Ly: 纵向尺寸
        T: 温度
        J: 耦合常数

    返回:
        free_energy: 每格点的自由能
    """
    if Lx > 10:
        raise ValueError("System too large for exact calculation")

    # 构建传递矩阵
    T_matrix = build_transfer_matrix(Lx, T, J)

    # 计算最大本征值
    eigenvalues = np.linalg.eigvals(T_matrix)
    lambda_max = np.max(np.abs(eigenvalues))

    # 配分函数 Z = Tr[T^Ly] ≈ λ_max^Ly (Ly → ∞)
    # 自由能密度 f = -(1/β) * ln(λ_max) / Lx
    f = -T * np.log(lambda_max) / Lx

    return f


def onsager_exact_free_energy(T: float, J: float = 1.0) -> float:
    """
    Onsager精确解的自由能（无磁场，热力学极限）

    参数:
        T: 温度
        J: 耦合常数

    返回:
        f: 每格点的自由能
    """
    beta = 1.0 / T
    K = beta * J

    # Onsager公式
    # f = -J * [coth(2K) + (2/π) ∫₀^π dθ ln(cosh²(2K) - sinh(2K)cos(θ))]

    # 数值积分
    from scipy.integrate import quad

    def integrand(theta):
        return np.log(np.cosh(2*K)**2 - np.sinh(2*K) * np.cos(theta))

    integral, _ = quad(integrand, 0, np.pi)

    f = -J * (1.0 / np.tanh(2*K) + (2.0 / np.pi) * integral)

    return f


def critical_temperature(J: float = 1.0) -> float:
    """
    返回Onsager临界温度

    T_c = 2J / ln(1 + sqrt(2))

    参数:
        J: 耦合常数

    返回:
        T_c: 临界温度
    """
    T_c = 2.0 * J / np.log(1.0 + np.sqrt(2))
    return T_c


def effective_quantum_hamiltonian(
    Lx: int,
    T: float,
    J: float = 1.0
) -> np.ndarray:
    """
    构建有效1D横场伊辛模型哈密顿量

    H_eff = -J_eff Σᵢ σᶻᵢ σᶻᵢ₊₁ - h_eff Σᵢ σˣᵢ

    参数:
        Lx: 链长
        T: 对应的温度
        J: 耦合常数

    返回:
        H: 哈密顿量矩阵
    """
    sigma_x, _, sigma_z = pauli_matrices()

    # 映射关系：传递矩阵本征值问题 → 哈密顿量基态
    # T = exp(-H_eff)
    # 因此需要：H_eff = -ln(T)

    # 这里使用等价形式：横场伊辛模型
    # 横场强度与温度的关系
    beta = 1.0 / T
    K = beta * J

    # 近似映射
    J_eff = J
    h_eff = -T * np.log(np.tanh(K))  # 简化公式

    # 构建哈密顿量
    dim = 2 ** Lx
    H = np.zeros((dim, dim), dtype=complex)

    # Ising相互作用项：σᶻᵢ σᶻᵢ₊₁
    for i in range(Lx):
        # 单粒子算符的张量积
        op = np.eye(1)
        for j in range(Lx):
            if j == i or j == (i + 1) % Lx:
                op = np.kron(op, sigma_z)
            else:
                op = np.kron(op, np.eye(2))

        H += -J_eff * op

    # 横场项：σˣᵢ
    for i in range(Lx):
        op = np.eye(1)
        for j in range(Lx):
            if j == i:
                op = np.kron(op, sigma_x)
            else:
                op = np.kron(op, np.eye(2))

        H += -h_eff * op

    return H


def compare_with_exact_solution(
    Lx: int = 8,
    T_values: np.ndarray = None,
    J: float = 1.0
) -> None:
    """
    比较传递矩阵结果与Onsager精确解

    参数:
        Lx: 系统尺寸
        T_values: 温度数组
        J: 耦合常数
    """
    if T_values is None:
        T_c = critical_temperature(J)
        T_values = np.linspace(0.5 * T_c, 2.0 * T_c, 50)

    # 传递矩阵结果
    f_transfer = []
    for T in T_values:
        f = compute_free_energy_exact(Lx, Ly=100, T=T, J=J)
        f_transfer.append(f)

    # Onsager精确解
    f_exact = [onsager_exact_free_energy(T, J) for T in T_values]

    # 绘图
    T_c = critical_temperature(J)

    plt.figure(figsize=(10, 6))
    plt.plot(T_values/T_c, f_transfer, 'o-', label=f'Transfer Matrix (Lx={Lx})', markersize=4)
    plt.plot(T_values/T_c, f_exact, 'r--', label='Onsager Exact', linewidth=2)
    plt.axvline(x=1.0, color='gray', linestyle=':', label='$T_c$')
    plt.xlabel('$T / T_c$', fontsize=14)
    plt.ylabel('Free Energy per Site', fontsize=14)
    plt.title('2D Ising Model: Free Energy', fontsize=16)
    plt.legend(fontsize=12)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig('results/free_energy_comparison.png', dpi=300)
    plt.show()

    print(f"\nComparison with exact solution:")
    print(f"Critical temperature: T_c = {T_c:.4f}")
    print(f"Max relative error: {np.max(np.abs(np.array(f_transfer) - np.array(f_exact)) / np.abs(f_exact)):.4%}")


def main():
    """主函数示例"""

    import os
    os.makedirs('results', exist_ok=True)

    print("Quantum-Classical Mapping for 2D Ising Model\n")

    # 示例1：构建传递矩阵
    print("Example 1: Transfer matrix construction")
    Lx = 6
    T = 2.5
    T_matrix = build_transfer_matrix(Lx, T)
    print(f"Transfer matrix dimension: {T_matrix.shape}")
    print(f"Max eigenvalue: {np.max(np.abs(np.linalg.eigvals(T_matrix))):.6f}")

    # 示例2：计算自由能
    print("\nExample 2: Free energy calculation")
    T_c = critical_temperature()
    print(f"Critical temperature: T_c = {T_c:.4f}")

    f_low = compute_free_energy_exact(Lx, 50, T=0.5*T_c)
    f_high = compute_free_energy_exact(Lx, 50, T=2.0*T_c)
    print(f"Free energy (T=0.5T_c): {f_low:.6f}")
    print(f"Free energy (T=2.0T_c): {f_high:.6f}")

    # 示例3：与精确解比较
    print("\nExample 3: Comparison with Onsager exact solution")
    compare_with_exact_solution(Lx=8)

    print("\nQuantum-classical mapping analysis complete!")


if __name__ == "__main__":
    main()
