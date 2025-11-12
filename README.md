# 密度矩阵重整化群（DMRG）研究项目

密度矩阵重整化群（Density Matrix Renormalization Group, DMRG）是研究一维和准一维强关联量子多体系统的核心数值方法，由Steven R. White于1992年提出。它通过迭代截断希尔伯特空间，精确计算低能态（如基态能量、纠缠熵、关联函数），在处理上千格点系统时远超精确对角化。

## 项目结构

本研究项目包含5个子项目，由入门到前沿，逐步深入DMRG方法及其应用：

### 项目2：Haldane相的SPT保护与边缘态 (中级，2-3个月)
**目录**: `project_2_haldane_spt/`

验证Symmetry-Protected Topological (SPT)相的边缘简并，研究自旋-1反铁磁海森堡链（AKLT态的精确模型）。

**关键内容**:
- 开放边界条件下的基态计算
- 四重简并的SPT边缘态观测
- 弦序参数计算
- SO(3)对称性破缺分析

### 项目3：二维经典伊辛模型的量子-经典映射 (进阶，3-4个月)
**目录**: `project_3_2d_ising/`

将2D经典伊辛模型映射为1D量子系统，用DMRG研究相变。

**关键内容**:
- Trotter分解实现
- 有效1D量子伊辛链构建
- 自由能、磁化率计算
- 有限尺寸标度分析

### 项目4：一维Hubbard模型的Mott绝缘体相变 (前沿，4-6个月)
**目录**: `project_4_hubbard_mott/`

研究电子强关联下的金属-绝缘体转变。

**关键内容**:
- U(1)×SU(2)对称性MPS
- 电荷间隙计算
- U-t相图绘制
- Luttinger液体参数计算

### 项目5：时间演化DMRG（tDMRG）与非平衡动力学 (前沿，6-12个月)
**目录**: `project_5_tdmrg_dynamics/`

研究量子猝灭（quench）后的实时演化。

**关键内容**:
- 时间演化块抽取（TEBD）实现
- Mott绝缘体到金属相的猝灭动力学
- 双占据数演化
- 纠缠熵增长（Page曲线验证）
- 光发射谱计算

## 安装依赖

```bash
# 创建虚拟环境
python -m venv venv
source venv/bin/activate  # Linux/Mac
# 或 venv\Scripts\activate  # Windows

# 安装依赖包
pip install -r requirements.txt
```

## 主要工具与资源

| 工具 | 用途 | 链接 |
|------|------|------|
| **TeNPy** | Python，易学，支持对称性 | [tenpy.readthedocs.io](https://tenpy.readthedocs.io) |
| **ITensor** | C++，高性能，张量网络 | [itensor.org](http://itensor.org) |
| **QuSpin** | 精确对角化，基准测试 | [quspin.github.io](https://quspin.github.io) |
| **NumPy/SciPy** | 基础数值计算 | [numpy.org](https://numpy.org) |

## 项目路线图

```mermaid
graph TD
    A[入门准备] --> B[项目2: Haldane相SPT边缘态]
    B --> C[项目3: 2D伊辛量子映射]
    C --> D[项目4: Hubbard Mott相变]
    D --> E[项目5: tDMRG非平衡动力学]

    style B fill:#90EE90
    style C fill:#FFD700
    style D fill:#FFA500
    style E fill:#FF6347
```

## 使用指南

每个子项目文件夹包含：
- `README.md`: 详细的项目说明和理论背景
- 实现代码（Python脚本）
- 示例输入参数
- 预期结果分析

建议按顺序完成各项目，每个项目结束后撰写组内报告或arXiv预印本。

## 通用工具

`utils/` 目录包含：
- `dmrg_helpers.py`: 通用DMRG辅助函数
- 数据可视化工具
- 结果分析脚本

## 计算资源建议

- **项目2-3**: 个人笔记本即可（8GB RAM）
- **项目4**: 推荐工作站（32GB RAM，多核CPU）
- **项目5**: 需HPC集群或GPU加速（至少64GB RAM）

## 学习资源

### 教材推荐
1. Schollwöck, U. "The density-matrix renormalization group in the age of matrix product states" - 经典综述
2. White, S.R. "Density matrix formulation for quantum renormalization groups" - 原始论文
3. Orús, R. "A practical introduction to tensor networks" - 张量网络入门

### 在线课程
- [Tensor Network School](https://tensornetwork.org/school/)
- [QuSpin Tutorials](https://quspin.github.io/QuSpin/Examples.html)

## 发表建议

- **项目2-3**: 组内报告或技术笔记
- **项目4**: Physical Review B或Journal of Physics
- **项目5**: Physical Review Letters或Nature Physics

## 贡献指南

欢迎改进和扩展本项目。请：
1. Fork本仓库
2. 创建功能分支
3. 提交Pull Request

## 许可证

MIT License

## 联系方式

如需讨论DMRG相关问题或合作研究，请联系项目维护者。

---

**最后更新**: 2025-11-12
