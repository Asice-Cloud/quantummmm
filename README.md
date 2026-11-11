# Majorana 动力学相位控制

当前主线：**用文献的常 $\delta$ 思想推导可调相位，用有序级数证明完整矩阵一致。**

组会汇报先读[动力学几何与两种方法](dynamic/dynamics_geometry_report.md)。完整论证见[研究正文](dynamic/phase_control_derivation.md)，其余两篇作为细节补充：

| 文档 | 内容 |
|---|---|
| [汇报文档](dynamic/dynamics_geometry_report.md) | 动力学的几何解释、文献常 $\delta$ 解、级数等价证明与三图 |
| [完整文档](dynamic/phase_control_derivation.md) | 从文献思想到动力学机制、具体相位协议及级数等价证明 |
| [模型与低能投影](read/dynamics.md) | 两个保留态、连续基底、三段哈密顿量与几何返回 |
| [误差与适用范围](read/error_bounds.md) | 辅助间隙和速度、累计误差、矩阵核验与级数截断 |

[文献与符号对应](dynamic/literature.md) · [原始论文库](arts/README.md) · [原模型记录](model.md)

正文包含平行输运、弱耦合投影与固定轴进动三图。代码和已有计算数据保留在 `read/code/`、`read/data/`、`dynamic/data/`；这些历史计算不自动构成当前常 $\delta_n$ 协议的数值验证。原始截面图为 [solution.png](solution.png)。
