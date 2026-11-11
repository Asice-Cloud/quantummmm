# 动力学推导入口

组会汇报见[动力学几何解释与两种方法](dynamics_geometry_report.md)，含三张图。详细推导见[从文献思想到可控动力学相位](phase_control_derivation.md)，模型和误差文档仅用于补充细节。

正文依次处理：文献及符号对应、模型与投影、三段矩阵、进动与相位干涉、具体相位协议、级数构造、等价证明及适用范围。当前结果为

$$
D(w)=F_f e^{-i\Gamma(w)Z},\qquad
\Gamma(w)=\phi_1+\alpha_3+n\pi+\frac{E_1w}{\hbar},\qquad
\delta_n=(16n^2-1)^{-1/2}.
$$

这是领先低能模型内的解析结论，$F_f$ 为固定旋转；具体参数下的辅助误差需要核验。

- [模型与低能投影](../read/dynamics.md)
- [误差与适用范围](../read/error_bounds.md)
- [文献与符号对应](literature.md)
- [进动与整圈返回图](figures/fastquad_mechanism.pdf)
- [同一波形的闭式与级数对照图](figures/report_series_equivalence.pdf)

`data/` 和其余结果图保存历史计算。当前阅读入口只引用与上述主线直接相关的推导和图示。
