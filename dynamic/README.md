# 动力学推导入口

组会汇报见[动力学结果汇报：从固定轴进动到可调相位](dynamics_geometry_report.md)，按三段矩阵与级数、常 delta 控制条件、Bloch 几何、级数全阶和、末端可调相位展开，符号在使用处解释，配两张静态结果图。完整论证见[从文献思想到可控动力学相位](phase_control_derivation.md)。

投影版为 [15 页幻灯片 PDF](slides/dynamics_slides.pdf)（[TeX 源码](slides/main.tex)、[Overleaf 工程包](slides/dynamics_overleaf.zip)、[编译说明](slides/README.md)），按汇报正文的五部分顺序制作，已使用 XeLaTeX 编译检查。

正文依次处理：文献及符号对应、模型与投影、三段矩阵、进动与相位干涉、具体相位协议、级数构造、等价证明及适用范围。当前结果为

$$
D=D_3D_2D_1=F_f e^{-i\Gamma Z},\qquad
\Gamma=\phi_1(T_1)+\frac{E_1T_3}{\hbar}+n\pi,\qquad
\delta_n=(16n^2-1)^{-1/2}.
$$

这是原三段过程在领先低能模型内的解析结论，$F_f$ 为固定旋转。固定前两段后，可在适用范围内通过第三段时长 $T_3$ 调节相位，无需追加等待；具体参数下的辅助误差需要核验。

- [固定轴波形：精确求解、存在唯一性、椭圆积分与 LR 不变量](fixed_axis_waveform.md)：给出一般能量比下的波形方程及单调反函数，证明时间函数非初等，并说明同一约束怎样从 LR 不变量得到。
- [模型与低能投影](../read/dynamics.md)
- [误差与适用范围](../read/error_bounds.md)
- [文献与符号对应](literature.md)
- [汇报主图：静态 Bloch 轨迹与累计相位](figures/constant_delta_geometry.pdf)
- [三维进动与相位同步动图](figures/precession_phase_3d.gif)（[可拖动视频](figures/precession_phase_3d.mp4)；[二维俯视版](figures/precession_phase_animation.gif)）
- [进动与整圈返回图](figures/fastquad_mechanism.pdf)
- [同一波形的闭式与级数对照图](figures/report_series_equivalence.pdf)

`data/` 和其余结果图保存历史计算。当前阅读入口只引用与上述主线直接相关的推导和图示。
