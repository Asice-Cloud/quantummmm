# Majorana 编织的固定轴脉冲与动力学相位

**本次组会**从一条门控波形出发，给出三段校准解，用三幅图解释同一波形上弱隧穿峰值漂移 ±1% 的几何效应。[完整汇报稿](slides/waveform_and_ratio_drift.md) · [变比值的三幅图](slides/waveform_and_ratio_drift.md#ratio-geometry)

上次组会的固定轴条件与有序级数见[固定轴进动与相位](slides/dynamics_geometry_report.md)。

给定器件的杂化能 $E_1$ 和弱隧穿峰值，可以为 PRB 111 的三段联动路径生成一条门控波形。在校准点，第二段进动一圈，第一、三段留下可计算的相对相位。三段按相同物理段长播放同一包络，标定参数与一圈条件确定这个相位。实验可实现性取决于这条波形能否在片上耦合中重现。以下解析预测采用二维低能模型，忽略向辅助激发态的跃迁。[模型与适用条件](theory/phase_control_derivation.md#model)

<a id="waveform"></a>

## 1. 从器件参数得到三段脉冲

用 $C$ 表示强耦合能标，$E_1>0$ 表示固定杂化能，$\eta_0=\max_t\lvert t_1(t)\rvert$ 表示标定时的弱隧穿峰值。二者的比值 $r_0=\eta_0/E_1$ 决定波形形状。选用一圈返回的设计，每段都用同一个从 0 升至 1 的包络 $u$，在各段起点重新计时。表中是目标耦合幅度，$d$ 为量子点失谐。

| 段 | $d$ | $\lvert t_2\rvert$ | $\lvert t_3\rvert$ | $\lvert t_1\rvert$ |
|---|---|---|---|---|
| I | $C(1-u)$ | $Cu$ | $0$ | $\eta_0u$ |
| II | $0$ | $C(1-u)$ | $Cu$ | $\eta_0(1-u)$ |
| III | $Cu$ | $0$ | $C(1-u)$ | $0$ |

**包络由第二段确定。** 其低能有效场从 $+Z$ 转向 $+Y$。记方向角为 $\beta$、正能量为 $\epsilon$，要求 $\hbar\dot\beta/(2\epsilon)=\delta_0=1/\sqrt{15}$。在跟随能量方向的标架中，这给出固定轴上的一圈进动。对每个门控进度积分即可得到到达时刻，反向查表即得 $u(t)$ 和第二段时长 $T_2$。同一张表也可以用线性斜坡加正弦谐波合成，第 $n$ 项的频率为 $n/(2T_2)$。[波形与系数](theory/fixed_axis_waveform.md#time-harmonics) · [按采样率生成波形](theory/fixed_axis_waveform.md#sampled-pulse)

![等能量校准点的第二段门控包络与各通道幅度](figures/gate_waveform_001.png)

图中取 $E_1=\eta_0=0.01C$。示例表给出时间和目标耦合，可用器件标定的栅压—耦合关系换算为各路电压。[示例参数和单位](theory/gate_waveform_001.md) · [2001 点波形表](data/gate_waveform_001.csv)

<a id="waveform-feasibility"></a>

### 这条波形能否在实验上生成？

三段采用同一包络、同一物理段长 $T$。校准点 $r_0=1$ 的一圈解给出 $T=3.44707\,\hbar/E_1$。下表比较同一形状在三种能量标度下的播放要求。$f_N=N/(2T)$ 是第 $N$ 个合成分量的频率；片上线形还取决于通道的幅相响应以及段间边沿。

| 能量标度 | 每段时长 $T$ | 前 4 项的最高分量 | 前 16 项的最高分量 |
|---|---:|---:|---:|
| 现有采样表示例 $E_1/h=10$ MHz | 54.86 ns | 36.5 MHz | 146 MHz |
| PRB 111 正文的 $E_1=0.001$ meV | 2.27 ns | 0.882 GHz | 3.53 GHz |
| PRB 111 图 1(d) 图注的 $E_1=0.01$ meV | 0.227 ns | 8.82 GHz | 35.3 GHz |

后两行是将原文能量代入我们的固定轴协议所得的要求。原文使用余弦协议。前 4 项与前 16 项在理想连续播放下给出的第二段最大轴偏角分别约为 $4.09^\circ$ 和 $1.45^\circ$。在 54.86 ns 的例子中已有按 2 GSa/s 生成的 110 点耦合表，理想采样保持对应 55.0 ns。这属于波形生成和离散播放的计算检验。[原文参数](../arts/prb111.pdf) · [采样表示例](data/gate_waveform_r1_2Gsps.csv) · [截断误差](theory/fixed_axis_waveform.md#few-harmonics)

**实验证据支持到的程度。** Kandel 等在半导体量子点链中同步升高和降低两条交换耦合，给出了互补门控的先例。Zatelli 等在耦合的最小 Kitaev 链中使用多栅脉冲并报告了 25 ns 斜坡。这些结果支持几十纳秒尺度的门控可行性。要确认本模型中三段的目标耦合幅度，还缺目标器件在相关频率下的栅压—耦合标定、各门线幅相响应和串扰数据。特别是 0.227 ns 的参数点，已有的几十纳秒斜坡演示不足以确认其片上可实现性。[量子点互补耦合实验](https://arxiv.org/abs/2007.03869) · [耦合最小 Kitaev 链时域实验，预印本](https://arxiv.org/abs/2607.09511)

<a id="fixed-axis"></a>

## 2. 同一波形等时播放时的动力学相位

令 $X,Y,Z$ 为平行输运低能基底中的 Pauli 矩阵。校准点的三段传播分别为

$$
D_1=e^{-i\phi_1Z},\qquad D_2=-F_f,\qquad
D_3=e^{-i\alpha_3Y},\qquad F_f=e^{i\pi X/4}.
$$

$F_f$ 将输入的 $Z$ 轴转到输出的 $Y$ 轴，因此第一、三段的有符号转角能在同一对输出分支上相加。三段动力学为 $D=-F_f e^{-i(\phi_1+\alpha_3)Z}$，相对相位取 $\varphi_{\rm rel}=2(\phi_1+\alpha_3)$，按 $2\pi$ 等价。回到固定起点基底的完整编织门还要从左乘几何返回矩阵 $B$。[三段合成](theory/phase_control_derivation.md#phase-control)

**三段等时。** 取 $T_1=T_2=T_3=T$。第三段的弱隧穿已关闭，$\alpha_3=E_1T/\hbar$。第一段的弱隧穿和杂化能贡献符号相反的相位。以 $\langle\cdot\rangle_t$ 表示对整段波形的时间平均，$q(u)=\sqrt{(1-u)^2+u^2}$，则

$$
\frac{\phi_1}{\alpha_3}
=r_0\left\langle\frac{u^2}{q(u)}\right\rangle_t
-\left\langle\frac{1-u}{q(u)}\right\rangle_t .
$$

这两个平均可直接从等时间隔的波形表求出。对任意正的 $\eta_0/E_1$，把相应的固定轴时钟代入即可得到三段在每个门控进度处的传播及整圈末端矩阵。[相位积分](theory/phase_control_derivation.md#shared-envelope) · [保留两种能量的符号解](theory/phase_control_derivation.md#symbolic-fixed-axis)

在 $r_0=1$ 的一圈固定轴波形上，第一段先沿 $-Z$ 转动，在该段约 $75.82\%$ 处反向，末端相位参数为 $\phi_1\simeq-1.360806$。第三段给出 $\alpha_3\simeq3.447067$。两者经第二段的末端旋转相接，得到 $D\simeq-F_f e^{-i\,2.086261 Z}$。这些数值使用完整固定轴波形。[代入波形后的三段动力学](theory/phase_control_derivation.md#evaluated-fixed-axis)

对 $0.1\le r\le10$ 的每个比值重新校准固定轴，第二段始终返回 $-F_f$。第一段的净相位在 $r\simeq1.42364$ 变号，三段末端相对相位在扫描中从 $0.6040$ rad 增至 $38.8127$ rad。[逐比值校准的三段扫描、两幅图与数据](research/calibrated_ratio_scan.md)

<a id="robustness"></a>

## 3. 已验证的范围与器件容差

| 比较条件 | 已有结果 |
|---|---|
| 锁定理想波形和时长，固定 $E_1$，实际峰值变为 $\eta$ | 令 $r=\eta/E_1$。第一段相位随 $r$ 线性变化，第三段相位相同。第二段的轴随时间偏转。在一圈校准点附近，逻辑 $+Z$ 输入落入校准正交输出的概率是 $O((r/r_0-1)^2)$。[变轴的几何机制](research/fixed_E_ratio_dynamics.md#ellipse-geometry) · [末端布居系数](research/fixed_E_ratio_dynamics.md#local-stability) |
| 校准点 $r_0=1$，用有限谐波合成波形 | 前 4 项和前 16 项对应的全程最大进动轴偏角约为 $4.09^\circ$ 和 $1.45^\circ$。此指标衡量第二段的瞬时转轴。[谐波截断结果](theory/fixed_axis_waveform.md#few-harmonics) |

### 推导与文献

- 固定轴条件、Bloch 球上的进动和完整传播的有序级数证明。[几何解释](theory/phase_control_derivation.md#literature) · [级数核验](theory/phase_control_derivation.md#series-proof)
- 椭圆积分给出时间与门控进度的关系，广义贝塞尔函数解释波形谐波的组合。[波形的数学推导](theory/fixed_axis_waveform.md#elliptic-clock) · [贝塞尔表示](theory/fixed_axis_waveform.md#bessel-coefficients)
- PRB 111 原文的余弦协议、固定轴方法的来源与量子点波形实验依据。[原协议对照](theory/prb111_cosine.md) · [固定轴方法的文献来源](theory/literature.md) · [量子点互补门控实验](https://arxiv.org/abs/2007.03869)
