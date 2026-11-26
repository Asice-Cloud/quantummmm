# 固定波形下的变比值动力学

在 $r_0$ 处标定的脉冲使第二段绕固定轴进动。保持门控的归一化波形和三段时长，改变弱隧穿峰值后，能量轴仍从 $+Z$ 转到 $+Y$，但进动轴在途中倾斜。倾斜发生时已经积累的进动相位，决定各段偏转在末端怎样叠加。

## 1. 校准点与比较条件

在平行输运的二维低能空间中，以 $X,Y,Z$ 表示 Pauli 矩阵。固定杂化能 $E_1>0$，记 $\eta=\max_t|t_1(t)|$ 为弱隧穿峰值。校准时选定 $r_0=\eta_0/E_1>0$，在不同次运行之间改变 $\eta$，定义

$$
r=\eta/E_1,\qquad p=r/r_0,\qquad \varepsilon=p-1 .
$$

用校准能量轴的角度 $s=\beta_{r_0}(t)$ 标记同一物理时刻，$0\le s\le L=\pi/2$。校准时钟满足 $\hbar\dot s=2\delta_0\epsilon_0(t)$，其中 $\epsilon_0$ 是校准正能量。选择一圈返回，对应 $\delta_0=1/\sqrt{15}$。在这条时间表上，第二段的精确二维方程与校准解为

$$
\begin{aligned}
i\partial_s D_2(s;p)&=\frac{p\cos s\,Z+\sin s\,Y}{2\delta_0}D_2(s;p),\qquad D_2(0;p)=I,\\
D_{2,0}(s)&=e^{isX/2}e^{-2isN_0},\qquad N_0=(X+\sqrt{15}\,Z)/4 .
\end{aligned}
$$

对同一校准圈数，改变 $r_0$ 会改变角度到物理时间的映射，第二段按 $s$ 描述时只依赖 $p$。PRB 111 的余弦门控在两端速度为零、段内速度为正，对正的有限 $r$ 始终为变轴演化。分析原文波形须使用其自身的时间表。[固定轴时钟的构造](../theory/fixed_axis_waveform.md) · [余弦协议对照](../theory/prb111_cosine.md)

<a id="ellipse-geometry"></a>

## 2. 椭圆曲率决定进动轴

沿校准进度 $s$ 对第二段有效场的两个分量积分，去掉共同常数 $1/(2\delta_0)$，得到平面曲线

$$
(C_Z,C_Y)=(p\sin s,\,1-\cos s),\qquad 0\le s\le L=\pi/2.
$$

这是一段半轴为 $p,1$ 的椭圆弧。它的切向量 $(p\cos s,\sin s)$ 给出有效场，切线方向角 $\beta=\operatorname{atan2}(\sin s,p\cos s)$ 就是实际能量轴的方向。若要得到量子态的 Bloch 轨迹，还需指定输入并沿这条弧传播。这里借用了 Lehto–Suominen 对两态哈密顿量积分构造平面曲线的方法。Schmidt 的椭圆表示场矢量端点，本图的椭圆表示该场的积分。[Lehto–Suominen，第 2.2 节](https://arxiv.org/pdf/1501.03366) · [Schmidt 的椭圆驱动](../theory/literature.md#fixed-waveform-sources)

![不同校准比值下的辅助椭圆及曲率半径的一阶变化](../figures/ratio_ellipse_geometry.png)

左图三支箭头标出相同的场方向 $\beta=\pi/4$。右图表示 $p$ 增加一个小量时，每转过单位角度所走的弧长怎样变化。虚线是整个角区间的平均值，两块阴影给出相对该平均值的增减。

**对任意 $p>0$，一个标量就决定标架中的演化。** 设 $\ell$ 为图中椭圆的弧长，$\rho_p=d\ell/d\beta$ 为曲率半径。由 $d\ell/ds=\sqrt{p^2\cos^2s+\sin^2s}$ 和 $d\beta/ds=p/(p^2\cos^2s+\sin^2s)$ 得

$$
\rho_p(\beta)=\frac{p^2}{(\cos^2\beta+p^2\sin^2\beta)^{3/2}},\qquad
\boxed{\displaystyle i\frac{dV_p}{d\beta}
=\frac12\left[X+\frac{\rho_p(\beta)}{\delta_0}Z\right]V_p,\quad V_p(0)=I.}
$$

其中 $X\,d\beta/2$ 表示标架旋转，$Z\,d\ell/(2\delta_0)$ 表示动力学相位。传播由 $D_2(s;p)=e^{i\beta X/2}V_p(\beta)$ 给出。所有比值的场都转过同样的直角，区别在于每转一度对应多少弧长。$p=1$ 时 $\rho_1=1$，立即恢复固定轴。中途同一物理时刻须用各自的 $\beta(s;p)$。起点和终点的 $\beta$ 对所有 $p$ 相同。

**变轴一定经过校准轴一次。** 在随能量轴转动的坐标中，进动轴相对 $Z$ 的倾角满足 $\tan\vartheta_p=\delta_0/\rho_p$。等价地，沿同一物理时间表有 $\tan\vartheta_p(s)=\delta_0p/(p^2\cos^2s+\sin^2s)^{3/2}$。当 $p>1$，$\rho_p$ 从 $p^2$ 单调降至 $1/p$，进动轴从靠近 $Z$ 的一侧穿过校准轴。$p<1$ 时方向相反。对 $p\ne1$，交点由 $\rho_p=1$ 精确给出

$$
\sin^2\beta_*=\frac{p^{4/3}-1}{p^2-1},\qquad
\lim_{p\to1}\beta_*=\arcsin\sqrt{2/3}\simeq54.74^\circ .
$$

$p=1$ 时全段都沿校准轴。交点比较的是瞬时进动方向，两个量子态在该处仍可因先前积累不同而分开。

<a id="local-response"></a>
<a id="cycle-response"></a>

## 3. 几何变化怎样积累到交换门

**一圈标定的末端把弧长变化读成两个正交分量。** 令 $p=1+\varepsilon$。曲率半径的一阶系数为

$$
f(\beta)=\left.\partial_p\rho_p\right|_{p=1}
=\frac12+\frac32\cos(2\beta).
$$

平均项使总弧长增加 $\pi\varepsilon/4+O(\varepsilon^2)$。余下的倍频项前后反号，积分为零，只改变弧长在各个场方向上的分布。校准时 $V_1=e^{-2i\beta N_0}$，末端标架 $F_f=e^{i\pi X/4}$ 与 $p$ 无关，定义 $D_{2,0}^\dagger(L)D_2(L;p)=I-i\varepsilon A(L)+O(\varepsilon^2)$，则输入坐标中的一阶响应为 $A(L)=(2\delta_0)^{-1}\int_0^L f(\beta)V_1^\dagger ZV_1\,d\beta$。这是对有限段传播作参数求导，横向分量按此前的进动相位相干叠加。[Pang–Jordan，式 (6)](https://arxiv.org/pdf/1606.02166#page=3) · [Martinis–Geller，式 (7)](https://arxiv.org/pdf/1402.5467#page=3)

这里 $V_1^\dagger ZV_1$ 沿 $N_0$ 的投影为常数，垂直投影以角度 $4\beta$ 旋转。平均项的横向投影恰走一整圈。倍频项的投影满足 $\int_0^L\cos(2\beta)\cos(4\beta)d\beta=0$、$\int_0^L\cos(2\beta)\sin(4\beta)d\beta=2/3$。按本模型的 Pauli 轴方向分别得到

$$
A(L)=
\underbrace{\frac{15\pi}{32}N_0}_{\text{总弧长的一阶变化}}
+
\underbrace{\frac{\sqrt{15}}8Y}_{\text{弧长沿场方向的重新分布}}.
$$

对校准分支 $|\pm N_0\rangle$，前一项给出相反的相位，后一项给出分支间的相干偏转。对任意第二段输入，$D_{2,0}^\dagger D_2=\exp[-i\varepsilon A(L)]+O(\varepsilon^2)$。因此段末失配等效为一次 Bloch 小旋转，轴从 $N_0$ 向 $+Y$ 倾斜 $\arctan[4/(\pi\sqrt{15})]\simeq18.20^\circ$，有向转角约为 $3.1003\varepsilon$ 弧度。相同相对失配在各 $r_0$ 标定的一圈脉冲上给出相同的第二段响应。

第一段沿 $Z$ 积累相位 $\phi_{1,0}+\varepsilon k_1$，第三段沿 $Y$ 积累相位 $\phi_3=E_1T_3/\hbar$。记 $D_{1,0}=e^{-i\phi_{1,0}Z}$。一圈标定给出 $D_{2,0}(L)=-F_f$。由 $YF_f=F_fZ$，总动力学 $\mathcal D=D_3D_2D_1$ 满足

$$
\begin{aligned}
\mathcal D(T;1)&=-F_f e^{-i(\phi_{1,0}+\phi_3)Z},\\
\mathcal D(T;1)^\dagger\mathcal D(T;p)
  &=I-i\varepsilon K(T)+O(\varepsilon^2),\\
K(T)&=k_1Z+D_{1,0}^\dagger A(L)D_{1,0}.
\end{aligned}
$$

第三段对两次运行施加同一旋转，保持第二段末端两态间的夹角。固定起点基底中的交换门为 $U=B\mathcal D$，其中 $B$ 表示理想的几何编织。下文的稳定性相对于已校准的操作。评价 $U$ 与理想 $B$ 的距离还要计入校准点本身的 $F_f$、动力学相位以及辅助模泄漏。[三段相位积分](fixed_E_ratio_checks.md#three-stages) · [低能投影误差](../../read/error_bounds.md)

<a id="rabi-population"></a>

## 4. 用布居振荡诊断比值漂移

在第二段入口制备 $|+X\rangle=(|+Z\rangle+|-Z\rangle)/\sqrt2$，测 $P_{-X}(s)=|\langle-X|D_2(s;p)|+X\rangle|^2$，所有运行采用相同的制备和投影。$X$ 是平行输运的低能逻辑坐标。由于 $F=e^{i\beta X/2}$ 与 $X$ 对易，这个概率在随能量轴转动的标架中也相同。

在 $p=1$ 的一圈校准点，$D_{2,0}=F e^{-2isN_0}$。由 $\langle-X|X|+X\rangle=0$、$\langle-X|Z|+X\rangle=1$，有 $P_{-X}=(15/16)\sin^2(2s)$。第二段覆盖一次布居往返，进度 $s=\pi/4$ 达峰。

![同一条一圈标定波形在三个比值下的逻辑布居](../figures/ratio_rabi_population.png)

保持一圈标定波形，分别在 $p=0.9,1,1.1$ 直接积分原第二段二维方程。峰值所在的校准角进度 $s/L$ 分别为 $0.539,0.500,0.464$，峰高为 $91.81\%,93.75\%,95.31\%$，段末 $P_{-X}$ 为 $2.23\%,0,2.27\%$。校准点的数值曲线与上式的最大绝对概率差小于 $9\times10^{-13}$。这里的振荡指每个固定比值下沿脉冲进度读出的布居，实际时间依赖由 $s=\beta_{r_0}(t)$ 给出。[Schmidt 的椭圆驱动模型](https://arxiv.org/pdf/2006.16948)

在 $p=1$ 附近，对峰位作中心差分得到 $x_{\rm peak}\simeq0.5-0.3736\varepsilon$，其中 $x=s/L$。同一波形下，峰向前或向后移动能指示弱隧穿漂移的符号。把它用于校准需要制备及读出相应逻辑态，并能区分脉冲时钟等其他漂移。

<a id="local-stability"></a>

## 5. 稳定性与编织校准

沿途进动轴的最大倾角偏差由椭圆两端精确确定。

$$
\Delta\vartheta_{\max}
=\max\!\left\{|\arctan(\delta_0/p^2)-\arctan\delta_0|,\,
               |\arctan(\delta_0p)-\arctan\delta_0|\right\}
=\frac{\sqrt{15}}8|\varepsilon|+O(\varepsilon^2).
$$

对三段末端，允许匹配 $F_f e^{-i\Gamma Z}$ 中的一个相位 $\Gamma$。令 $P_Z$ 为以 $|+Z\rangle$ 为输入、落到校准正交输出的概率。SU(2) 矩阵给出匹配后对所有纯输入的最坏 Bloch 夹角 $\Delta_{\rm phase}=2\arcsin\sqrt{P_Z}$。第一、三段只改变相应通道的相位，故 $P_Z$ 可以用第二段 $A(L)$ 的非对角元求出，

$$
P_Z=\left[\left(\frac{15\pi}{128}\right)^2+\frac{15}{64}\right]\varepsilon^2+O(\varepsilon^3),\qquad
\Delta_{\rm phase}=1.2164|\varepsilon|+O(\varepsilon^2)\quad\text{（弧度）}.
$$

已有二维传播结果如下。第三列给出允许重新匹配相位后，与校准操作之间的最坏态偏差。

| $r/r_0$ | 途中最大轴偏差 | 三段末端匹配相位后的最坏态偏差 |
|---|---:|---:|
| 0.95 | $1.488^\circ$ | $3.562^\circ$ |
| 0.99 | $0.281^\circ$ | $0.700^\circ$ |
| 1.01 | $0.274^\circ$ | $0.694^\circ$ |
| 1.05 | $1.297^\circ$ | $3.405^\circ$ |

固定三段时长与波形后，同一传播矩阵给出比值漂移引起的相位偏差和横向混合 $P_Z$。四维传播还可估计实际辅助泄漏。[一阶截断与数值核验](fixed_E_ratio_checks.md#ordered-series)

### 同一条脉冲下的三段 Bloch 轨迹

在 $r_0=1$ 设计一圈固定轴脉冲，锁定 $E_1$、包络 $u(t)$ 和每段时长 $T$，只将弱隧穿峰值改为标定值的 $99\%$ 或 $101\%$。三次运行均在第一段起点制备 $|+X\rangle$，之后连续演化。上排在同一平行输运逻辑标架中绘制三段轨迹，每个点都与校准轨迹上同一物理时刻比较。

![同一固定轴脉冲下比值漂移 1% 时的三段 Bloch 球轨迹、瞬时轴偏角和累计态夹角](../figures/fixed_pulse_bloch_stability.png)

左下图比较第二段能量标架中的进动轴。轴偏角取 $\vartheta_p(s)-\arctan\delta_0$，其中 $s=\beta_{r_0}(t)$、$p=r/r_0$。$r=0.99$ 与 $1.01$ 的最大绝对轴偏角分别为 $0.2812^\circ$ 和 $0.2736^\circ$。两条偏角曲线各自经过零点，表示该时刻轴方向经过校准方向。

右下图比较量子态。蓝、橙线用固定时钟的二维方程直接传播，画出实际 Bloch 向量 $\boldsymbol m_p(t)$ 与校准向量 $\boldsymbol m_1(t)$ 的球面夹角。空心圆来自小失配推导：若 $K(t)=\boldsymbol k(t)\cdot\boldsymbol\sigma$，输入为 $|+X\rangle$，则夹角的一阶值（弧度）为 $2|p-1|\,|\boldsymbol k(t)\times\hat{\boldsymbol x}|$。[累计响应的推导](fixed_E_ratio_checks.md#response-curve)

| $r$ | 第一段末态夹角 | 第二段末态夹角 | 第三段末态夹角 |
|---:|---:|---:|---:|
| 0.99 | 1.2619° | 2.9137° | 2.9137° |
| 1.01 | 1.2619° | 2.9164° | 2.9164° |
| 一阶解析值，两侧相同 | 1.2619° | 2.9151° | 2.9151° |

轴偏角过零时，态仍带有先前累积的相位与偏转。第一段相位已随弱隧穿峰值变化，第二段继续积累响应；第三段对实际态和校准态施加完全相同的 $Y$ 旋转，故整段保持两态的夹角。这里的末态夹角保留了全部动力学相位，对应指定的 $|+X\rangle$ 输入。上表之前的 $\Delta_{\rm phase}$ 则允许重新匹配相位，并对输入态取最坏值。[矢量图](../figures/fixed_pulse_bloch_stability.pdf) · [绘图与解析核验](../../read/code/plot_fixed_pulse_bloch_stability.py)
