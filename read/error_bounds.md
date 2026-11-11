# 误差与适用范围：常 $\delta$ 相位协议

本篇只讨论[当前解析协议](../dynamic/phase_control_derivation.md)相对完整模型的误差。区分低能约化、有限阶级数计算及控制参数误差；不再使用原余弦保真度的专用估阶作为新波形的保证。

[尺度条件](#scales) · [辅助速度](#speed) · [端点与累计误差](#endpoints) · [完整矩阵误差](#matrix-error) · [数值核验](#validation)

<a id="scales"></a>

## 1. 低能模型成立的条件

记 $W=\sqrt{E_1^2+\eta^2}$、$R=Cq\ge C/\sqrt2$。固定宇称后，$H_0$ 的两个保留态与两个辅助态之间的间隙为 $2R$。由 $\|V\|_2\le W$，完整哈密顿量中两组瞬时本征值之间有保守间隙下界

$$
\Delta_{\rm aux}(t)\ge2R(t)-2W\ge\sqrt2C-2W.
$$

$W/C\ll1$ 与正间隙是静态条件。辅助近绝热还要求控制速度足够小，并检查整个协议的传播；只知道瞬时间隙存在，不足以保证过程误差小。

低能内部的固定轴倾角由 $\delta$ 决定。我们没有额外假定 $\delta\ll1$，也没有把内部转移当作辅助激发。整圈返回只取消指定低能基底的末端混合。

<a id="speed"></a>

## 2. 常 $\delta$ 与辅助慢速怎样同时检查

第二段强方向为 $\boldsymbol n=(0,1-u,-u)/q$，$|\partial_u\boldsymbol n|=1/q^2$。定义参考辅助速度指标

$$
\mu(t)=\frac{\hbar|\dot{\boldsymbol n}|}{2R}
=\frac{\hbar|\dot u|}{2Cq^3}.
$$

正文的时间安排 $\dot u=2\delta_n\epsilon/(\hbar\beta_u)$ 给出

$$
\boxed{\mu(u)=\delta_n\frac{\epsilon(u)}{Cq(u)^3\beta_u(u)}.}
$$

这是已定义参考量之间的精确关系；$\mu$ 不是泄漏概率的严格上界。

为显式检查耦合比例，令 $r=\eta/E_1>0$，并记

$$
\zeta(u;r)=\frac{\epsilon(u)}{E_1}
=\sqrt{r^2(1-u)^2+\frac{u^2}{q^2}},\qquad
p(u)=(1-u)^2+uq^2=1-u-u^2+2u^3.
$$

由 $\beta_u=rp/(q^3\zeta^2)$，有

$$
\mu(u)=\delta_n\frac{E_1}{C}\frac{\zeta(u;r)^3}{rp(u)}.
$$

定义 $\mathcal B(r)=\max_{u\in[0,1]}\zeta^3/(rp)$，则保证 $\mu\le\mu_*$ 的条件是

$$
\delta_n\le\frac{\mu_*C}{E_1\mathcal B(r)}.
$$

其中 $\mathcal B(r)$ 与几何返回矩阵 $B$ 无关。利用

$$
p(u)\ge p_*:=\frac{44-7\sqrt7}{54}>0,\qquad
\zeta(u;r)\le\max(r,1),
$$

可以采用无需数值最大化的充分条件

$$
\boxed{\delta_n\le\mu_*\frac{C}{E_1}
\frac{p_*}{\max(r^2,r^{-1})}.}
$$

$p_*$ 来自 $p'(u)=0$ 的内部极小点；第二个不等式使用 $(1-u)^2+u^2/q^2\le1$。这个条件只控制速度指标，不能据此声称实际泄漏小于 $\mu_*^2$。

若第一、三段取 $u_j(s)=(1-\cos\pi s)/2$，直接最大化得到

$$
\max\mu_j=\frac{\pi\hbar}{\sqrt2CT_j},\qquad
T_j\ge\frac{\pi\hbar}{\sqrt2C\mu_*},\quad j=1,3.
$$

它们也需要单独检查。改变 $T_1,T_3$ 不破坏固定轴解，但必须重新计算 $\Gamma_0$。

<a id="endpoints"></a>

## 3. 端点平滑与累计相位误差

常 $\delta_n$ 波形通常有非零端点速度，而余弦第一、三段端点速度为零。控制可以连续，但导数在连接处跳变。原余弦协议借助零端点导数得到的高阶末端泄漏估计，不能直接套用。

在弱耦合的静态消元中，令 $V_{\rm off}=i\omega\gamma_1\gamma_c$，有 $V_{\rm off}^2=\omega^2I$。相对于 $H_0$ 的二阶修正为

$$
\Delta h^{(2)}=-\frac{P_0V_{\rm off}(I-P_0)V_{\rm off}P_0}{2R}
=-\frac{\omega^2}{2R}P_0.
$$

它是共同能量项；首次可能影响相对动力学的静态尺度为 $O(W^3/C^2)$。因此可检查累计量

$$
\Xi_{\rm stat}=\frac{T_{\rm drive}W^3}{\hbar C^2},
\qquad T_{\rm drive}=T_1+T_2+T_3.
$$

这是量级预算，不是系数已确定的完整误差上界；它不包含全部几何、速度和连接修正。增大 $n$ 可以减小 $\delta_n$ 和辅助速度，却会增大 $T_2$，不能无限延长时间而忽略累计误差。

终点等待需单独看待。此处 $H_{\rm idle}$ 与辅助投影对易，且保留子空间内的 $E_1Y$ 作用是精确的；在准确参数、封闭模型下，等待不产生新的辅助子空间间转移。因此不应机械地将等待时间也代入上述驱动段的粗略误差预算。环境退相干及参数偏差属于另外的物理误差。

<a id="matrix-error"></a>

## 4. 用完整矩阵严格区分泄漏与逻辑误差

以下是不依赖特殊波形的精确分块关系，可用于同一协议的完整模型核验。选择完整正交基 $\mathcal R(t)=(\mathcal Q(t),\mathcal Q_h(t))$，其前两列是[参考低能基底](dynamics.md#sec-2)，后两列张成辅助空间。随动坐标中的精确哈密顿量为

$$
K=\mathcal R^\dagger H\mathcal R-i\hbar\mathcal R^\dagger\dot{\mathcal R}
=\begin{pmatrix}K_{LL}&K_{LH}\\K_{HL}&K_{HH}\end{pmatrix},
\qquad K_{LL}=-R I+h.
$$

$K_{LH}$ 同时包含弱耦合与基底变化引起的跨空间作用。低能模型忽略这些作用，但保留完整的 $h$。

令 $U_{\rm full}$ 为完整四维传播，并从两列参考低能初态共同出发，定义

$$
X_L(t)=\mathcal Q(t)^\dagger U_{\rm full}(t)\mathcal Q(0),\qquad
X_H(t)=\mathcal Q_h(t)^\dagger U_{\rm full}(t)\mathcal Q(0).
$$

初值为 $X_L(0)=I$、$X_H(0)=0$。对所有逻辑输入取最坏值的参考辅助泄漏为

$$
\boxed{P_{\rm aux}(t)=\|X_H(t)\|_2^2.}
$$

设 $U_L$ 满足 $i\hbar\dot U_L=K_{LL}U_L$，即 $U_L=e^{i\int Rdt/\hbar}D$。精确分块方程与 Duhamel 恒等式给出

$$
X_L(t)-U_L(t)
=-\frac{i}{\hbar}\int_0^t U_L(t,s)K_{LH}(s)X_H(s)\,ds.
$$

因为 $U_L(t,s)$ 幺正，得到

$$
\boxed{\|X_L-U_L\|_2\le\mathcal E_L(t),\qquad
\mathcal E_L(t)=\frac1\hbar\int_0^t\|K_{LH}(s)\|_2\sqrt{P_{\rm aux}(s)}\,ds.}
$$

再由低、高两个空间正交，完整两输入列的差满足

$$
\boxed{\|U_{\rm full}\mathcal Q(0)-\mathcal Q(t)U_L(t)\|_2
\le\sqrt{\mathcal E_L(t)^2+P_{\rm aux}(t)}.}
$$

这些是精确不等式；因为包含全过程泄漏，它们是后验误差界，不是无需完整传播的先验精度保证。它们说明末端泄漏很小仍不保证累计逻辑误差很小。进一步消去共同相位可以减小矩阵距离，但不能去掉真实相对相位误差。

若另外采用完整 $H$ 的瞬时两个低能本征态投影来计算泄漏，应明确标记为“谱泄漏”。它与上述参考辅助泄漏一般不同。

<a id="validation"></a>

## 5. 级数误差和当前需要完成的核验

在相同波形上，级数截断只影响二维计算。保留 $\alpha$ 总次数不超过 $M$，有

$$
\|D_2-D_2^{(M)}\|_2\le e^L\frac{L^{M+1}}{(M+1)!},\qquad
L=|\alpha|\int_0^1|g(s)|\,ds.
$$

常 $\delta_n$ 情况还给出 $L=1/(2\delta_n)$。数值求积误差应另行估计，有限阶截断也不必严格幺正。第一、三段和等待均以精确幺正矩阵相乘时，不会放大第二段的算符范数误差。

当前解析证明已给出同一二维模型的闭式与级数全阶等价。定量核验应针对选定的 $n,T_1,T_3,C,E_1,\eta$，按以下顺序进行：

1. 从正文的反函数构造实际波形，并检查间隙、速度、连接与累计尺度。
2. 在同一波形上比较级数、闭式和独立二维传播，检查截断及求积误差。
3. 传播完整四维模型的两列初态，全程不投影重置，报告末端低能块的矩阵差及全过程、末端泄漏。
4. 相位对齐方法、参考投影和误差范数必须明确；不能只以单个初态或布居返回判断完整门。

其他协议的旧数值结果不构成这条常 $\delta_n$ 相位协议的误差保证。原始代码与数据保留供复现，但当前文档不将其列为本协议已完成的物理验证。
