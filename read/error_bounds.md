# 固定轴子群与段末漂移的适用范围

段末横向偏移的非零证明针对第二段二维低能传播对比值的一阶响应。将结果用于 PRB 111 完整模型时，需要估计低能投影的误差。用一阶项预测有限漂移时，则可由第 5 节的矩阵余项界控制截断误差。[段末横向偏移的推导](../dynamic/research/su2_drift_geometry.md)

<a id="scales"></a>

## 1. 低能模型成立的条件

记 $W=\sqrt{E_1^2+\eta^2}$、$R=Cq\ge C/\sqrt2$。固定宇称后，$H_0$ 的两个保留态与两个辅助态之间的间隙为 $2R$。由 $\|V\|_2\le W$，完整哈密顿量中两组瞬时本征值之间有保守间隙下界

$$
\Delta_{\rm aux}(t)\ge2R(t)-2W\ge\sqrt2C-2W.
$$

$W/C\ll1$ 与正间隙是静态条件。辅助近绝热还要求控制速度足够小，并检查整个协议的传播；只知道瞬时间隙存在，不足以保证过程误差小。

在校准点，低能内部的固定轴倾角为 $\arctan\delta_0$，可取有限值。辅助慢速条件约束的是相对于辅助能隙的激发。

<a id="speed"></a>

## 2. 常 $\delta$ 与辅助慢速怎样同时检查

第二段强方向为 $\boldsymbol n=(0,1-u,-u)/q$，$|\partial_u\boldsymbol n|=1/q^2$。定义参考辅助速度指标

$$
\mu(t)=\frac{\hbar|\dot{\boldsymbol n}|}{2R}
=\frac{\hbar|\dot u|}{2Cq^3}.
$$

在校准比值 $r_0$ 处，记 $\epsilon$ 为低能哈密顿量的正本征值，$\beta_u=\partial_u\beta$ 为瞬时驱动方向角的导数。时间安排 $\dot u=2\delta_0\epsilon/(\hbar\beta_u)$ 给出

$$
\boxed{\mu(u)=\delta_0\frac{\epsilon(u)}{Cq(u)^3\beta_u(u)}.}
$$

这是已定义参考量之间的精确关系；$\mu$ 不是泄漏概率的严格上界。

为显式检查耦合比例，令 $r=r_0=\eta_0/E_1>0$ 为校准比值，并记

$$
\zeta(u;r)=\frac{\epsilon(u)}{E_1}
=\sqrt{r^2(1-u)^2+\frac{u^2}{q^2}},\qquad
P(u)=(1-u)^2+uq^2=1-u-u^2+2u^3.
$$

由 $\beta_u=rP(u)/(q^3\zeta^2)$，有

$$
\mu(u)=\delta_0\frac{E_1}{C}\frac{\zeta(u;r)^3}{rP(u)}.
$$

定义 $\mathcal B(r)=\max_{u\in[0,1]}\zeta^3/(rP)$，则保证 $\mu\le\mu_*$ 的条件是

$$
\delta_0\le\frac{\mu_*C}{E_1\mathcal B(r)}.
$$

其中 $\mathcal B(r)$ 与几何返回矩阵 $B$ 无关。利用

$$
P(u)\ge P_*:=\frac{44-7\sqrt7}{54}>0,\qquad
\zeta(u;r)\le\max(r,1),
$$

可以采用无需数值最大化的充分条件

$$
\boxed{\delta_0\le\mu_*\frac{C}{E_1}
\frac{P_*}{\max(r^2,r^{-1})}.}
$$

$P_*$ 来自 $P'(u)=0$ 的内部极小点；第二个不等式使用 $(1-u)^2+u^2/q^2\le1$。这个条件只控制速度指标，不能据此声称实际泄漏小于 $\mu_*^2$。

波形固定后，实际漂移改变 $\eta$ 和 $W$，但 $u(t)$ 和强方向 $\boldsymbol n(t)$ 沿用校准时钟。第一、三段的辅助速度可按各自的实际波形同样检查。

<a id="endpoints"></a>

## 3. 端点平滑与累计相位误差

若校准波形在端点速度非零，应将段间连接纳入辅助激发估计。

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

这是量级预算，不是系数已确定的完整误差上界；它不包含全部几何、速度和连接修正。在同一路径上减小 $\delta_0$ 会降低辅助速度、延长 $T_2$，因而要同时考察速度与累计误差。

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

## 5. 第二段相对旋转的一阶截断

记 $p=r/r_0=1+\varepsilon$、$D_c=D_2(s;1)$，在同一校准波形上写 $W_2=D_c^\dagger D_2(s;p)$。其生成元为 $\varepsilon V(s)$，其中 $V(s)=\cos(s)D_c^\dagger ZD_c/(2\delta_0)$。在 $0\le s\le\pi/2$ 内，$\|V(s)\|_2=\cos(s)/(2\delta_0)$。逐项估计有序积分，得

$$
\left\|W_2-I+i\varepsilon\int_0^s V(u)\,du\right\|_2
\le e^{L(s)}-1-L(s),\qquad
L(s)=\frac{|\varepsilon|\sin s}{2\delta_0}.
$$

这是二维传播矩阵的一阶余项上界，适用于整段。用于完整物理模型时，低能投影造成的误差需用第 4 节的量另行评估。
