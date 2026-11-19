# 固定轴波形：精确求解、椭圆积分与 Lewis–Riesenfeld 不变量

本篇记录第二段联动路径上的固定轴波形。结论是：在 $E_1,\eta,\delta_0>0$ 时，所需波形存在且唯一，在整个物理区间上实解析；时间函数 $t(u)$ 是非初等椭圆积分，波形 $u(t)$ 由其单调反函数确定。固定轴约束也恰好是一个明确的 Lewis–Riesenfeld（LR）不变量成立的条件。

这里的精确性限于已有的二维有效模型。模型及低能投影见[完整推导](phase_control_derivation.md)，固定轴矩阵结果见[动力学汇报](dynamics_geometry_report.md)。

## 1. 模型与固定轴条件

第二段用 $u:0\to1$ 表示路径进度，$t$ 是本段从零计起的时间。取固定杂化能 $E_1>0$、弱耦合最大幅度 $\eta>0$，令

$$
q(u)=\sqrt{u^2+(1-u)^2},\qquad
h_2(u)=h_Z(u)Z+h_Y(u)Y,
$$

$$
h_Z(u)=\eta(1-u),\qquad h_Y(u)=\frac{E_1u}{q(u)}.
$$

$X,Y,Z$ 是 Pauli 矩阵，已省略共同能量。相应门控为

$$
d=0,\qquad |t_2|=C(1-u),\qquad |t_3|=Cu,\qquad |t_1|=\eta(1-u),
$$

其中 $C$ 是强控制能量尺度；$t_1,t_2,t_3$ 是耦合，不是时间。$\eta$ 固定，而实际 $|t_1(t)|$ 随 $u(t)$ 联动。

定义能量大小和方向

$$
\epsilon(u)=\sqrt{h_Z(u)^2+h_Y(u)^2},\qquad
\beta(u)=\operatorname{atan2}(h_Y(u),h_Z(u)).
$$

本路径上 $\beta(0)=0$、$\beta(1)=\pi/2$。在 $F=e^{i\beta X/2}$ 标架中，

$$
\widetilde h_2=F^\dagger h_2F-i\hbar F^\dagger\dot F
=\epsilon Z+\frac{\hbar\dot\beta}{2}X.
$$

沿时间路径，生成元的一形式为

$$
-\frac{i}{\hbar}\widetilde h_2\,dt
=-i\left(Z\frac{\epsilon}{\hbar}dt+X\frac{d\beta}{2}\right).
$$

要求它始终属于固定的一维李子代数 $\operatorname{span}_{\mathbb R}\{-i(Z+\delta_0X)\}$，等价于

$$
\boxed{\dot\beta=\frac{2\delta_0\epsilon}{\hbar},\qquad \delta_0>0.}
\tag{1}
$$

因此可直接反求沿既定路径的速度：

$$
\boxed{\dot u=\frac{2\delta_0\epsilon(u)}{\hbar\beta'(u)},\qquad
\frac{dt}{du}=\frac{\hbar\beta'(u)}{2\delta_0\epsilon(u)}.}
\tag{2}
$$

这个设计步骤不需要先求传播矩阵或有序级数。固定轴指的是上述指定标架中的轴。

## 2. 完全展开的方程与精确波形

令 $\rho=E_1/\eta>0$，定义标量多项式

$$
\begin{aligned}
P_\rho(u)&=2u^4-6u^3+(7+\rho^2)u^2-4u+1\\
&=(1-u)^2q(u)^2+\rho^2u^2,\\
N(u)&=2u^3-u^2-u+1=(1-u)^2+u q(u)^2.
\end{aligned}
\tag{3}
$$

由

$$
\epsilon=\eta\frac{\sqrt{P_\rho}}{q},\qquad
\beta'=\frac{h_Zh_Y'-h_Yh_Z'}{\epsilon^2}
=\frac{\rho N}{qP_\rho},
$$

得到自主初值问题

$$
\boxed{\dot u=\frac{2\delta_0\eta}{\hbar\rho}
\frac{P_\rho(u)^{3/2}}{N(u)},\qquad u(0)=0.}
\tag{4}
$$

定义

$$
\mathcal G_\rho(u)=\int_0^u\frac{N(v)}{P_\rho(v)^{3/2}}\,dv.
\tag{5}
$$

精确解和本段时长为

$$
\boxed{
t(u)=\frac{\hbar\rho}{2\delta_0\eta}\mathcal G_\rho(u),\qquad
u(t)=\mathcal G_\rho^{-1}\!\left(\frac{2\delta_0\eta}{\hbar\rho}t\right),\qquad
T_2=\frac{\hbar\rho}{2\delta_0\eta}\mathcal G_\rho(1).
}
\tag{6}
$$

反函数在 $0\le u\le1$ 上选取。若先指定 $T_2$，也可以写为

$$
s_\rho(u)=\frac{\mathcal G_\rho(u)}{\mathcal G_\rho(1)},\qquad
\boxed{u(t)=s_\rho^{-1}(t/T_2),\qquad
\delta_0=\frac{\hbar\rho\mathcal G_\rho(1)}{2\eta T_2}.}
\tag{7}
$$

在这条固定路径上，归一化波形只依赖能量比 $\rho$；共同缩放 $E_1,\eta$ 会改变时间尺度。给定能量参数后，时长与固定轴倾角参数 $\delta_0$ 不能独立指定。

## 3. 为什么存在唯一的全程解

式 (3) 直接给出 $P_\rho(u)>0$、$N(u)>0$，对全部 $u\in[0,1]$ 成立。因此式 (4) 的右端在该区间及其某个邻域内实解析、有限且严格为正，局部初值解唯一。

同时，$\mathcal G_\rho'(u)=N/P_\rho^{3/2}>0$，在紧区间上连续且有正的下界。于是 $t(u)$ 严格递增，在有限时间 $T_2$ 到达 $u=1$，并有唯一的实解析反函数。这里保证的是物理区间 $0\le t\le T_2$ 内的解。

端点速度也是有限的：

$$
\dot u(0)=\frac{2\delta_0\eta^2}{\hbar E_1},\qquad
\dot u(T_2)=\frac{2\delta_0E_1^2}{\hbar\eta}.
\tag{8}
$$

它们通常不为零。因此，若额外要求脉冲在两端停下，即 $\dot u=0$，就不能同时在包括端点的整段上保持当前严格的常 $\delta_0>0$ 条件。段间平滑连接和完整模型的辅助泄漏需另行分析。

## 4. 椭圆积分分类与可证明的结论

记 $r=\rho^2>0$，四次多项式的判别式为

$$
\operatorname{Disc}_uP_\rho
=16r(2r^3+39r^2-5r+1)>0.
$$

其中 $39r^2-5r+1>0$，所以 $P_\rho$ 没有重根。式 (5) 是曲线 $y^2=P_\rho(u)$ 上的椭圆积分。[NIST 定义](https://dlmf.nist.gov/19.2.i)

具体的降阶恒等式如下。令

$$
A_\rho(u)=2u^3-4u^2+(\rho^2+3)u-1,
$$

则

$$
\frac{N(u)}{P_\rho(u)^{3/2}}
=\frac1{\rho^2}\left[
\frac{d}{du}\frac{A_\rho(u)}{\sqrt{P_\rho(u)}}
-\frac{2u^2-3u+1}{\sqrt{P_\rho(u)}}\right].
$$

因此

$$
\boxed{
\mathcal G_\rho(u)=\frac1{\rho^2}\left[
\frac{A_\rho(u)}{\sqrt{P_\rho(u)}}+1
-\int_0^u\frac{2v^2-3v+1}{\sqrt{P_\rho(v)}}\,dv
\right].}
\tag{9}
$$

剩余积分是无留数的椭圆微分，可归约为第一、第二类标准椭圆积分及代数项；式 (9) 保留实区间表达，避免引入四个复根的分支记号。[标准归约方法](https://dlmf.nist.gov/19.14)

附录证明了 $\mathcal G_\rho$ 对所有 $\rho>0$ 都没有初等原函数，包含 $E_1=\eta$ 的情况。这里严格证明的非初等性针对时间函数 $t(u)$。波形 $u(t)$ 的准确表达是该函数的单调反函数；不能仅凭“原函数非初等”就推断反函数的全部可表示性，也不能直接把它认作某个 Jacobi $\operatorname{sn}$ 或 $\operatorname{cn}$。本篇没有证明所有可能的反函数表达都不可用初等函数组合。

例如 $E_1=\eta$ 时 $P_1=2u^4-6u^3+8u^2-4u+1$。此前 $E_1=\eta=0.01$ 的具体积分和波形采样见[数值示例](gate_waveform_001.md)。该示例属于式 (6)，本篇没有重新运行数值演化验证。

## 5. 与 Lewis–Riesenfeld 不变量的直接关系

LR 不变量是满足

$$
\boxed{\dot J+\frac{i}{\hbar}[h_2,J]=0}
\tag{10}
$$

的厄米算符。它的期望值对任意演化态保持不变；不变量的本征态可以随时间移动。我们使用 $J$ 表示它，避免与单位矩阵 $I$ 混淆。[Chen、Torrontegui、Muga，PRA 83, 062116 (2011)，第 II.A 节](https://arxiv.org/pdf/1102.3449)

在当前模型中，先选择固定的倾角参数 $\delta_0>0$，设

$$
N_0=\frac{Z+\delta_0X}{\sqrt{1+\delta_0^2}},\qquad
\boxed{J(t)=F(t)N_0F^\dagger(t)
=\frac{\delta_0X+\sin\beta(t)Y+\cos\beta(t)Z}
{\sqrt{1+\delta_0^2}}.}
\tag{11}
$$

直接计算可得

$$
\boxed{
\dot J+\frac{i}{\hbar}[h_2,J]
=\frac{\dot\beta-2\delta_0\epsilon/\hbar}{\sqrt{1+\delta_0^2}}
(\cos\beta\,Y-\sin\beta\,Z).
}
\tag{12}
$$

因此，**这个特定的 $J(t)$ 成为精确 LR 不变量，当且仅当式 (1) 成立；式 (4)–(6) 的波形正是满足这一不变量条件的时间安排。**

两条推导顺序完全对应：从活动标架出发，是要求生成元固定轴后反求速度；从 LR 出发，是先指定式 (11) 的不变量结构，再把式 (10) 当作对实际控制的约束，解出同一个速度。它们是同一条件的两种表达，不能当作彼此独立的实验验证。

### 5.1 不变量怎样给回完整传播矩阵

令 $|\pm N_0\rangle$ 是 $N_0$ 的本征态，本征值为 $\pm1$。不变量的本征态为

$$
|\varphi_\pm(t)\rangle=F(t)|\pm N_0\rangle.
$$

LR 理论给出演化态 $e^{i\alpha_\pm(t)}|\varphi_\pm(t)\rangle$，其中

$$
\dot\alpha_\pm
=\langle\varphi_\pm|i\partial_t-h_2/\hbar|\varphi_\pm\rangle
=\mp\frac{\epsilon/\hbar+\delta_0\dot\beta/2}{\sqrt{1+\delta_0^2}}.
$$

代入不变量条件，设 $\alpha_\pm(0)=0$，得到

$$
\boxed{\alpha_\pm(t)=\mp\Theta(t),\qquad
\Theta(t)=\frac{\sqrt{1+\delta_0^2}}{\hbar}\int_0^t\epsilon(v)\,dv
=\frac{\sqrt{1+\delta_0^2}}{2\delta_0}\beta(t).}
\tag{13}
$$

$\Theta=\Phi/2$，其中 $\Phi$ 是已有文档中的 Bloch 进动角。由于 $F(0)=I$，

$$
\boxed{D_2(t)=\sum_{s=\pm}e^{i\alpha_s(t)}
|\varphi_s(t)\rangle\langle\varphi_s(0)|
=F(t)e^{-i\Theta(t)N_0}.}
\tag{14}
$$

这恢复已有固定轴解，也给出原有序级数的全阶和。不变量的两条移动本征分支只积累相位，分支权重保持不变。它们一般不同于 $h_2$ 的瞬时能量本征态，因此这个结论不要求低能两态内部全程绝热。

### 5.2 波形积分与相位积分各自解决什么

LR 不变量选择给出“怎样运动才能保持这两条分支”的条件；椭圆积分解决“门控进度 $u$ 应在什么时间到达”的问题；式 (13) 再给出分支相位。波形时钟是非初等的，不妨碍传播矩阵作为 $\beta$ 的函数具有初等闭式。

一般 LR 反向设计可先选不变量再推导哈密顿量。我们保留既定的联动路径，只调节 $u(t)$，因此所选不变量必须与这一受限控制族相容。式 (12) 证明当前选择相容，并给出唯一的行进速度。任意其他不变量形状未必能由同样的门控实现。

当前协议精确保持所选不变量，不等于已经证明辅助高能态的泄漏可忽略，也不等于完整编织门只剩一个纯几何相位。相应适用范围见[误差说明](../read/error_bounds.md)。

## 附录：时间函数非初等的证明

在非奇异紧化曲线 $y^2=P_\rho(u)$ 上，考虑

$$
\omega=\frac{N(u)}{y^3}\,du.
$$

它在四个分支点处至多有二阶极点，留数均为零；在两个无穷远点处正则。根据代数积分的 Liouville 判据，初等可积微分可写为完全微分与对数微分的有限线性组合。无留数情形中，对数部分若总留数处处为零，则该部分为零，所以本例初等可积必须意味着 $\omega=df$。[Khovanskii，On Algebraic Functions Integrable in Finite Terms (2015)](https://www.math.toronto.edu/askold/2015%20Faa1-e.pdf)

若存在这样的亚纯函数 $f$，它只能在分支点处有至多一阶极点，且在无穷远处正则。利用 $y\mapsto-y$ 下的奇偶性，除去加法常数后必可写成

$$
f=\frac{B(u)}y,\qquad B(u)=b_0+b_1u+b_2u^2.
$$

因此必须满足

$$
B'P_\rho-\frac12BP_\rho'=N.
$$

比较 $u^4,u^2,u^0$ 系数得到

$$
-2b_1-3b_2=0,\qquad
9b_0-6b_2=-1,\qquad
2b_0+b_1=1,
$$

从而 $b_0=-5$、$b_1=11$、$b_2=-22/3$。剩下的 $u^3$ 系数要求 $\rho^2=-1/22$，而 $u^1$ 系数要求 $\rho^2=2/15$，互不相容。因此不存在初等原函数，尤其对全部 $\rho>0$ 成立。

本篇的降阶恒等式、判别式和系数比较已做符号核验；这些核验针对解析恒等式，不是完整模型的数值验证。
