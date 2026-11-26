# 三段等时编织的动力学相位与级数证明

三段联动路径共用门控包络与段长 $T_1=T_2=T_3=T$。给定 $E_1$ 和弱隧穿峰值 $\eta$ 后，第二段的常 $\delta$ 条件确定波形，整圈条件给出三段末端的相对相位。下文给出低能约化、固定轴解和同一传播矩阵的有序级数证明。一般公式中的 $T_j$ 表示各段在时间积分中的上限，在本协议中均取 $T$。

$$
\boxed{
D=F_f e^{-i\Gamma Z},\qquad
\Gamma=\phi_1(T_1)+\frac{E_1T_3}{\hbar}+n\pi,
\quad \delta_n=\frac1{\sqrt{16n^2-1}},\quad n\ge1.
}
$$

其中 $F_f=e^{i\pi X/4}$ 是已知的末端标架旋转。三段等时重放同一包络时，校准参数确定相对相位。该式适用于领先低能模型，固定起点基底中的物理门为 $U=BD$。

阅读顺序：

[1. 文献依据](#references) → [2. 原模型与投影](#model) → [3. 三段动力学及相位判据](#criterion) → [4. 常轴进动机制](#literature) → [5. 等时协议的相位](#phase-control) → [6. 有序级数](#series) → [7. 等价证明](#series-proof) → [8. 适用范围与误差](#errors)

| 符号 | 含义 |
|---|---|
| $C$、$E_1$、$\eta$ | 强控制尺度、固定杂化能、弱门控最大幅度 |
| $u$、$T_j$、$s$ | 每段路径坐标、段时长、无量纲局部时间 $s=t/T_j$ |
| $\mathcal Q(t)$ | $4\times2$ 的参考低能多体基底，满足平行输运 |
| $D_j,D$ | 该基底中的段传播与完整动力学，均为 $2\times2$ |
| $F(t)$、$G$ | 第二段内部的能量方向换基、固定倾角换基，均为 $2\times2$ |
| $B$ | 低能基底闭环后的几何返回 |
| $\epsilon,\beta,\delta$ | 内部能量尺度、能量轴方向、方向转速与能隙之比 |
| $\Phi$、$\Gamma$ | 固定轴两支的相对累计角、最终相位门的半相对相位 |
| $\alpha,\nu$ | 第二段累计参数 $E_1T_2/\hbar,\eta T_2/\hbar$ |
| $J_m,\mathsf C_\nu,\mathsf S_\nu$ | 有序积分系数及偶数阶、奇数阶振幅和 |

$X,Y,Z$ 始终为标准 Pauli 矩阵，$\|\cdot\|_2$ 表示矩阵谱范数。共同能量相位会显式提出；低能内部的相对相位完整保留。

<a id="references"></a>

## 1. 文献给出了什么，我们要做什么

### 1.1 PRB 111：非理想模式为什么产生动力学

Zhang、Wu、Liu、Xie，*Quantifying the non-Abelian property of Andreev bound states in inhomogeneous Majorana nanowires*，PRB **111**, 205411 (2025)。[本地全文](../../arts/prb111.pdf) · [期刊](https://doi.org/10.1103/PhysRevB.111.205411)。

该文研究非理想 Majorana/Andreev 模式的编织，提供我们采用的二次 Majorana 有效模型与三段控制路径。$E_1$ 杂化和弱门控 $u_1$ 在剩余低能空间中产生劈裂与混合，因此控制走完同一条几何路径，所得门仍会依赖经过各处的时间。

我们的目标是解释并控制完整矩阵 $D$。单个末端重叠可能看不见相对相位，也不能决定另一个输入态怎样演化，因此本文不以保真度作为主要研究对象。

### 1.2 FAQUAD：通过速度安排简化动力学

Martínez-Garaot 等，*Fast quasiadiabatic dynamics*，PRA **92**, 043406 (2015)。[作者稿](https://arxiv.org/abs/1411.5783) · [期刊](https://doi.org/10.1103/PhysRevA.92.043406)。

其式 (1)–(3) 的思想是：沿给定参数路径选择速度，使绝热参数的大小保持恒定。对能量为 $\pm\epsilon$、能量轴方向为 $\beta$ 的两态系统，

$$
c_{\rm F}=\hbar\left|\frac{\langle+|\partial_t-\rangle}{E_+-E_-}\right|
=\frac{\hbar|\dot\beta|}{4\epsilon}.
$$

本模型的多个控制由一个路径坐标 $u(t)$ 联动，正好允许调整这个速度。FAQUAD 是时间安排的原则；一般多能级 FAQUAD 并不因此自动具有两态精确闭式。

### 1.3 Fehse 等：常 $\delta$ 的精确两态传播

Fehse、David、Pioro-Ladrière、Coish，*Generalized fast quasiadiabatic population transfer for improved qubit readout, shuttling, and noise mitigation*，PRB **107**, 245303 (2023)。[本地全文](../../arts/2023_Fehse_generalized_fast_quasiadiabatic_transfer.pdf) · [期刊](https://doi.org/10.1103/PhysRevB.107.245303)。

借鉴其 Fig. 2、式 (17)、(20) 和附录 A 的无噪声两态结果：能量轴转动与能量尺度保持固定比例时，活动标架中的生成元指向固定轴，时间排序可以精确求和。本模型与论文的固定轴约定对应为

$$
(\sigma_x,\sigma_y,\sigma_z)_{\rm paper}=(Y,-X,Z).
$$

| 文献变量 | 本模型变量 |
|---|---|
| 能隙频率 $B_{\rm p}$ | $2\epsilon/\hbar$，与几何矩阵 $B$ 无关 |
| 场方向 $\theta$ | $\beta$ |
| $\delta=\dot\theta/B_{\rm p}$ | $\hbar\dot\beta/(2\epsilon)=2c_{\rm F}$，取单向正值 |
| 固定倾角 | $\vartheta=\arctan\delta_0$ |
| 固定轴累计相位 | $\Phi=2\sqrt{1+\delta_0^2}\int\epsilon\,dt/\hbar$ |

我们采用标准 fast-QUAD 的整圈返回条件。该文 generalized 方案的首尾旋转是额外实际操作，不能只作为换基符号加入控制；当前构造不以那些操作为前提。该文的内部非绝热转移也不等于本模型辅助模式的激发。

文献提供固定轴求解思想；下面推导本联动路径所需的速度、三段合成与相位积累，再以原 $J_m$ 级数证明结果。

<a id="model"></a>

## 2. 从原模型到二维低能空间

### 2.1 模型、控制与低能约化

采用 PRB 111 对应的二次 Majorana 模型，$\{\gamma_i,\gamma_j\}=2\delta_{ij}$：

$$
H=H_0+V,\qquad
H_0=i\gamma_a(d\gamma_b+u_2\gamma_2-u_3\gamma_3),\qquad
V=i\gamma_1(u_1\gamma_b+E_1\gamma_2).
$$

$E_1>0$ 固定，$\eta>0$ 为弱门控最大幅度，$C$ 是强控制尺度。每段路径坐标 $u$ 从 $0$ 到 $1$，$v=1-u$、$q=\sqrt{u^2+v^2}$。三段均用同一时间表。

| 段 | $d$ | $u_2$ | $u_3$ | $u_1$ |
|---|---|---|---|---|
| I | $Cv$ | $Cu$ | $0$ | $\eta u$ |
| II | $0$ | $Cv$ | $Cu$ | $\eta v$ |
| III | $Cu$ | $0$ | $Cv$ | $0$ |

始终保持 $u_1=(\eta/C)u_2$。设

$$
R=\sqrt{d^2+u_2^2+u_3^2}=Cq,\qquad
\gamma_c=(d\gamma_b+u_2\gamma_2-u_3\gamma_3)/R.
$$

定义 $f_{\rm aux}=(\gamma_a+i\gamma_c)/2$，则 $H_0=R(2n_{\rm aux}-1)$，辅助能隙为 $2R\ge\sqrt2 C$。参考低能投影是

$$
P_0(t)=\frac{1-i\gamma_a\gamma_c(t)}2.
$$

加入不参与耦合的旁观 Majorana $\gamma_4$，并固定总宇称，六个 Majorana 的八维多体空间变为四维。再固定 $n_{\rm aux}=0$，剩两个态。以总偶宇称为例，定义 $f_L=(\gamma_1+i\widetilde\gamma_2)/2$、$f_R=(\widetilde\gamma_3+i\gamma_4)/2$，可写

| 多体态 $\lvert n_{\rm aux},n_L,n_R\rangle$ | 参考能量 | 处理 |
|---|---|---|
| $\lvert0,0,0\rangle,\lvert0,1,1\rangle$ | $-R$ | 保留为二维空间 |
| $\lvert1,0,1\rangle,\lvert1,1,0\rangle$ | $+R$ | 辅助激发空间 |

这里的低能划分由强耦合混合模式决定，不是把原量子点的两个 Majorana 与纳米线的三个 Majorana 简单分成两个空间。弱耦合可以使两个保留态劈裂、混合；我们只近似排除辅助激发，不假定这两个态之间也保持绝热。

用 $\mathcal Q(t)$ 表示连续平行输运的两列参考基底：

$$
\mathcal Q^\dagger\mathcal Q=I,\qquad
\mathcal Q^\dagger\dot{\mathcal Q}=0,\qquad
|\bar\psi\rangle\simeq \mathcal Q c,\qquad
i\hbar\dot c=h c,\quad h=\mathcal Q^\dagger V\mathcal Q.
$$

一个明确的基底构造为 $\dot{\mathcal Q}=[\dot P_0,P_0]\mathcal Q$，初值取两列正交归一低能态。由 $P_0\dot P_0P_0=0$，它保持 $P_0\mathcal Q=\mathcal Q$ 及 $\mathcal Q^\dagger\dot{\mathcal Q}=0$。分段光滑路径按段积分，并在连接处连续相接。

这里 $|\bar\psi\rangle$ 已提出共同的 $-R$ 能量相位。若保留该相位，实际近似态写成

$$
|\psi(t)\rangle\simeq
 e^{i\hbar^{-1}\int_0^tR(t')dt'}\mathcal Q(t)c(t).
$$

弱耦合相对辅助间隙小、强控制足够慢及累计投影修正可控，是此约化的物理条件。后续级数全阶收敛不等于取消这些条件。

### 2.2 投影为何得到这些 Pauli 轴

在 $(\gamma_b,\gamma_2,\gamma_3)$ 系数空间取与强方向垂直、沿路径平行输运的两根轴：

| 段 | $\boldsymbol f_1$ | $\boldsymbol f_2$ |
|---|---|---|
| I | $(-u,v,0)/q$ | $(0,0,1)$ |
| II | $(-1,0,0)$ | $(0,u,v)/q$ |
| III | $(-v,0,-u)/q$ | $(0,1,0)$ |

它们在段间连续，且 $\boldsymbol f_i\cdot\dot{\boldsymbol f}_j=0$。令 $\boldsymbol\gamma=(\gamma_b,\gamma_2,\gamma_3)$、$\widetilde\gamma_2=\boldsymbol f_1\cdot\boldsymbol\gamma$、$\widetilde\gamma_3=\boldsymbol f_2\cdot\boldsymbol\gamma$。记 $\boldsymbol w=(u_1,E_1,0)$、$\boldsymbol n=(d,u_2,-u_3)/R$，并分解

$$
V=\underbrace{i\omega\gamma_1\gamma_c}_{V_{\rm off}}
+\underbrace{i\gamma_1(w_1\widetilde\gamma_2+w_2\widetilde\gamma_3)}_{V_{\rm in}},
\qquad \omega=\boldsymbol w\cdot\boldsymbol n,\quad
w_j=\boldsymbol w\cdot\boldsymbol f_j.
$$

$P_0V_{\rm off}P_0=0$，但它在完整模型中仍可引起虚跃迁及真实泄漏。领先投影忽略这些间接作用，保留 $V_{\rm in}$ 的全部内部动力学。

约定 $X=-i\widetilde\gamma_2\widetilde\gamma_3$、$Z=-i\gamma_1\widetilde\gamma_2$、$Y=-i\widetilde\gamma_3\gamma_1$ 在两列基底中对应标准 Pauli 矩阵，投影为 $h=-w_1Z+w_2Y$，从而

$$
\boxed{
h_1=\frac{\eta u^2-E_1v}{q}Z,\qquad
h_2=\eta vZ+\frac{E_1u}{q}Y,\qquad h_3=E_1Y.
}
$$

这些轴是同一连续低能标架中的矩阵，段间没有重置基底。完整投影依据见[基础推导](../../read/dynamics.md#sec-2)。

![强控制路径、平行输运方向与几何返回](../../read/figures/parallel_transport/parallel_transport_frame.png)

图 1：箭头表示 Majorana 线性组合的系数方向，$\mathcal Q$ 的列才是两个多体基底态。改变沿路径的速度不改变这条参考几何路径。[PDF](../../read/figures/parallel_transport/parallel_transport_frame.pdf)。

![弱耦合的投影及跨辅助空间作用](../../read/figures/parallel_transport/weak_coupling_projection.png)

图 2：弱耦合沿辅助方向和剩余方向分解。低能近似省略的是前者造成的间接作用，剩余二维空间中的相位和混合都保留。[PDF](../../read/figures/parallel_transport/weak_coupling_projection.pdf)。

<a id="criterion"></a>

## 3. 我们的三段动力学究竟描述什么

### 3.1 三段矩阵与全过程

第一段绕固定 $Z$ 轴转动，第三段绕固定 $Y$ 轴转动；第二段的轴随路径由 $Z$ 转向 $Y$。定义各段局部时间 $\tau_j$，则

$$
\begin{aligned}
D_1(\tau_1)&=e^{-i\phi_1(\tau_1)Z}
=\begin{pmatrix}e^{-i\phi_1}&0\\0&e^{i\phi_1}\end{pmatrix},\\
\phi_1(\tau_1)&=\frac1\hbar\int_0^{\tau_1}
\frac{\eta u(t)^2-E_1[1-u(t)]}{q(u(t))}\,dt,\\
D_3(\tau_3)&=e^{-i\alpha_3(\tau_3)Y}
=\begin{pmatrix}\cos\alpha_3&-\sin\alpha_3\\
\sin\alpha_3&\cos\alpha_3\end{pmatrix},\qquad
\alpha_3(\tau_3)=\frac{E_1\tau_3}{\hbar}.
\end{aligned}
$$

积分中的 $u(t)$ 是第一段路径坐标；物理弱耦合仍按第二节的控制表联动。末端的 $\phi_1=\phi_1(T_1)$、$\alpha_3=\alpha_3(T_3)$。

第二段任意波形的完整传播是

$$
D_2(\tau_2)=\mathcal T\exp\left[-\frac{i}{\hbar}\int_0^{\tau_2}
\left(\eta[1-u(t)]Z+\frac{E_1u(t)}{q(u(t))}Y\right)dt\right].
$$

第 4 节通过常 $\delta$ 条件将它求和为显式矩阵，第 6 节给出同一初值问题的有序级数。全过程按时间先后连接：

$$
D_{\rm tot}(t)=
\begin{cases}
D_1(t),&0\le t\le T_1,\\
D_2(t-T_1)D_1(T_1),&T_1\le t\le T_1+T_2,\\
D_3(t-T_1-T_2)D_2(T_2)D_1(T_1),&T_1+T_2\le t\le T_1+T_2+T_3.
\end{cases}
$$

这些矩阵作用于同一个连续坐标系中的系数，连接处不重置态。输入 $c(0)$ 任意，$c(t)=D_{\rm tot}(t)c(0)$ 给出完整低能过程。

### 3.2 几何返回与动力学相乘的原因

一圈结束时 $\mathcal Q_f=\mathcal Q_0B$，其中 $B=e^{i\pi X/4}$。提取共同能量后，固定起点基底中的物理门为

$$
\boxed{U_{\rm cyc}=BD,\qquad D=D_3D_2D_1.}
$$

$B$ 来自基底闭环后的坐标转换。这不要求 $H_0,V$ 对易；两者一般满足 $[H_0,V]=2(du_1+E_1u_2)\gamma_a\gamma_1\ne0$。几何变化和内部动力学同时发生，不能把这个公式理解为任意拆开 $e^{-i\int(H_0+V)dt/\hbar}$。

对 $h=\boldsymbol h\cdot\boldsymbol\sigma$，低能态的 Bloch 向量满足 $\dot{\boldsymbol m}=(2/\hbar)\boldsymbol h\times\boldsymbol m$。第一、三段是固定轴进动，第二段是变轴进动。Bloch 球描述两个多体态的相干叠加，球上的运动不表示 Majorana 的实空间位移。

### 3.3 末端演化何时只留下相对相位

预先指定固定因子 $F_*$，目标为 $D=F_*e^{-i\Gamma Z}$。取 $F_*=F_f=e^{i\pi X/4}$ 表示带已知固定旋转的相位族；取 $F_*=I$ 表示原低能基底中的相位门。$F_*$ 不能在求出任意 $D$ 后随意选成它的对角化矩阵。

去掉共同相位后，写

$$
M=F_*^\dagger D=
\begin{pmatrix}a&-b^*\\b&a^*\end{pmatrix},
\qquad |a|^2+|b|^2=1.
$$

因此

$$
\boxed{b=0\iff D=F_*e^{-i\Gamma Z},\qquad \Gamma=-\arg a.}
$$

近似情形可用 $p=|b|^2$ 表示混合，同时有精确矩阵距离

$$
\boxed{\min_\Gamma\|M-e^{-i\Gamma Z}\|_2
=\sqrt{2-2|a|}=\sqrt{2-2\sqrt{1-p}}.}
$$

证明是对任意 $\Gamma$ 用谱范数不小于 Frobenius 范数除以 $\sqrt2$，得到距离至少为 $\sqrt{2-2\operatorname{Re}(ae^{i\Gamma})}\ge\sqrt{2-2|a|}$。选 $e^{-i\Gamma}=a/|a|$ 时，差矩阵的两条奇异值均为 $\sqrt{(1-|a|)^2+|b|^2}$，达到该下界。若 $a=0$，最近相位不唯一，距离仍为 $\sqrt2$。这个等式要求 $M$ 幺正；不能直接套到有泄漏的完整模型投影块或未严格幺正的有限阶截断上。

对于单向三段，先定义 $M_2=F_f^\dagger D_2$。由于 $YF_f=F_fZ$，

$$
F_f^\dagger D=e^{-i\alpha_3Z}M_2e^{-i\phi_1Z}.
$$

左右的对角旋转不改变非对角元的模。第一、三段在这里贡献确定的轴向转角。核心设计条件是 $(M_2)_{21}=0$，不必令其对角相位为零。

<a id="literature"></a>

## 4. 文献思想怎样解释本模型的进动与相位干涉

### 4.1 两次换基，把变化轴变成固定轴

借鉴 Fehse 等的 fast-QUAD 方法，令

$$
z=\eta(1-u),\quad y=E_1u/q,\quad
\epsilon=\sqrt{z^2+y^2},\quad
\beta=\operatorname{atan2}(y,z),\quad F(t)=e^{i\beta(t)X/2}.
$$

本路径 $\beta:0\to\pi/2$，$F(0)=I$、$F(T_2)=F_f$。用 $c=F\chi$ 换基，严格得到

$$
i\hbar\dot\chi=
\left(F^\dagger h_2F-i\hbar F^\dagger\dot F\right)\chi
=\left(\epsilon Z+\frac{\hbar\dot\beta}{2}X\right)\chi.
$$

$F$ 是低能二维空间内的换基，区别于将二维系数嵌入四维多体空间的 $\mathcal Q$。$\epsilon Z$ 是瞬时能量，$\hbar\dot\beta X/2$ 是基底旋转产生的联络项；只换基，没有额外物理近似。

若选择时间安排，使 $\delta=\hbar\dot\beta/(2\epsilon)=\delta_0>0$ 恒定，生成元成为 $\widetilde h(t)=\epsilon(t)(Z+\delta_0X)$。因此任意两时刻 $[\widetilde h(t),\widetilde h(t')]=0$。定义

$$
N_0=\frac{Z+\delta_0X}{\sqrt{1+\delta_0^2}},\quad
G=e^{-i(\arctan\delta_0)Y/2},\quad N_0=GZG^\dagger,
$$

$$
\boxed{D_2(t)=F(t)e^{-i\Phi(t)N_0/2}
=F(t)G e^{-i\Phi(t)Z/2}G^\dagger,}
\qquad
\Phi(t)=\frac{2\sqrt{1+\delta_0^2}}\hbar\int_0^t\epsilon\,dt'.
$$

为了明确 $D_2$ 的矩阵内容，令 $k=\sqrt{1+\delta_0^2}$、$\Theta=\Phi/2$，则

$$
\boxed{D_2(t)=
\begin{pmatrix}\cos(\beta/2)&i\sin(\beta/2)\\
i\sin(\beta/2)&\cos(\beta/2)\end{pmatrix}
\begin{pmatrix}
\cos\Theta-i\sin\Theta/k&-i\delta_0\sin\Theta/k\\
-i\delta_0\sin\Theta/k&\cos\Theta+i\sin\Theta/k
\end{pmatrix}.}
$$

这里两因子都是已知的普通矩阵，已经没有未处理的时间排序符号。第一因子描述能量轴方向，第二因子描述固定倾斜轴的进动。

### 4.2 两条守恒分支与相位干涉

固定轴的两条分支只积累相位；原 $Z$ 分量一般仍混合。参考标架中的转移概率为

$$
|(F_f^\dagger D_2)_{21}|^2
=\frac{\delta_0^2}{1+\delta_0^2}\sin^2\frac{\Phi_f}{2}.
$$

这对应文献式 (17)、(20) 和附录 A 的无噪声结果。对易的是活动标架中的生成元，不是原 $h_2(t)$。

固定轴投影 $\Pi_\pm=(I\pm N_0)/2$ 给出

$$
e^{-i\Phi N_0/2}=e^{-i\Phi/2}\Pi_++e^{i\Phi/2}\Pi_-.
$$

两分支的权重不变、相位相反；投回能量基底后，混合来自两项相位干涉。取 $|v_\pm(t)\rangle=F(t)G|\pm Z\rangle$，有 $D_2(t)|v_\pm(0)\rangle=e^{\mp i\Phi(t)/2}|v_\pm(t)\rangle$。这两条分支都是低能空间内的态，不涉及辅助激发。

相位干涉可以直接从振幅看出。对活动标架的输入 $|+Z\rangle$，进入 $|-Z\rangle$ 的振幅为

$$
a_-(t)=\frac{\sin\vartheta}{2}
\left(e^{-i\Phi/2}-e^{i\Phi/2}\right)
=-i\sin\vartheta\sin\frac\Phi2,\qquad
\sin\vartheta=\frac{\delta_0}{\sqrt{1+\delta_0^2}}.
$$

因此末端混合消失可以由两支的振幅相消产生，过程中并不必始终贴着一个瞬时能量本征态。

### 4.3 Bloch 球上的整个过程

设 $\boldsymbol n_0=(\sin\vartheta,0,\cos\vartheta)$。活动标架中 $\boldsymbol n_0\cdot\boldsymbol m_\chi$ 守恒，任意初态的轨迹是

$$
\boldsymbol m_\chi(t)=\boldsymbol m_\chi(0)\cos\Phi
+(\boldsymbol n_0\times\boldsymbol m_\chi(0))\sin\Phi
+\boldsymbol n_0[\boldsymbol n_0\cdot\boldsymbol m_\chi(0)](1-\cos\Phi).
$$

回到连续低能基底，$\boldsymbol m_c=R_x(-\beta)\boldsymbol m_\chi$，其中 $R_x$ 为三维主动旋转矩阵。对于初态 $|+Z\rangle$，活动标架中的三个分量为

$$
\boldsymbol m_\chi=
\left(\sin\vartheta\cos\vartheta(1-\cos\Phi),
-\sin\vartheta\sin\Phi,
\cos^2\vartheta+\sin^2\vartheta\cos\Phi\right).
$$

这同时描述进动和两支相位干涉；二者是同一幺正演化的两种表示。

![固定轴进动、相位干涉与整圈返回](../figures/fastquad_mechanism.png)

图 3 采用 $n=1$、$\delta_1=1/\sqrt{15}$，完整体现本节的整圈返回机制。图中的 $V$ 表示活动标架传播 $\widetilde D$，不是第二节的弱耦合。右图画低能内部转移概率，不是辅助泄漏。[PDF](../figures/fastquad_mechanism.pdf) · [绘图代码](../../read/code/plot_fastquad_mechanism.py)。

<a id="phase-control"></a>

## 5. 由固定轴解求末端相位

### 5.1 常 $\delta$ 对应怎样的实际波形

给定路径后，常轴条件实际规定了速度：

$$
\beta_u=\frac{E_1\eta}{\epsilon^2}
\left[\frac{(1-u)^2}{q^3}+\frac{u}{q}\right]>0,\qquad
\frac{dt}{du}=\frac{\hbar\beta_u}{2\delta_0\epsilon}.
$$

因此 $T_2=\hbar\int_0^1(\beta_u/\epsilon)du/(2\delta_0)$。为完全指定波形，定义单调函数及其逆：

$$
\sigma(u)=\frac{\displaystyle\int_0^u\frac{\beta_v(v)}{\epsilon(v)}\,dv}
{\displaystyle\int_0^1\frac{\beta_v(v)}{\epsilon(v)}\,dv},\qquad
\rho_0(s)=\sigma^{-1}(s),\quad s=t/T_2.
$$

这里 $\beta_v$ 表示对路径坐标求导。$E_1,\eta>0$ 时 $\sigma$ 严格递增，故此波形唯一。它同时给出

$$
\Phi_f=\frac\pi2\sqrt{1+\delta_0^{-2}}.
$$

### 5.2 整圈返回消除末端混合

常 $\delta$ 本身不保证末端成为相位。需要进一步令 $\sin(\Phi_f/2)=0$。选整数 $n\ge1$，

$$
\boxed{\delta_n=(16n^2-1)^{-1/2},\qquad
\Phi_f=2\pi n,\qquad D_2=(-1)^nF_f.}
$$

利用 $YF_f=F_fZ$，三段乘积逐步为

$$
D=D_3D_2D_1=(-1)^n e^{-i\alpha_3Y}F_f e^{-i\phi_1Z}
=(-1)^nF_f e^{-i(\alpha_3+\phi_1)Z}.
$$

将共同符号 $(-1)^n$ 写入半相位 $n\pi$，得到

$$
\boxed{D=F_f e^{-i\Gamma Z},\qquad
\Gamma=\phi_1+\alpha_3+n\pi.}
$$

这是低能模型内的解析可行协议，不需要额外首尾匹配。它只保证末端条件，过程中可以偏离瞬时能量分支。常轴穿越通常有非零端点速度；减小 $\delta_n$ 有利于辅助慢速，但也增加时间与累计投影修正，不能无限延长时间宣称误差消失。

<a id="phase-readout"></a>

### 5.3 等时条件下的两支相位

在 $T_1=T_2=T_3=T$ 时，第三段的有效哈密顿量 $h_3=E_1Y$ 给出确定的转角 $E_1T/\hbar$。三段合成对任意输入的作用为

$$
c_+|+Z\rangle+c_-|-Z\rangle
\longmapsto
c_+e^{-i\Gamma}F_f|+Z\rangle+c_-e^{i\Gamma}F_f|-Z\rangle,\qquad
\Gamma=\phi_1(T)+E_1T/\hbar+n\pi .
$$

$n\pi$ 给出共同符号。两支的相对相位为 $2\Gamma$，按 $2\pi$ 等价；在固定起点基底中，输出再乘几何返回矩阵 $B$。

<a id="shared-envelope"></a>

### 5.4 三段共用固定轴波形时，第一、三段的相位

取校准比值 $r_0=\eta_0/E_1>0$，其中 $\eta_0=\max_t|t_1(t)|$，$E_1>0$。三段按完全相同的速度重放同一条波形，故 $T_1=T_2=T_3=T$。令 $s=\tau/T$ 为每段各自的归一化时间。记 $U_{r_0}(s)$ 为第二段固定轴包络，$\sigma(v)$ 为到达进度 $v$ 时的时间比例，两者满足 $U_{r_0}(\sigma(v))=v$。三段共用这个包络，上升通道取 $u=U_{r_0}(s)$，下降通道取 $1-u$。[归一化时钟与波形的谐波系数](fixed_axis_waveform.md#time-harmonics)

| 段 | 弱隧穿幅度 | 校准点的动力学 |
|---|---|---|
| I | $\eta_0 u$ | $h_1=[\eta_0u^2-E_1(1-u)]Z/q(u)$，绕 $Z$ 转动 |
| II | $\eta_0(1-u)$ | 在跟随能量轴的标架中绕 $N_0$ 转动，取第 5.2 节的 $\delta_0=\delta_n$ 时有 $D_2=(-1)^nF_f$ |
| III | $0$ | $h_3=E_1Y$，绕 $Y$ 匀速转动 |

在二维低能模型内，直接把这条波形代入 $h_1$ 和 $h_3$，得到

$$
\phi_{1,0}=\frac{E_1T}{\hbar}\int_0^1
\frac{r_0U_{r_0}(s)^2-[1-U_{r_0}(s)]}{q(U_{r_0}(s))}\,ds,
\qquad \alpha_3=\frac{E_1T}{\hbar}.
$$

可进一步消去全部谐波系数。将第 5.1 节的固定轴时钟写成 $dt=\hbar w_{r_0}(v)\,dv/(2\delta_0 E_1)$，其显式权重为

$$
q(v)=\sqrt{(1-v)^2+v^2},\qquad
w_{r_0}(v)=
\frac{r_0[(1-v)^2+v q(v)^2]}
     {[r_0^2(1-v)^2q(v)^2+v^2]^{3/2}} .
$$

因此 $\sigma(v)=\int_0^v w_{r_0}(y)\,dy/\int_0^1 w_{r_0}(y)\,dy$。在第一段积分中换元 $s=\sigma(v)$，第三段代入同一重放时长 $T=t(1)$，得到一般常 $\delta_0>0$ 下的结果

$$
\boxed{\begin{aligned}
D_1&=e^{-i\phi_{1,0}Z},&
\phi_{1,0}&=\frac{1}{2\delta_0}\int_0^1
    \frac{r_0v^2-(1-v)}{q(v)}\,w_{r_0}(v)\,dv,\\
D_3&=e^{-i\alpha_3Y},&
\alpha_3&=\frac{1}{2\delta_0}\int_0^1 w_{r_0}(v)\,dv .
\end{aligned}}
$$

按校准时钟重放时，$E_1$ 与 $\eta_0$ 同倍缩放、$r_0,\delta_0$ 固定，时长 $T$ 就按反比缩放，两段累计相位均只依赖 $r_0,\delta_0$。第一段的 $Z$ 系数从 $-E_1$ 变到 $+\eta_0$，积分保留了两种转向的抵消。第三段弱隧穿关闭，$\eta_0$ 通过校准时长 $T$ 间接影响 $\alpha_3$。第二段满足整圈返回时，按第 5.2 节将 $\phi_{1,0}+\alpha_3$ 代入三段矩阵。

**按一条已经生成的波形求相位。** 令 $u=U_{r_0}(s)$、$\langle f(u)\rangle=\int_0^1 f(U_{r_0}(s))\,ds$。从同一张等时间距的波形表，求两个无量纲时间平均

$$
I_\eta=\left\langle\frac{u^2}{q(u)}\right\rangle,\qquad
I_E=\left\langle\frac{1-u}{q(u)}\right\rangle .
$$

由于 $h_1$ 在每个时刻都正比于 $Z$，第一段相位就是其有符号能量的时间平均乘以 $T/\hbar$。令 $r=\eta/E_1$，其中 $\eta$ 为实际弱隧穿峰值。三段等时时，两段相位可简写为

$$
\boxed{\alpha_3=\frac{E_1T}{\hbar},\qquad
\frac{\phi_1}{\alpha_3}=r I_\eta-I_E .}
$$

校准点取 $r=r_0$。固定这条波形、$T$ 和 $E_1$，只改变实际峰值时，两个平均都只需算一次。第一段相位对 $r$ 的斜率为 $\alpha_3 I_\eta$，其过零条件是 $r=I_E/I_\eta$。比较不同校准波形时，$T,I_\eta,I_E$ 均取各自波形的值，若同时要求第二段固定轴和第一段过零，就须满足 $r_0 I_\eta(r_0)=I_E(r_0)$。

<a id="symbolic-fixed-axis"></a>

**保留两种能量的符号解。** 以下取实际比值等于校准比值，简写 $r=r_0=\eta/E_1>0$。用 $v\in[0,1]$ 表示每段已经走到的门控进度。定义已代入固定轴时钟的两个无量纲函数

$$
J_r(v)=\int_0^v w_r(y)\,dy,\qquad
K_r(v)=\int_0^v\frac{ry^2+y-1}{q(y)}w_r(y)\,dy .
$$

同一段内时刻为 $\tau=\hbar J_r(v)/(2\delta_0 E_1)$。写 $\beta_r(v)=\operatorname{atan2}(v,r(1-v)q(v))$，在同一门控进度处三段分别为

$$
\begin{aligned}
D_1(v)&=\exp[-i K_r(v)Z/(2\delta_0)],\\
D_2(v)&=e^{i\beta_r(v)X/2}\exp[-i\beta_r(v)(Z+\delta_0 X)/(2\delta_0)],\\
D_3(v)&=\exp[-i J_r(v)Y/(2\delta_0)] .
\end{aligned}
$$

第一段转向的位置 $v_*=2/(1+\sqrt{1+4r})$，对应本段时间比例 $J_r(v_*)/J_r(1)$。第二段末端 $\beta_r(1)=\pi/2$ 对一切 $r>0$ 成立。若取一圈 $\delta_0=1/\sqrt{15}$，则 $D_2(1)=-F_f$，总动力学为 $-F_f\exp[-i\sqrt{15}(K_r(1)+J_r(1))Z/2]$。其中 $K_r(1)+J_r(1)>0$，因为 $q(y)\ge 1-y$ 且 $ry^2>0$ 对 $y>0$ 成立。这个正号指连续累计、尚未按 $2\pi$ 取模的角。公共段长 $T=\hbar J_r(1)/(2\delta_0 E_1)$ 仍含绝对能标。

如需完全消去定积分，可用以下收敛级数计算同一符号解。令 $P(y)=r^2(1-y)^2q(y)^2+y^2$、$H(y)=(1-y)^2+yq(y)^2$、$M=\max(1,r^2)$，并写 $A(y)=1-P(y)/M$、$B_q(y)=2y(1-y)$。对多项式 $f(y)=\sum_j f_j y^j$，记 $L_v[f]=\sum_j f_jv^{j+1}/(j+1)$。则

$$
\begin{aligned}
c_m&=\binom{2m}{m}4^{-m},\\
J_r(v)&=\frac{r}{M^{3/2}}\sum_{n\ge0}(2n+1)c_n\,L_v[H A^n],\\
K_r(v)&=\frac{r}{M^{3/2}}\sum_{n,m\ge0}(2n+1)c_nc_m\,
L_v[H(ry^2+y-1)A^n B_q^m].
\end{aligned}
$$

这些式子分别展开 $P^{-3/2}$ 和 $q^{-1}=(1-B_q)^{-1/2}$。在闭区间上 $0<P\le M$、$0\le B_q\le1/2$，每个固定正 $r$ 对应一致绝对收敛的二项式展开，故可逐项求原函数。每项只需要多项式运算。

<a id="evaluated-fixed-axis"></a>

### 5.5 把等能量点的固定轴波形代入三段动力学

取 $\eta_0=E_1>0$，三段按同一物理时长 $T$ 重放[完整固定轴波形](gate_waveform_001.md)。归一化包络 $u(t/T)$ 在这个比值处已经确定。沿该包络取时间平均，得到 $I_\eta=0.319460724$、$I_E=0.714232953$。第 5.4 节的时钟则给出 $E_1T/\hbar\simeq0.890028831/\delta_0$。从而任意正的常 $\delta_0$ 下，三个段末矩阵可直接写为

$$
\begin{aligned}
D_1(T)&\simeq \exp\!\left(+i\,\frac{0.351358666}{\delta_0} Z\right),\\
D_2(T)&=e^{i\pi X/4}
 \exp\!\left[-i\,\frac{\pi}{4\delta_0}(Z+\delta_0X)\right],\\
D_3(T)&\simeq \exp\!\left(-i\,\frac{0.890028831}{\delta_0} Y\right).
\end{aligned}
$$

小数为时钟和相位积分的数值，$1/\delta_0$ 的标度在二维模型内精确。共同放大 $E_1$ 和 $\eta_0$ 并按固定轴时钟缩短三段时长，三个段末矩阵均保持相同。

取一圈条件 $\delta_0=1/\sqrt{15}$，每段时长为 $T\simeq3.447067\,\hbar/E_1$。各段内的时间 $\tau$ 分别从零计起。

1. 第一段沿 $Z$ 的有符号能量为 $E_1(u^2+u-1)/q(u)$。波形走到 $u_*=(\sqrt5-1)/2$ 时转向，此时 $\tau_*/T\simeq0.758211$，相位达到最小值 $\phi_1(\tau_*)\simeq-1.779838$ rad；余下时段回升至 $\phi_1(T)\simeq-1.360806$ rad。
2. 第二段令 $\beta(\tau)=\operatorname{atan2}(u,(1-u)q(u))$、$N_0=(X+\sqrt{15}Z)/4$。传播为 $D_2(\tau)=e^{i\beta(\tau)X/2}e^{-2i\beta(\tau)N_0}$。活动标架中的 Bloch 进动角为 $4\beta$，两条固定轴分支的相位为 $\mp2\beta$。$\beta(T)=\pi/2$ 时两支均乘 $-1$，故 $D_2(T)=-F_f$。
3. 第三段沿 $Y$ 匀速转动，$\alpha_3(\tau)=3.447067\,\tau/T$ rad（系数取近似值）。同一包络在这段切换强门控，低能劈裂始终由 $E_1$ 给出。

利用 $F_f ZF_f^\dagger=Y$，末端三段合成 **$D_3D_2D_1\simeq-F_f e^{-i\,2.086261 Z}$**。输出负支相位减正支相位为 $4.172521$ rad，按 $2\pi$ 等价。直接积分第二段原二维矩阵方程后再合成，所得三段末端矩阵与使用未舍入相位的该式相差小于 $10^{-12}$（谱范数）。

<a id="series"></a>

## 6. 我们的级数方案：从完整初值问题到递推

### 6.1 任意联动波形的完整传播

以 $s=t/T_2$ 参数化第二段，$u=\rho(s)$。定义

$$
b(s)=1-\rho(s),\quad g(s)=\rho(s)/q(\rho(s)),\quad
P(s)=\int_0^s b(v)\,dv,\quad
\nu=\eta T_2/\hbar,\quad \alpha=E_1T_2/\hbar.
$$

初值方程为 $iD_2'=(\nu bZ+\alpha gY)D_2$。提出 $Z$ 传播，写 $D_2=e^{-i\nu PZ}W$，则

$$
W'=\alpha
\begin{pmatrix}
0&-g e^{2i\nu P}\\
g e^{-2i\nu P}&0
\end{pmatrix}W,\qquad W(0)=I.
$$

积分方程是 $W(s)=I+\alpha\int_0^sK_\nu(v)W(v)\,dv$，其中 $K_\nu$ 为上式不含 $\alpha$ 的反 Hermitian 核。反复代入右端，得到保留时间顺序的 Dyson–Volterra 级数。定义

$$
J_0=1,\qquad
J_m(s;\nu)=\int_0^s g(v)e^{2i\nu P(v)}J_{m-1}(v;-\nu)\,dv,
$$

$$
\mathsf C_\nu=\sum_{n=0}^\infty(-1)^n\alpha^{2n}J_{2n},\qquad
\mathsf S_\nu=\sum_{n=0}^\infty(-1)^n\alpha^{2n+1}J_{2n+1}.
$$

对实物理参数，完整矩阵为

$$
\boxed{
D_2(s)=
\begin{pmatrix}
e^{-i\nu P}\mathsf C_\nu&-e^{-i\nu P}\mathsf S_\nu\\
e^{i\nu P}\mathsf S_\nu^*&e^{i\nu P}\mathsf C_\nu^*
\end{pmatrix},\qquad
|\mathsf C_\nu|^2+|\mathsf S_\nu|^2=1.
}
$$

递推也可写成显式有序积分：

$$
J_m(s;\nu)=\int_{0<s_m<\cdots<s_1<s}
\prod_{j=1}^m g(s_j)
\exp\!\left[2i\nu\sum_{j=1}^m(-1)^{j+1}P(s_j)\right]
\,ds_1\cdots ds_m.
$$

偶数次 $Y$ 作用回到原 $Z$ 分量，奇数次作用进入另一分量，因此分别形成 $\mathsf C,\mathsf S$。这描述相干振幅的有序作用历史。

### 6.2 收敛、参数延拓与有限阶求值

每个 $J_m$ 都依赖整条波形。对实 $\nu$，有序积分域给出 $|J_m|\le(\int|g|)^m/m!$，所以全阶级数在任意有限 $\alpha$ 下绝对收敛。固定波形并令 $E(x)=xE_1$，就是 $\alpha\mapsto x\alpha$ 的整解析构造；各阶导数由方程决定，不是从 $E_1=0$ 的一个数值猜出。

若把 $x$ 延拓为复数，矩阵下行须写成 $e^{i\nu P}(\mathsf S_{-\nu},\mathsf C_{-\nu})$，两个函数仍使用同一复参数 $x\alpha$。只有在实物理参数上，反号参数才可替换成上式的复共轭；含复共轭的写法本身不能作为复解析定义。

若截到总次数 $M$，令 $L=|\alpha|\int_0^1|g|ds$，则

$$
\|D_2-D_2^{(M)}\|_2\le e^L\frac{L^{M+1}}{(M+1)!}.
$$

实际使用级数时，先由同一条波形求 $b,g,P$，再从 $J_0=1$ 逐阶计算带变上限的积分，最后分别累加偶数阶、奇数阶，重建整个 $D_2(s)$。这里保留全过程的积分上限，不能先把各个脉冲替换成一个总面积而丢掉顺序。

全阶收敛不要求 $\alpha\ll1$；累计作用较大时，达到给定精度可能需要更多阶。有限截断一般不严格幺正，必须结合余项界和求积误差判断精度。常 $\delta_n$ 波形给出 $L=1/(2\delta_n)$，可用于选择截断阶数；这只是二维计算误差，不含物理投影误差。

### 6.3 从级数读出待证明的相位条件

令 $p=\nu P(1)$，在末端用 $M_2=F_f^\dagger D_2$ 相乘：

$$
(M_2)_{21}=\frac{e^{ip}\mathsf S_\nu^*-i e^{-ip}\mathsf C_\nu}{\sqrt2},
\qquad
(M_2)_{11}=\frac{e^{-ip}\mathsf C_\nu-i e^{ip}\mathsf S_\nu^*}{\sqrt2}.
$$

因此寻找允许波形的设计方程就是

$$
\boxed{e^{ip}\mathsf S_\nu^*-i e^{-ip}\mathsf C_\nu=0.}
$$

对一般波形，这是两个实条件。本文采用常 $\delta_n$ 构造，第 7 节将直接证明其成立；无需再对当前解析协议数值求根。成立时 $|(M_2)_{11}|=1$，

$$
\phi_2=-\arg(M_2)_{11},\qquad
D_2=F_f e^{-i\phi_2Z},\qquad
\Gamma=\phi_1+\phi_2+\alpha_3.
$$

只要求 $|\mathsf C|=|\mathsf S|=1/\sqrt2$ 不够，还要满足上面的相位关系。有限截断只能在余项控制下判断近似成立。

<a id="series-proof"></a>

## 7. 把文献条件代入级数，证明相位结果

### 7.1 代入常 $\delta$ 条件，恢复文献闭式

常 $\delta$ 首先是对递推核中两条脉冲的微分约束。记无量纲能量 $r=\sqrt{(\nu b)^2+(\alpha g)^2}$、$\beta=\operatorname{atan2}(\alpha g,\nu b)$，撇号表示对 $s$ 求导，则

$$
\boxed{\delta(s)=\frac{\beta'}{2r}
=\frac{\nu\alpha\,[bg'-gb']}{2[(\nu b)^2+(\alpha g)^2]^{3/2}}=\delta_0.}
$$

因此它不表示 $b/g$ 恒定，而是规定这个方向的转动速度与能量大小的比例。取本路径的 $\beta(0)=0$、$\delta_0>0$，用 $\beta$ 作积分变量，令 $p=\nu P$，便有

$$
dp=\nu b\,ds=\frac{\cos\beta}{2\delta_0}d\beta,
\qquad \alpha g\,ds=\frac{\sin\beta}{2\delta_0}d\beta,
\qquad \boxed{p(\beta)=\frac{\sin\beta}{2\delta_0}.}
$$

这给出与原递推的直接对应。对实物理参数，定义已包含权重的系数
$\mathcal I_m(\beta)=\alpha^mJ_m(s(\beta);\nu)$，则

$$
\boxed{\mathcal I_0=1,\qquad
\mathcal I_m(\beta)=\frac1{2\delta_0}\int_0^\beta
\sin\theta\,e^{i\sin\theta/\delta_0}
\mathcal I_{m-1}(\theta)^*\,d\theta,}
$$

$$
\mathsf C_\nu=\sum_{n\ge0}(-1)^n\mathcal I_{2n},\qquad
\mathsf S_\nu=\sum_{n\ge0}(-1)^n\mathcal I_{2n+1}.
$$

所以常 $\delta$ 的含义在级数中已经可见：两条核的幅度和累计相位不再独立，全部带权系数由 $\beta,\delta_0$ 确定。这里没有任何“高阶逐项为零”的结论。

要显式求和，从这个积分方程恢复其初值方程，得到

$$
i\frac{dD_2}{d\beta}=\frac{\cos\beta\,Z+\sin\beta\,Y}{2\delta_0}D_2.
$$

令 $\widetilde D=F^\dagger D_2$、$F=e^{i\beta X/2}$，同一初值问题进一步变为常系数方程：

$$
i\frac{d\widetilde D}{d\beta}=A_0\widetilde D,
\qquad A_0=\frac{Z+\delta_0X}{2\delta_0},\qquad
\widetilde D(0)=I.
$$

此时重新组织的有序级数逐阶就是 $(-i\beta A_0)^m/m!$。由 $A_0^2=(1+\delta_0^2)I/(4\delta_0^2)$，偶数阶和奇数阶分别求和为余弦、正弦，得到

$$
\boxed{D_2(\beta)=e^{i\beta X/2}
\left[\cos\Theta\,I-i\sin\Theta\,
\frac{Z+\delta_0X}{\sqrt{1+\delta_0^2}}\right],
\quad \Theta=\frac{\sqrt{1+\delta_0^2}}{2\delta_0}\beta.}
$$

这是原 $J_m$ 级数的全阶求和；重新组织后的幂次不应与原来按 $\alpha$ 的阶数逐项混同。为直接核对两个特殊函数，在 $\beta_f=\pi/2$ 处令 $k=\sqrt{1+\delta_0^2}$、$\Theta_f=\pi k/(4\delta_0)$，则

$$
\boxed{
\begin{aligned}
\mathsf C_\nu(1)&=\frac{e^{i/(2\delta_0)}}{\sqrt2}
\left[\cos\Theta_f+\frac{\delta_0-i}{k}\sin\Theta_f\right],\\
\mathsf S_\nu(1)&=\frac{e^{i/(2\delta_0)}}{\sqrt2}
\left[\frac{1+i\delta_0}{k}\sin\Theta_f-i\cos\Theta_f\right].
\end{aligned}}
$$

代回第 6 节的复设计方程，其混合振幅严格化为

$$
\boxed{(F_f^\dagger D_2)_{21}
=-i\frac{\delta_0}{\sqrt{1+\delta_0^2}}\sin\Theta_f.}
$$

常 $\delta$ 因而把一般的复杂时间排序约束化成一个固定方向的正弦振幅；它本身不保证振幅为零。再取 $\Theta_f=n\pi$，才恢复第 5 节的 $\delta_n=(16n^2-1)^{-1/2}$ 和整圈返回结果。

以上等式针对为指定 $E_1,\eta,T_2$ 设计的同一条波形。固定该波形再令 $E(x)=xE_1$，通常只有设计点满足常 $\delta$；不能把这里的全阶闭式当作固定核在所有 $x$ 上都成立的表达。原始级数仍可继续计算其他 $x$。

在同一常 $\delta$ 波形上，两种方法给出相同的完整矩阵。文献方法负责构造，级数负责证明等价；有限阶计算另外需要控制截断与求积误差。

### 7.2 直接核验特殊函数，闭合级数证明

可以不只比较末端结果，而是验证整个过程中两个特殊函数满足原递推对应的方程。记 $c_\beta=\cos(\beta/2)$、$s_\beta=\sin(\beta/2)$、$k=\sqrt{1+\delta_0^2}$、$\Theta=k\beta/(2\delta_0)$、$p=\sin\beta/(2\delta_0)$。候选全阶和为

$$
\begin{aligned}
\mathsf C(\beta)&=e^{ip}\left[c_\beta\cos\Theta
+\frac{\delta_0s_\beta-i c_\beta}{k}\sin\Theta\right],\\
\mathsf S(\beta)&=e^{ip}\left[\frac{s_\beta+i\delta_0c_\beta}{k}\sin\Theta
-i s_\beta\cos\Theta\right].
\end{aligned}
$$

对实物理参数，直接求导可核验

$$
\frac{d\mathsf C}{d\beta}
=-\frac{\sin\beta}{2\delta_0}e^{i\sin\beta/\delta_0}\mathsf S^*,\qquad
\frac{d\mathsf S}{d\beta}
=\frac{\sin\beta}{2\delta_0}e^{i\sin\beta/\delta_0}\mathsf C^*,
\qquad (\mathsf C,\mathsf S)_{\beta=0}=(1,0).
$$

这是第 6 节原矩阵积分方程换元后的初值问题。反复代入其积分形式，恰好恢复 $\mathcal I_m$ 的递推及奇偶两条级数。对 $0\le\beta\le\pi/2$，

$$
|\mathcal I_m(\beta)|\le\frac{L(\beta)^m}{m!},\qquad
L(\beta)=\frac{1-\cos\beta}{2\delta_0}.
$$

故级数一致绝对收敛；其和满足该初值问题。将共轭分量一并写入矩阵后，这是具有唯一解的线性初值问题，因此候选闭式就是原级数的全阶和。这证明的是完整矩阵，而不是只证明两种方法得到相同的读出或相位数值。

最后取 $\beta_f=\pi/2$、$\Theta_f=n\pi$，立即得到

$$
\mathsf C(1)=\frac{(-1)^n e^{i/(2\delta_n)}}{\sqrt2},\qquad
\mathsf S(1)=-\frac{i(-1)^n e^{i/(2\delta_n)}}{\sqrt2},
\quad\Longrightarrow\quad D_2=(-1)^nF_f.
$$

依时间顺序取 $D_3D_2D_1$，由 $YF_f=F_fZ$ 得 $D=F_f e^{-i\Gamma Z}$，与第 5 节的固定轴解一致。

<a id="variable-delta"></a>

### 7.3 非常数 delta：变轴进动与分支混合的精确表达

本节均在同一个领先二维模型内讨论，取 $\epsilon(t)>0$、分段光滑控制。先考虑光滑区间。保持 $F=e^{i\beta X/2}$、$c=F\chi$，无须假设 $\delta$ 常数，就有

$$
\boxed{i\hbar\dot\chi=\widetilde h(t)\chi,\qquad
\widetilde h(t)=\epsilon(t)[Z+\delta(t)X],\qquad
\delta(t)=\frac{\hbar\dot\beta(t)}{2\epsilon(t)}.}
$$

固定轴被替换为瞬时轴 $\boldsymbol n(t)=(\delta(t),0,1)/\sqrt{1+\delta(t)^2}$。令 $\mathcal E(t)=\epsilon(t)\sqrt{1+\delta(t)^2}$，则

$$
\dot{\boldsymbol m}_\chi=\frac{2\mathcal E}{\hbar}\boldsymbol n(t)\times\boldsymbol m_\chi,
\qquad
\frac{d}{dt}(\boldsymbol n\cdot\boldsymbol m_\chi)
=\dot{\boldsymbol n}\cdot\boldsymbol m_\chi.
$$

态始终作局部进动，但轴也在动，轨迹一般不再是某根固定轴周围的圆。进一步跟随这根轴，取

$$
\vartheta(t)=\arctan\delta(t),\qquad
G(t)=e^{-i\vartheta(t)Y/2},\qquad \chi=G\zeta.
$$

由 $GZG^\dagger=\boldsymbol n\cdot\boldsymbol\sigma$，得到精确方程

$$
\boxed{i\hbar\dot\zeta=
\left[\underbrace{\mathcal E(t)Z}_{\text{相位积累}}
-\underbrace{\frac{\hbar\dot\vartheta(t)}2Y}_{\text{轴转动产生的混合}}\right]\zeta,
\qquad \dot\vartheta=\frac{\dot\delta}{1+\delta^2}.}
$$

这是非常数与常数情形的直接区别。相位仍可明确提出，但跟随轴的坐标变换额外产生非对角联络。定义

$$
\Theta(t)=\frac1\hbar\int_0^t\mathcal E(v)\,dv,\qquad
\zeta(t)=e^{-i\Theta(t)Z}\begin{pmatrix}a_+(t)\\a_-(t)\end{pmatrix}.
$$

剩余系数精确满足

$$
\boxed{\dot a_+=\frac{\dot\vartheta}{2}e^{2i\Theta}a_-,\qquad
\dot a_-=-\frac{\dot\vartheta}{2}e^{-2i\Theta}a_+.}
$$

一般情况下，两支不仅积相位，还交换振幅。完整传播可写成

$$
\boxed{D_2(t)=F(t)G(t)e^{-i\Theta(t)Z}\mathcal M(t)G^\dagger(0),}
$$

$$
\mathcal M(t)=\mathcal T\exp\left\{
\frac{i}{2}\int_0^t\dot\vartheta(v)
\left[Y\cos2\Theta(v)+X\sin2\Theta(v)\right]dv\right\},\qquad\mathcal M(0)=I.
$$

这里采用第二段 $F(0)=I$；末端右侧的 $G^\dagger(0)$ 不可漏掉。该式是精确分解，并未声称一般的 $\mathcal M$ 已被求成初等函数。它将变化来源明确集中在 $\dot\vartheta$。若 $\delta=\delta_0$，则 $G$ 固定、$\mathcal M(t)=I$，立即恢复前文的固定轴解，且 $2\Theta=\Phi$。

更精确的必要性可由对易子证明：

$$
\boxed{[\widetilde h(t),\widetilde h(s)]
=2i\epsilon(t)\epsilon(s)[\delta(s)-\delta(t)]Y.}
$$

因为 $\epsilon>0$，所有时刻两两对易，当且仅当 $\delta$ 为常数。等价地，在上述指定活动标架中，存在一根全过程固定的进动轴，或在跟随瞬时轴的标架中对任意初态均只有分支相位积累，均要求 $\dot\vartheta=0$。这不排除非常数波形在末端通过干涉消除混合，也不排除进一步换基后出现其他可解结构。

### 7.4 为什么不能说“只有常 delta 时级数才可解”

第 6 节的 $J_m$ 级数适用于任意有限时长的可积波形，不以常 $\delta$ 为条件。若 $\beta$ 严格单调且 $\delta(\beta)>0$，还可将第 7.1 节推广为

$$
\begin{aligned}
p(\beta)&=\nu P(s(\beta))=\int_0^\beta\frac{\cos v}{2\delta(v)}\,dv,\\
\mathcal I_0&=1,\\
\mathcal I_m(\beta)&=\int_0^\beta\frac{\sin v}{2\delta(v)}
e^{2ip(v)}\mathcal I_{m-1}(v)^*\,dv.
\end{aligned}
$$

只要 $L(\beta)=\int_0^\beta|\sin v/[2\delta(v)]|dv$ 有限，仍有 $|\mathcal I_m|\le L^m/m!$，奇偶级数依旧绝对一致收敛。如果暂停使 $\delta=0$、$\beta$ 不能作局部时间坐标，应回到原时间或 $s$ 的递推，不能把换元失效误认为传播无解。

在 $\beta$ 坐标中，活动标架的方程为

$$
i\frac{d\widetilde D}{d\beta}=A(\beta)\widetilde D,
\qquad A(\beta)=\frac X2+\frac{Z}{2\delta(\beta)}.
$$

其有序级数开头两阶为

$$
\widetilde D=I-i\int_0^\beta A(v)dv
-\int_0^\beta dv_1\int_0^{v_1}dv_2\,A(v_1)A(v_2)+\cdots.
$$

常 $\delta_0$ 时 $A=A_0$，第 $m$ 阶就是 $(-i\beta A_0)^m/m!$，由 $A_0^2\propto I$ 可全阶求和。非常数时，

$$
[A(v_1),A(v_2)]=\frac{i}{2}
\left[\frac1{\delta(v_1)}-\frac1{\delta(v_2)}\right]Y,
$$

第二阶就出现普通无序指数缺少的对易子贡献，不能继续直接按同一个常矩阵的幂求和。这说明简化为何成立，而不是证明其他求和方法不存在。

在这条路径上，常 $\delta$ 是给定活动标架中全程固定轴的充要条件。偏离校准点后，第 6 节的级数和第 7.3 节的变轴方程仍可用于求解。[标定点附近的分支方程](../research/fixed_E_ratio_checks.md#branch-flips)

<a id="errors"></a>

## 8. 哪些结论精确，哪些还受物理近似限制

### 8.1 三种误差必须分开

| 层次 | 精确内容 | 需要控制的误差 |
|---|---|---|
| 二维内部动力学 | 文献闭式与全阶级数严格一致 | 指定波形偏差、参数误差 |
| 级数数值求值 | 给定波形的收敛递推 | 截断和求积误差 |
| 二维模型相对完整四维模型 | 基底变换与投影恒等式 | 辅助跃迁、虚跃迁和累计相位修正 |

“级数精确”不等于“物理投影精确”。同样，末端辅助泄漏很小，不等于完整逻辑矩阵已经准确。

第二段的参考辅助能隙为 $2Cq$。取 $W_*=\sqrt{E_1^2+\eta^2}$，需检查弱耦合尺度 $W_*/C$、速度指标 $\hbar|\dot u|/(2Cq^3)$ 以及整个协议的累计修正。常 $\delta_n$ 波形在两端有非零速度，其连接处需按实际波形评估。[误差估计与完整矩阵核验方法](../../read/error_bounds.md)

已有校准波形的二维末端矩阵核验和邻域分支读出核验；部分参数路径还做过固定宇称四维传播。由二维局部响应推广到完整模型时，需要估计同一协议下的投影误差。[校准记录](gate_waveform_001.md) · [邻域核验](../research/fixed_E_ratio_checks.md#near-balance) · [既有四维对照](exchange_symmetry.md)
