# 模型与低能投影：两个保留态、连续基底和几何返回

本篇说明主推导使用的二维模型从何而来。相位构造及级数证明统一见[完整正文](../dynamic/theory/phase_control_derivation.md)，物理近似的条件见[误差与适用范围](error_bounds.md)。

[模型](#sec-1) · [两个低能态与平行输运](#sec-2) · [传播与几何返回](#sec-3)

<a id="sec-1"></a>

## 1. 模型、控制路径与表示层级

采用[原模型记录](../model.md)与[PRB 111](../arts/prb111.pdf)中的二次 Majorana 哈密顿量：

$$
H=H_0+V,\qquad
H_0=i\gamma_a(d\gamma_b+u_2\gamma_2-u_3\gamma_3),\qquad
V=i\gamma_1(u_1\gamma_b+e\gamma_2).
$$

约定 $\{\gamma_i,\gamma_j\}=2\delta_{ij}$，$e=E_1$、$\eta=|t_1|_{\max}$、$C=E_0=t_c$，物理耦合为实数。各段路径坐标 $a=u\in[0,1]$，$b=1-a$、$q=\sqrt{a^2+b^2}$、$g=a/q$。

| 段 | $d$ | $u_2$ | $u_3$ | $u_1$ |
|---|---|---|---|---|
| I | $Cb$ | $Ca$ | $0$ | $\eta a$ |
| II | $0$ | $Cb$ | $Ca$ | $\eta b$ |
| III | $Ca$ | $0$ | $Cb$ | $0$ |

始终满足 $u_1=(\eta/C)u_2$。这里指定的是路径；时间安排 $a=a_j(t/T_j)$ 可以不同，局部路径坐标均从零到一。原余弦时间安排是一个特例，当前主线采用正文规定的常 $\delta$ 第二段。

| 表示 | 维数与作用对象 | 辅助激发 |
|---|---|---|
| 领先低能传播 $D$ | $2\times2$，两个保留多体态的系数 | 近似排除 |
| 完整固定宇称传播 | $4\times4$，六个 Majorana（含旁观模）的固定宇称多体态 | 保留 |
| 活动 Majorana 算符传播 | $5\times5$ 实正交矩阵，作用于五个算符的系数 | 保留 |

后两种表示描述同一二次模型的不同对象。五维算符传播不是五个多体态；级数全阶精确求解二维模型，也不意味着辅助投影精确。

<a id="sec-2"></a>

## 2. 参考低能空间、移动基底与有效哈密顿量

<a id="sec-2-1"></a>

### 2.1 辅助模式与两个保留态

令

$$
R=\sqrt{d^2+u_2^2+u_3^2}=Cq\ge C/\sqrt2,\qquad
\gamma_c=\frac{d\gamma_b+u_2\gamma_2-u_3\gamma_3}{R},\qquad
f_{\rm aux}=\frac{\gamma_a+i\gamma_c}{2}.
$$

则 $H_0=R(2n_{\rm aux}-1)$，辅助激发能为 $2R$。所谓低能投影，是近似保持 $n_{\rm aux}=0$；它不是按原始量子点与纳米线的位置直接划分空间，也不是禁止一个量子点同时耦合多个 Majorana。

参考投影为

$$
P_0=\frac{1-i\gamma_a\gamma_c}{2}.
$$

以总偶宇称为例，加入不参与耦合的旁观 Majorana $\gamma_4$，定义

$$
f_L=\frac{\gamma_1+i\widetilde\gamma_2}{2},\qquad
f_R=\frac{\widetilde\gamma_3+i\gamma_4}{2}.
$$

这里 $\widetilde\gamma_2,\widetilde\gamma_3$ 是与 $\gamma_c$ 正交的两个连续随动模式，下一节给出其构造。

| 多体态 $\lvert n_{\rm aux},n_L,n_R\rangle$ | $H_0$ 能量 | 处理 |
|---|---|---|
| $\lvert0,0,0\rangle$ | $-R$ | 保留 |
| $\lvert0,1,1\rangle$ | $-R$ | 保留 |
| $\lvert1,0,1\rangle$ | $+R$ | 投影排除 |
| $\lvert1,1,0\rangle$ | $+R$ | 投影排除 |

$H_0$ 不依赖 $n_L,n_R$，因此 $\lvert0,1,1\rangle$ 并不比 $\lvert0,0,0\rangle$ 多出参考激发能。计数为六个 Majorana 的八个多体态，经固定宇称剩四个，再经辅助未激发条件剩两个。总奇宇称下也剩两个；不固定宇称则低能空间是四维。

简并是 $H_0$ 的性质。弱耦合 $V$ 可以在这两个参考态之间产生劈裂和混合，并不要求完整 $H$ 保持两重简并。近似条件是弱耦合相对辅助能隙小、强控制相对辅助能隙缓慢；不要求低能内部运动也绝热。

<a id="sec-2-2"></a>

### 2.2 连续平行输运标架

这里的平行输运是对基底的选择：基底跟随参考低能空间移动，但没有该空间内部的额外旋转。投影本身只确定空间；还须指定基底的输运规则。当前脉冲满足 $R\ge C/\sqrt2>0$，故固定总宇称扇区中的 $P_0(t)$ 是光滑、秩保持为二的正交投影。

给定起点基底 $\mathcal Q(0)$，满足 $P_0(0)\mathcal Q(0)=\mathcal Q(0)$ 与 $\mathcal Q^\dagger(0)\mathcal Q(0)=I_2$，可以直接用线性方程构造

$$
\boxed{
\dot{\mathcal Q}(t)=[\dot P_0(t),P_0(t)]\mathcal Q(t).
}
$$

由于 $P_0$ 与 $\dot P_0$ 均为 Hermitian，$[\dot P_0,P_0]$ 为反 Hermitian，所以该方程保持两列正交归一。又由 $P_0^2=P_0$ 求导可得

$$
P_0\dot P_0P_0=0.
$$

这个演化保持 $P_0\mathcal Q=\mathcal Q$。在该空间内，$[\dot P_0,P_0]\mathcal Q=\dot P_0\mathcal Q$，因此

$$
\mathcal Q^\dagger\dot{\mathcal Q}
=\mathcal Q^\dagger\dot P_0\mathcal Q
=\mathcal Q^\dagger P_0\dot P_0P_0\mathcal Q=0.
$$

这说明给定起点基底后，沿当前有限时间路径确实可以连续构造平行输运标架；这里没有对完整模型再作物理近似。

**三段模式标架的显式检验。** 每段定义局部角 $\cos\theta=b/q$、$\sin\theta=a/q$，从 $0$ 变至 $\pi/2$，并简记 $c_\theta=\cos\theta$、$s_\theta=\sin\theta$。所有向量均相对于固定坐标 $(\gamma_b,\gamma_2,\gamma_3)$，点号为物理时间导数：

| 段 | $\boldsymbol n$ | $\boldsymbol f_1$ | $\boldsymbol f_2$ | $\dot{\boldsymbol f}_1$ | $\dot{\boldsymbol f}_2$ |
|---|---|---|---|---|---|
| I | $(c_\theta,s_\theta,0)$ | $(-s_\theta,c_\theta,0)$ | $(0,0,1)$ | $-\dot\theta\boldsymbol n$ | $0$ |
| II | $(0,c_\theta,-s_\theta)$ | $(-1,0,0)$ | $(0,s_\theta,c_\theta)$ | $0$ | $\dot\theta\boldsymbol n$ |
| III | $(s_\theta,0,-c_\theta)$ | $(-c_\theta,0,-s_\theta)$ | $(0,1,0)$ | $\dot\theta\boldsymbol n$ | $0$ |

其中第二段的非零导数为 $\dot{\boldsymbol f}_2=\dot\theta(0,c_\theta,-s_\theta)=\dot\theta\boldsymbol n$；第三段为 $\dot{\boldsymbol f}_1=\dot\theta(s_\theta,0,-c_\theta)=\dot\theta\boldsymbol n$。每段的导数均为零或沿法向，故 $\boldsymbol f_i\cdot\dot{\boldsymbol f}_j=0$ 对所有 $i,j=1,2$ 成立。

段间的法向和两根轴也连续，具体为

| 衔接位置 | 共同的 $\boldsymbol n$ | 共同的 $\boldsymbol f_1$ | 共同的 $\boldsymbol f_2$ |
|---|---|---|---|
| I 终点 = II 起点 | $(0,1,0)$ | $(-1,0,0)$ | $(0,0,1)$ |
| II 终点 = III 起点 | $(0,0,-1)$ | $(-1,0,0)$ | $(0,1,0)$ |

局部角在各段重新从零开始只是时间参数的定义，没有重置几何标架。模式标架与多体态基底是两个不同层次的表示，多体态按上述输运方程和连续相位约定选取，因此也满足 $\mathcal Q^\dagger\dot{\mathcal Q}=0$。

该结论针对一条给定路径，不要求在整个多维参数空间中存在统一的平坦基底。即使 $P_0(T)=P_0(0)$，通常仍有 $\mathcal Q(T)=\mathcal Q(0)B$；局部平行与闭环 holonomy 可以同时成立。非零 $E_1,t_1$ 的作用保留在 $h_K$ 中，并不要求实际态的系数保持不变。弱耦合和辅助绝热条件控制的是低能约化的物理误差，而不是这种参考标架能否沿路径构造。

![控制路径、模式方向与闭环标架变化](figures/parallel_transport/parallel_transport_frame.png)

图中的模式方向是 Majorana 线性组合的系数向量，不是两个多体基态本身。$\mathcal Q(t)$ 则以多体态为列，在固定宇称空间中是 $4\times2$ 矩阵。

<a id="sec-2-3"></a>

### 2.3 弱耦合投影与三段有效作用

令 $\boldsymbol\Gamma=(\gamma_b,\gamma_2,\gamma_3)$，$\widetilde\gamma_j=\boldsymbol f_{j-1}\cdot\boldsymbol\Gamma$（$j=2,3$）。把弱耦合向量 $\boldsymbol w=(u_1,e,0)$ 分解为

$$
\omega=\boldsymbol w\cdot\boldsymbol n,\quad
w_i=\boldsymbol w\cdot\boldsymbol f_i,\qquad
V=\underbrace{i\omega\gamma_1\gamma_c}_{V_{\rm off}}
+\underbrace{i\gamma_1(w_1\widetilde\gamma_2+w_2\widetilde\gamma_3)}_{V_{\rm in}}.
$$

$P_0V_{\rm off}P_0=0$ 是精确的投影恒等式；忽略该项引起的虚跃迁及真实激发才是物理近似，不能从零投影推出完整动力学中没有间接作用。

起点约定

$$
X=-i\gamma_2\gamma_3,\quad
Y=-i\gamma_3\gamma_1,\quad Z=-i\gamma_1\gamma_2.
$$

沿连续标架输运后，$-i\gamma_1\widetilde\gamma_2$ 对应固定矩阵 $Z$，$-i\widetilde\gamma_3\gamma_1$ 对应 $Y$。因而

$$
h_K=\mathcal Q^\dagger V\mathcal Q=-w_1Z+w_2Y.
$$

逐段代入方向向量，得到

| 段 | $w_1$ | $w_2$ | $h_K$ |
|---|---|---|---|
| I | $(-\eta a^2+eb)/q$ | $0$ | $(\eta a^2-eb)Z/q$ |
| II | $-\eta b$ | $eg$ | $\eta bZ+egY$ |
| III | $0$ | $e$ | $eY$ |

![弱耦合在辅助方向和剩余方向上的分解](figures/parallel_transport/weak_coupling_projection.png)

<a id="sec-2-4"></a>

### 2.4 提取共同能量，保留相对动力学

在固定总宇称扇区内，取 $P_0$ 所选二维空间的一组平行输运基底，写成 $\mathcal Q=(|q_0\rangle,|q_1\rangle)$，满足

$$
\mathcal Q^\dagger\mathcal Q=I_2,\qquad
\mathcal Q\mathcal Q^\dagger=P_0,\qquad
\mathcal Q^\dagger\dot{\mathcal Q}=0.
$$

用 $c_{\rm raw}$ 表示提取共同相位之前的系数。将 $|\psi\rangle\simeq\mathcal Qc_{\rm raw}$ 代入薛定谔方程并左乘 $\mathcal Q^\dagger$，得

$$
i\hbar\dot c_{\rm raw}
=\left[\mathcal Q^\dagger H\mathcal Q
-i\hbar\mathcal Q^\dagger\dot{\mathcal Q}\right]c_{\rm raw}
=\left[-R(t)I_2+h_K(t)\right]c_{\rm raw},\qquad
h_K=\mathcal Q^\dagger V\mathcal Q.
$$

其中 $H_0|q_j\rangle=-R(t)|q_j\rangle$，所以 $(\mathcal Q^\dagger H_0\mathcal Q)_{jk}=-R(t)\delta_{jk}$。这就是两个保留态的共同能量，弱耦合的内部劈裂与混合仍由 $h_K$ 描述。

定义 $\Phi(t)=\hbar^{-1}\int_0^tR(u)\,du$，令 $c_{\rm raw}(t)=e^{i\Phi(t)}c(t)$。代入两边后，

$$
e^{i\Phi}\left[-Rc+i\hbar\dot c\right]
=e^{i\Phi}\left[-Rc+h_Kc\right]
\quad\Longrightarrow\quad
\boxed{i\hbar\dot c=h_Kc.}
$$

初值满足 $c_{\rm raw}(0)=c(0)$。后面的 $D_j$ 求解这个已提取共同相位的方程；相对相位与态混合仍全部保留。辅助激发和跨能区虚跃迁的遗漏由 [误差分析](error_bounds.md) 处理。

<a id="sec-3"></a>

## 3. 动力学矩阵与几何返回怎样组合

所有 $D_j$ 都作用在同一连续低能基底的两个系数上。第一、三段轴固定，第二段一般需要时间排序：

$$
D_1=e^{-i\phi_1Z},\quad
\phi_1=\frac1\hbar\int_0^{T_1}\frac{\eta a^2-e b}{q}\,dt,
\qquad
D_3=e^{-i\alpha_3Y},\quad \alpha_3=\frac{eT_3}{\hbar},
\qquad D=D_3D_2D_1.
$$

$D_2$ 的通用递推、常 $\delta$ 闭式及两者的等价证明全部见[正文第六、七节](../dynamic/theory/phase_control_derivation.md#series)。

闭环后 $P_0(T)=P_0(0)$，但 $\mathcal Q(T)=\mathcal Q(0)B$、$B=e^{i\pi X/4}$。提取共同能量相位后，固定起点基底中的物理门为

$$
\boxed{U_{\rm cyc}=BD.}
$$

这里没有假设 $[H_0,V]=0$；事实上 $[H_0,V]=2(du_1+eu_2)\gamma_a\gamma_1$ 一般非零。$B$ 来自闭环后的坐标转换，$D$ 来自随动坐标中的动力学；这个乘法不是把两个不对易哈密顿量的指数任意拆开。

若重复相同周期，必须先组合单圈物理门：$U_{\rm two}=(BD)^2$，一般不等于 $B^2D^2$。

[图中符号和坐标的解释](figures/parallel_transport/README.md) · [返回完整推导](../dynamic/theory/phase_control_derivation.md)
