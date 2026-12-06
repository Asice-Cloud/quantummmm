# 比值漂移的 SU(2) 推导：从固定轴子群到整次编织

二维低能模型中，固定杂化能 $E_1>0$、门控波形和各段时钟，仅改变弱隧穿峰值 $\eta=\max_t|t_1(t)|$。记 $r=\eta/E_1$、$r_0=\eta_0/E_1$，其中 $\eta_0$ 是校准峰值。每次运行取定 $p=r/r_0=\eta/\eta_0>0$，校准值对应 $p=1$。定义相对变化量 $\varepsilon=p-1$，故 $p=1+\varepsilon$ 对任意 $p>0$ 成立。下文在校准点取导数，用于 $|\varepsilon|\ll1$ 时的一阶预测。我们要判断第二段末的传播能否仍用绕校准轴的一个相位描述，并求出这次漂移对三段传播的影响。

<a id="calibration"></a>

## 1. 固定轴的群判据与校准解

去掉共同相位后，二维传播属于 $SU(2)$。用 $\boldsymbol\sigma=(X,Y,Z)$ 表示逻辑 Pauli 矩阵。一根单位轴 $\boldsymbol n_0$ 对应算符 $N_0=\boldsymbol n_0\cdot\boldsymbol\sigma$。群通过共轭旋转这根轴，写作 $\operatorname{Ad}_U(N_0)=UN_0U^\dagger$。保持轴方向的元素构成**稳定子群**

$$
H=\operatorname{Stab}(N_0)
=\{U\in SU(2):UN_0U^\dagger=N_0\}
=\{e^{-i\alpha N_0/2}:\alpha\in\mathbb R\}\simeq U(1).
$$

最后一个等号来自 $[U,N_0]=0$。在 $N_0$ 的本征基中，$U$ 必为对角矩阵，两个对角元因幺正性和 $\det U=1$ 互为共轭相位。两个传播给出同一轴方向，当且仅当它们相差一个属于 $H$ 的右因子。所有可能的轴方向因此构成商空间 $SU(2)/H\simeq S^2$。[子群与固定轴校准的文献依据](../../arts/README.md)

**由模型确定这根轴。** 令 $s\in[0,S]$ 为第二段校准能量轴的转角，$S=\pi/2$，且 $\delta_0=\hbar\dot s/(2E_c)>0$ 为常数，$2E_c$ 为校准低能劈裂。第二段满足

$$
i\partial_sD_p=G_pD_p,\qquad
G_p(s)=\frac{p\cos s\,Z+\sin s\,Y}{2\delta_0},\qquad D_p(0)=I .
$$

驱动的 $(Z,Y)$ 分量走过四分之一椭圆。所有运行取同一校准标架 $F=e^{isX/2}$，令 $V_p=F^\dagger D_p$。在 $i\partial_s V_p=\widetilde G_pV_p$ 中，

$$
2\widetilde G_p
=2(F^\dagger G_pF-iF^\dagger\partial_sF)
=X+Z/\delta_0+\frac{\varepsilon\cos s}{\delta_0}(Z\cos s-Y\sin s).
$$

校准时 $p=1$，$X+Z/\delta_0=hN_0$。记 $d=\sqrt{1+\delta_0^2}$、$h=d/\delta_0$，即得

$$
\boldsymbol n_0=\frac{(\delta_0,0,1)}d,\qquad
V_1(s)=e^{-ihsN_0/2}\in H,\qquad D_c(s)\equiv D_{p=1}(s)=F(s)V_1(s).
$$

在相同标架中，**段末漂移能否归结为沿原轴多转一个角度，等价于判断 $V_p(S)$ 是否仍属于 $H$**。 [三段低能模型](../../read/dynamics.md#sec-3)

<a id="drift"></a>

## 2. 比值方向的切向量及其对轴的作用

先用群乘积将校准点移到单位元。定义

$$
W(s;p)=V_1^\dagger(s)V_p(s)=D_c^\dagger(s)D_p(s),\qquad W(s;1)=I .
$$

因为 $V_1\in H$，所以 $V_p\in H\iff W\in H$。**固定进度 $s$，沿比值 $p$ 求导**，$p\mapsto W(s;p)$ 就是一条经过单位元的群曲线。其切向量属于李代数 $\mathfrak{su}(2)$，

$$
T(s)=\left.\partial_pW(s;p)\right|_{p=1}
=-\frac{i}{2}\boldsymbol k(s)\cdot\boldsymbol\sigma,\qquad
W(s;1+\varepsilon)=I+\varepsilon T(s)+O(\varepsilon^2).
$$

**从驱动算出 $T$。** 沿 $s$ 对群乘积求导，恰好留下两次运行的生成元之差。再沿 $p$ 求导并取 $p=1$，由 $T(0)=0$ 得

$$
\begin{aligned}
i\partial_sW&=\operatorname{Ad}_{D_c^\dagger}(G_p-G_1)\,W,\qquad
G_p-G_1=\frac{\varepsilon\cos s}{2\delta_0}Z,\\
\boldsymbol k(s)\cdot\boldsymbol\sigma
&=\frac1{\delta_0}\int_0^s\cos v\,\operatorname{Ad}_{D_c^\dagger(v)}(Z)\,dv .
\end{aligned}
$$

伴随作用 $D_c^\dagger(v)ZD_c(v)$ 将各时刻的扰动轴转回同一入口坐标。积分沿一次运行的进度 $v$ 累加，结果给出相邻两次运行之间的旋转。[传播的参数导数及文献来源](../../arts/README.md)

**把子群判据求导。** 子群在单位元处的切空间为 $\mathfrak h=\mathrm{span}_{\mathbb R}\{-iN_0/2\}$。将 $\boldsymbol k=k_\parallel\boldsymbol n_0+\boldsymbol k_\perp$ 投影到平行和垂直方向，其中 $k_\parallel=\boldsymbol k\cdot\boldsymbol n_0$。对固定轴判据的左边求导，由 Pauli 对易关系得到

$$
\left.\partial_p(WN_0W^\dagger)\right|_{1}
=[T,N_0]=(\boldsymbol k_\perp\times\boldsymbol n_0)\cdot\boldsymbol\sigma .
$$

$T\in\mathfrak h\iff[T,N_0]=0$。因此 $\varepsilon k_\parallel$ 是沿原轴增加的带符号旋转角，在 $N_0$ 本征基中给两个对角元带来一阶相位 $\mp\varepsilon k_\parallel/2$。$\boldsymbol k_\perp$ 则决定轴在方向球 $SU(2)/H\simeq S^2$ 上的偏转。令 $W_2=W(S;p)$，段末偏角有精确的矩阵表达和一阶展开，

$$
\begin{aligned}
\cos\Theta_\perp&=\tfrac12\operatorname{tr}(N_0W_2N_0W_2^\dagger)
=1-2|(W_2)_{21}|^2,\\
\Theta_\perp&=2\arcsin|(W_2)_{21}|
=|\varepsilon|\,\chi_\perp+O(\varepsilon^2),\qquad
\chi_\perp=|\boldsymbol k_\perp(S)|.
\end{aligned}
$$

这里的矩阵元取在 $N_0$ 本征基。偏角为零等价于 $W_2\in H$。当 $\chi_\perp>0$ 时，偏角是一阶量，模方 $|(W_2)_{21}|^2=\varepsilon^2\chi_\perp^2/4+O(\varepsilon^3)$ 为二阶量。

<a id="parallel-response"></a>

## 3. 代入椭圆驱动，求段末切向量

取 $\boldsymbol L=\hat{\boldsymbol y}\times\boldsymbol n_0$，用 $z=\boldsymbol k(S)\cdot\boldsymbol L+i\boldsymbol k(S)\cdot\hat{\boldsymbol y}$ 记录两个垂直分量，故 $\chi_\perp=|z|$。由 $D_c=FV_1$，先算 $F^\dagger ZF=Z\cos s-Y\sin s$。它沿 $\boldsymbol n_0$ 的投影为 $\cos s/d$，在 $(\boldsymbol L,\hat{\boldsymbol y})$ 平面上的投影为 $-\cos s/h-i\sin s$。再用 $V_1^\dagger$ 共轭，平行投影保持，垂直投影乘 $e^{-ihs}$。将这两个投影代入第 2 节的伴随积分，得

$$
\begin{aligned}
k_\parallel(s)
 &=\frac{1}{\delta_0 d}\int_0^s\cos^2v\,dv
 =\frac{s/2+\sin(2s)/4}{\delta_0d},\\
\delta_0 z
 &=\int_0^{\pi/2}e^{-ihv}
 \left(-\frac{\cos^2v}{h}-i\sin v\cos v\right)dv .
\end{aligned}
$$

令 $a=h\pi/4$。用倍角公式积分，段末两分量为

$$
\boxed{\begin{aligned}
k_\parallel(S)&=\frac{\pi}{4}\left(h-\frac1h\right),\\
\delta_0 e^{ia}z&=-\frac{\sin a}{h^2}+i\,\frac{3\cos a}{h^2-4}.
\end{aligned}}
$$

$h=2$ 时第二式的连续值为 $-1/4-3\pi i/16$。若要 $z=0$，实部要求 $h=4m$（$m=1,2,\ldots$），此时虚部为 $3(-1)^m/(16m^2-4)\ne0$。故**任意有限校准 $\delta_0>0$ 均有 $\chi_\perp>0$**。

**整圈校准。** 校准进动角 $hS=2\pi m$ 时，$V_1(S)=(-1)^m I$。代入上式有

$$
k_\parallel(S)=\pi m-\frac{\pi}{16m},\qquad
\boldsymbol k_\perp(S)=b_m\hat{\boldsymbol y},\qquad
b_m=\frac{3\sqrt{16m^2-1}}{16m^2-4}.
$$

![图 1　第二段旋转向量的分解与横向响应](../figures/transverse_drift.png)

**图 1**　单圈校准、比值升高 $1\%$ 时，沿轴旋转角为 $1.69^\circ$，横向旋转角为 $0.555^\circ$。增加校准圈数时，$k_\parallel\sim\pi m$，$b_m\sim3/(4m)$。[图 1 计算](../../read/code/plot_transverse_drift.py)

<a id="second-order"></a>

### 单圈校准的二阶修正：正负漂移为何分叉

将第 2 节的相对传播方程写作 $i\partial_sW=(\varepsilon/2)\,\boldsymbol g(s)\cdot\boldsymbol\sigma\,W$，其中 $\boldsymbol g(s)\cdot\boldsymbol\sigma=(\cos s/\delta_0)D_c^\dagger(s)ZD_c(s)$。第一阶为 $\boldsymbol k(s)=\int_0^s\boldsymbol g(v)\,dv$。在单位元附近取 $\log W$，Magnus 展开的第二项来自较晚与较早生成元的对易子。由 Pauli 对易关系，

$$
\begin{aligned}
\log W_2
 &= -\frac{i}{2}[\varepsilon\boldsymbol k(S)+\varepsilon^2\boldsymbol q]
                 \cdot\boldsymbol\sigma+O(\varepsilon^3),\\
\boldsymbol q
 &=\frac12\int_0^Sds\int_0^s dv\;\boldsymbol g(s)\times\boldsymbol g(v)
 =\frac12\int_0^S\boldsymbol g(s)\times\boldsymbol k(s)\,ds .
\end{aligned}
$$

**从传播读出偏角。** 对旋转向量 $\boldsymbol\omega$，$\sin(\Theta_\perp/2)=|\sin(|\boldsymbol\omega|/2)|\,|\boldsymbol\omega_\perp|/|\boldsymbol\omega|$。因此到二阶，只需求 $|\varepsilon\boldsymbol k_\perp(S)+\varepsilon^2\boldsymbol q_\perp|$。单圈时 $\boldsymbol k_\perp(S)=(\sqrt{15}/4)\hat{\boldsymbol y}$，故二阶系数只取 $\boldsymbol q$ 沿 $\hat{\boldsymbol y}$ 的投影 $q_y$。

在右手基 $(\boldsymbol n_0,\boldsymbol L,\hat{\boldsymbol y})$ 中，$2q_y=\int_0^S(g_\parallel k_L-g_Lk_\parallel)\,ds$。由 $k_L(0)=k_L(S)=0$ 及 $k_L'=g_L$ 分部积分，得 $q_y=\int_0^S g_\parallel k_L\,ds$。把本节的段内投影取 $h=4$，即得

$$
\begin{aligned}
g_\parallel(s)&=\frac{15}{4}\cos^2s,\\
k_L(s)&=\frac{\sqrt{15}}{32}\big[\sin(6s)-\sin(4s)-5\sin(2s)\big],\\
q_y&=\int_0^{\pi/2}g_\parallel(s)\,k_L(s)\,ds=-\frac{5\sqrt{15}}{16}.
\end{aligned}
$$

由此得到单圈波形下的段末偏角（弧度），

$$
\boxed{\Theta_\perp
=\frac{\sqrt{15}}4|\varepsilon|-\frac{5\sqrt{15}}{16}\varepsilon|\varepsilon|
+O(|\varepsilon|^3).}
$$

| 漂移 $\varepsilon$ | 一阶偏角 | 二阶偏角 | 椭圆驱动直接积分 |
| --- | ---: | ---: | ---: |
| $+5\%$ | $2.7738^\circ$ | $2.6005^\circ$ | $2.5984^\circ$ |
| $-5\%$ | $2.7738^\circ$ | $2.9472^\circ$ | $2.9450^\circ$ |
| $+10\%$ | $5.5476^\circ$ | $4.8542^\circ$ | $4.8388^\circ$ |
| $-10\%$ | $5.5476^\circ$ | $6.2411^\circ$ | $6.2227^\circ$ |

![图 2　单圈校准下算符轴的偏转与一、二阶验证](../figures/operator_tilt_check.png)

**图 2**　左图为原始驱动，中图比较两种方法计算的 $WN_0W^\dagger$。20 条轨迹各取 401 个进度点，三维单位轴向量的最大欧氏差为 $2.54\times10^{-13}$。右上比较段末偏角，右下显示二阶预测减直接积分的误差。$\varepsilon=+0.10$、$-0.10$ 时，该误差分别为 $0.0154^\circ$、$0.0184^\circ$。[图 2 的计算](../../read/code/plot_operator_tilt_check.py)

<a id="three-stage"></a>

## 4. 群乘积将第二段切向量传到编织入口

在编织起点的逻辑 $Z$ 基底中，完整传播为

$$
U_p=B D_3D_p(S)D_1(p),\qquad D_1(p)=e^{-i\phi_1(p)Z},\quad
D_3=e^{-i\alpha_3Y},\quad \alpha_3=E_1T_3/\hbar,\quad B=e^{i\pi X/4}.
$$

第一段包络 $u(t)$ 从 $0$ 增至 $1$。记 $q=\sqrt{u^2+(1-u)^2}$、$\phi_c=\phi_1(1)$，则固定时钟下第一段相位精确满足

$$
\phi_1(p)=\frac1\hbar\int_0^{T_1}\frac{p\eta_0u^2-E_1(1-u)}q\,dt
=\phi_c+\varepsilon A_1,\qquad
A_1=\frac{\eta_0}{\hbar}\int_0^{T_1}\frac{u^2}q\,dt .
$$

以校准传播 $U_c=U_{p=1}$ 为参照。$B$ 和 $D_3$ 是两次运行共同的左因子，故有精确分解

$$
\boxed{W_{\rm cyc}=U_c^\dagger U_p
=e^{i\phi_cZ}W_2e^{-i\phi_1(p)Z}
=\operatorname{Ad}_{e^{i\phi_c Z}}(W_2)\,e^{-i\varepsilon A_1Z}.}
$$

在单位元处，乘积的导数是两个切向量之和。对上式在 $p=1$ 求导，得到整次编织的旋转向量 $\boldsymbol K$，

$$
\begin{aligned}
-\tfrac i2\boldsymbol K\cdot\boldsymbol\sigma
&=\operatorname{Ad}_{e^{i\phi_c Z}}\!\big(T(S)\big)-iA_1 Z,\\
\boldsymbol K&=R_z(-2\phi_c)\boldsymbol k(S)+2A_1\hat{\boldsymbol z}.
\end{aligned}
$$

$R_z$ 是绕逻辑 $Z$ 轴的三维旋转。故 $K_z=k_z+2A_1$，而 $K_{xy}=\sqrt{K_x^2+K_y^2}=\sqrt{k_x^2+k_y^2}$。从群乘积的矩阵元还能直接读出任意 $p>0$ 的关系，以及相应的小漂移展开，

$$
\begin{aligned}
\Phi_Z(W_{\rm cyc})&=\Phi_Z(W_2)+2\varepsilon A_1
=\varepsilon K_z+O(\varepsilon^2),\\
|(W_{\rm cyc})_{21}|&=|(W_2)_{21}|
=\tfrac12|\varepsilon|K_{xy}+O(\varepsilon^2).
\end{aligned}
$$

此处矩阵元均取在**逻辑 $Z$ 基底**，$\Phi_Z(W)=\arg(W_{22}/W_{11})$ 定义于对角元非零处，按 $2\pi$ 取模，在校准点附近连续取值。第一段改变相对相位并旋转混合振幅的复相位。实际传播为 $U_p=U_cW_{\rm cyc}$，整圈校准时 $U_c=(-1)^m iX e^{-i(\phi_c+\alpha_3)Z}$。

**为什么减小第二段的轴偏转，仍会留下逻辑混合？** 整圈时 $\boldsymbol k(S)=k_\parallel\boldsymbol n_0+b_m\hat{\boldsymbol y}$。校准轴在逻辑 $X$ 上的投影为 $1/h$，因此

$$
K_z=k_\parallel\frac{\sqrt{h^2-1}}h+2A_1,\qquad
K_{xy}=\sqrt{(k_\parallel/h)^2+b_m^2}\qquad(h=4m).
$$

当 $m\to\infty$ 时，$b_m\to0$，而 $k_\parallel/h=\frac{\pi}{4}(1-h^{-2})\to\pi/4$。第二段沿**校准轴**积累的旋转由此在**逻辑横向**留下有限响应 $K_{xy}\to\pi/4$。这个极限比较各校准点处的一阶系数，顺序为先在 $p=1$ 取导数，再增加圈数。

![图 3　第二段校准轴与整次编织逻辑轴的响应](../figures/cycle_phase_mixing.png)

**图 3**　$r_0=1$，各段按相同段长重播校准包络。上排分别画第二段绕校准轴的额外转角系数 $k_\parallel$（左）和校准轴方向的偏转系数 $b_m$（右）。下排分别画整次编织的逻辑相位系数 $K_z$（左）和决定混合振幅的逻辑横向旋转系数 $K_{xy}$（右）。混合振幅大小的一阶值为 $|\varepsilon|K_{xy}/2$。单圈、$p=1.01$ 时，一阶与完整矩阵积分给出的逻辑相位偏差分别为 $2.8958^\circ$、$2.8989^\circ$，混合振幅大小分别为 $0.006082$、$0.006055$。[图 3 计算与三段矩阵核对](../../read/code/plot_cycle_phase_mixing.py)

<a id="kz-replay"></a>

### 图中逻辑相位系数 $K_z(m)$ 的圈数依赖

整圈校准时 $(\boldsymbol n_0)_z=\sqrt{h^2-1}/h$，故 $k_z=k_\parallel(\boldsymbol n_0)_z$。代入 $k_\parallel=\pi(h-1/h)/4$ 可得

$$
K_z=\frac{\pi}{4}\sqrt{h^2-1}\,(1-h^{-2})+2A_1,\qquad h=4m.
$$

图中各段以相同段长重播同一个包络。用 $E_c\sin s=E_1u/q$ 和 $\hbar\dot s=2\delta_0 E_c$ 将第一段的 $A_1$ 积分从时间换到校准角 $s$，得到

$$
2A_1=\frac{C(r_0)}{\delta_0},\qquad
C(r_0)=r_0\int_0^{\pi/2}u(s)\sin s\,ds,\qquad
\tan s=\frac{u}{r_0(1-u)q},\quad q=\sqrt{u^2+(1-u)^2}.
$$

固定 $r_0$ 后，$u(s)$ 及 $C(r_0)$ 均与圈数无关。由 $1/\delta_0=\sqrt{16m^2-1}$ 得

$$
\boxed{K_z(m)=\sqrt{16m^2-1}
\left[C(r_0)+\frac{\pi}{4}\left(1-\frac{1}{16m^2}\right)\right].}
$$

在 $r_0=1$、$m=1$ 处，$k_z\simeq2.852$、$2A_1\simeq2.202$。代入 $\varepsilon=0.01$ 得一阶相位偏差 $\varepsilon K_z\simeq0.05054$ 弧度，即 $2.896^\circ$。
