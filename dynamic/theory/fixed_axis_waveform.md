# 固定轴波形的构造与求值

在第二段的二维低能模型中，给定杂化能 $E_1$、弱隧穿峰值 $\eta_0$ 和进动轴参数 $\delta_0$，固定轴条件唯一确定门控进度 $u(t)$ 及段时长 $T_2$。

生成目标耦合可直接使用[时间谐波](#time-harmonics)或[等间隔采样表](#sampled-pulse)。关于正向时钟的椭圆积分和反函数的谐波系数，见[积分分类](#elliptic-clock)与[广义贝塞尔表示](#bessel-coefficients)。

<a id="time-harmonics"></a>

## 按实验时间叠加的固定轴波形

设 $r_0=\eta_0/E_1>0$ 为校准比值，$T_2$ 为第二段从 $u=0$ 走到 $u=1$ 的持续时间。对进度 $v$，记 $S_{r_0}(v)=t(v)/T_2$ 为到达该处时已经用掉的时间比例，由式 (5)–(7) 求得。一圈协议取 $\delta_0=1/\sqrt{15}$。沿实验时间 $t$ 的波形为

$$
\boxed{\displaystyle
u_{r_0}(t)=\frac{t}{T_2}+\sum_{n=1}^{\infty} b_n(r_0)
\sin\!\left(\frac{n\pi t}{T_2}\right),\qquad
b_n(r_0)=\frac{2}{n\pi}\int_0^1\cos\!\big(n\pi S_{r_0}(v)\big)\,dv .}
$$

斜坡给出起点和终点。第 $n$ 个正弦分量用频率 $n/(2T_2)$ 和带符号幅度 $b_n$ 修正途中速度。各正弦项在两端都为零，有限项合成也保持两个端点。要判断硬件带宽下能否保持固定轴，可将截断波形或片上重建波形代回 $\delta(t)=\hbar\dot\beta/(2\epsilon)$，与目标 $\delta_0$ 比较。

系数可直接从正向时钟得到。写 $x=t/T_2$、$U(x)=u_{r_0}(T_2x)$，对 $U(x)-x$ 的正弦系数作分部积分。由于 $U(0)=0$、$U(1)=1$，边界项为零，剩下 $2/(n\pi)\int_0^1 U'(x)\cos(n\pi x)\,dx$。换元 $v=U(x)$、$x=S_{r_0}(v)$ 即得上式。

给定 $r_0$，只需计算一次归一化时钟 $S_{r_0}$。求单个 $b_n$ 时，直接用上面的一维积分。需要前 $N$ 个系数时，可在均匀时间点 $x_j=j/M$ 上由同一时钟表插值得到 $U(x_j)$，对 $U(x_j)-x_j$ 做一次离散正弦变换。取 $M>N$，并加密网格检查所需系数的精度。该方法给出数值系数，积分式给出每个系数的精确定义。固定 $r_0$ 时，$b_n=O(n^{-3})$，因此精确系数截断到 $N$ 项的包络一致误差为 $O(N^{-2})$，归一化时间导数的一致误差为 $O(N^{-1})$。

研究比值漂移时，在选定的 $r_0$ 处确定 $T_2$ 和各振幅 $b_n$，然后沿用这个包络，只改变弱隧穿峰值。第 2 节给出了同一包络的切比雪夫展开。[切比雪夫表示](#general-pulse)

### 将谐波叠加逐点代回固定轴方程

第二段校准时，$h_Z=E_1r_0(1-v)$、$h_Y=E_1v/q(v)$，其中 $q(v)=\sqrt{(1-v)^2+v^2}$。从有效场的方向 $\beta$ 与大小 $\epsilon$ 直接计算，撇号表示对门控进度 $v$ 求导，

$$
w_{r_0}(v)=E_1\frac{\beta'(v)}{\epsilon(v)}
=E_1\frac{h_Zh_Y'-h_Yh_Z'}{(h_Z^2+h_Y^2)^{3/2}}
=\frac{r_0[(1-v)^2+v q(v)^2]}{[r_0^2(1-v)^2q(v)^2+v^2]^{3/2}}.
$$

令 $J=\int_0^1 w_{r_0}(v)\,dv$。前述归一化时钟满足 $S_{r_0}'=w_{r_0}/J$，校准时长为 $T_2=\hbar J/(2\delta_0E_1)$。对每个 $r_0>0$，$w_{r_0}$ 在闭区间上光滑且严格为正。因此逆函数光滑，上式系数 $b_n$ 正是 $S_{r_0}^{-1}(x)-x$ 的傅里叶正弦系数。完整级数给出 $U(x)=S_{r_0}^{-1}(x)$。由下文的 $b_n=O(n^{-3})$，一阶导数级数也在闭区间上一致收敛。

对 $S_{r_0}(u(t))=t/T_2$ 求导，得到 $w_{r_0}(u)\dot u=J/T_2$。于是叠加波形的固定轴参数逐点满足

$$
\boxed{\frac{\hbar\dot\beta}{2\epsilon}
=\frac{\hbar}{2E_1}w_{r_0}(u)\dot u
=\frac{\hbar J}{2E_1T_2}=\delta_0 .}
$$

两个端点按段内单侧导数取值。由 $w_{r_0}(0)=r_0^{-2}$、$w_{r_0}(1)=r_0$ 可恢复式 (8) 的起止速度。同一权重也给出第一、三段的累计相位。[三段共用波形时的相位积分](phase_control_derivation.md#shared-envelope)

<a id="few-harmonics"></a>

### 哪些中心适合少数谐波？

**精确截断的限制。** 写 $x=t/T_2$、$U(x)=u_{r_0}(T_2x)$，引入无量纲时长 $J=2\delta_0 E_1T_2/\hbar$。由固定轴方程，

$$
U'=Jg(U),\qquad
g(v)=\frac{[r_0^2(1-v)^2q(v)^2+v^2]^{3/2}}
{r_0[(1-v)^2+v q(v)^2]},\qquad q(v)^2=(1-v)^2+v^2 .
$$

$g(0)=r_0^2$、$g'(0)=-5r_0^2$、$g'(1)=0$，因此 $U''(0)=-5J^2r_0^4$、$U''(1)=0$。有限项的斜坡加正弦在两个端点的二阶导数均为零，故任意有限正 $r_0$ 都需要无限多项才能在全段精确再现。对 $U(x)-x$ 的正弦系数反复分部积分还得到

$$
b_n=\frac{2[(-1)^n U''(1)-U''(0)]}{(n\pi)^3}+O_{r_0}(n^{-5})
   =\frac{10J^2r_0^4}{(n\pi)^3}+O_{r_0}(n^{-5}).
$$

对每个固定中心，充分高阶的奇、偶系数均为正。整数比值也满足这个结论。第 4 节讨论时间积分的非初等性，此处的端点论证仅涉及本节指定的谐波形式。

**单项精确消失。** 基频系数 $b_1$ 有唯一正零点，由 $\int_0^1\cos[\pi S_{r_0}(v)]\,dv=0$ 确定，数值为 $r_0=1.2985636\ldots$。为看出唯一性，取 $r_b>r_a>0$，令 $z=v/[(1-v)q(v)]$，它随进度严格增加。两个时钟密度 $S'(v)$ 之比正比于 $[(r_a^2+z^2)/(r_b^2+z^2)]^{3/2}$，也严格增加。两个密度均归一化，故两者只交叉一次，累积时间满足 $S_{r_b}(v)<S_{r_a}(v)$（$0<v<1$）。由此 $b_1$ 连续且严格递增。求积得 $b_1(1)=-0.09909$、$b_1(1.5)=0.05669$，夹出上述唯一根。该处可以省去频率 $1/(2T_2)$ 的分量。

在 $r_0=1$、一圈返回的校准点，$E_1T_2/\hbar=3.44707$。例如 $E_1/h=10$ MHz 时，$T_2=54.86$ ns，第 16 项频率为 146 MHz。采用 PRB 111 图 1(d) 图注的 $E_1=0.01$ meV 作为本方案的输入时，两者变成 $0.227$ ns 和 $35.3$ GHz。原文正文给出的 $0.001$ meV 对应十倍时长和十分之一的频率；这些数值是固定轴方案的硬件需求。原文采用余弦脉冲。[论文参数与协议对照](prb111_cosine.md)

**有限项的固定轴精度。** 一圈协议中，取精确傅里叶系数的前 $N$ 项，按已设计的 $T_2$ 播放。将截断包络代回 $\delta=\hbar\dot\beta/(2\epsilon)$，以全程 $\max_t|\arctan\delta(t)-\arctan\delta_0|$ 比较中心。在 $0.1\le r_0\le10$ 上取 201 个对数等距点，再细化扫描最小值附近的中心。用 24001 个等间距点复核时间积分和最大倾角，所得候选如下。

| 保留的谐波 | 候选 $r_0$ | 该中心最大轴偏角 | 同样截断时 $r_0=1$ 的偏角 |
|---|---:|---:|---:|
| 前 2 项 | 0.8597 | $3.74^\circ$ | $5.15^\circ$ |
| 前 4 项 | 0.7413 | $2.19^\circ$ | $4.09^\circ$ |
| 前 8 项 | 0.6074 | $1.00^\circ$ | $2.60^\circ$ |

其中两项方案可直接写成 $U_2(x)\simeq x-0.15271\sin(\pi x)+0.08482\sin(2\pi x)$，$x=t/T_2$，一圈时长约为 $3.759\hbar/E_1$。这些是指定截断和误差指标下的数值候选。比较固定了谐波数，允许各中心使用自身的校准时长。若实验固定片上带宽，还应按各中心的 $N/(2T_2)$ 重新比较可用谐波数。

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

对选定的中心 $r_0$，将 $\eta_0=r_0E_1$ 代入式 (6) 标定时钟。此后邻域内每次运行共用这张时间表。[固定波形下的动力学](../research/fixed_E_ratio_dynamics.md)

<a id="general-pulse"></a>

### 任意正校准比值的显式时间级数

下面直接以 $r_0=\eta_0/E_1$ 作参数。用 $v$ 表示路径积分变量，将式 (2) 的时间权重写成

$$
w(v)=\frac{r_0[(1-v)^2+v q(v)^2]}
              {[r_0^2(1-v)^2q(v)^2+v^2]^{3/2}},\qquad
J=\int_0^1w(v)\,dv,\qquad S(v)=\frac1J\int_0^v w(y)\,dy .
$$

此处 $dt/dv=\hbar w(v)/(2\delta_0E_1)$，故 $T_2=\hbar J/(2\delta_0E_1)$。令 $x=t/T_2$、$z=1-2x$，定义 $\theta(v)=\arccos[1-2S(v)]$。对 $n\ge2$，系数只含已知的正向时钟

$$
c_n(r_0)=\frac{2}{\pi n}\int_0^1\sin[n\theta(v)]\,dv .
$$

令 $T_n(\cos\alpha)=\cos(n\alpha)$ 为第一类切比雪夫多项式，令 $L_n(z)=1$（偶数 $n$）、$L_n(z)=z$（奇数 $n$）。固定轴波形的全区间公式为

$$
\boxed{\displaystyle
u_{r_0}(t)=x+\sum_{n=2}^\infty c_n(r_0)
              [L_n(1-2x)-T_n(1-2x)],\qquad 0\le x\le1 .}
$$

给定 $r_0>0$ 后只需求一次系数。对任何播放时刻，按 $T_0=1$、$T_1=z$、$T_{n+1}=2zT_n-T_{n-1}$ 求和即可。整数和非整数使用同一公式。$\delta_0$ 决定时长，归一化形状只依赖 $r_0$。

**推导。** 记 $U(x)=u_{r_0}(T_2x)$，故 $S(U(x))=x$。对 $g(\alpha)=U((1-\cos\alpha)/2)$ 展开余弦级数。其第 $n\ge1$ 项系数分部积分后为

$$
\frac{2}{\pi}\int_0^\pi g(\alpha)\cos(n\alpha)\,d\alpha
=-\frac{2}{\pi n}\int_0^\pi\sin(n\alpha)\,dg(\alpha)
=-\frac{2}{\pi n}\int_0^1\sin[n\theta(v)]\,dv .
$$

最后一步用了 $v=g(\alpha)$。从级数中减去连接两端的直线时，$U$ 的直线为 $x$，$T_n$ 的直线为 $L_n$，零阶和一阶项恰好消失。由此得到方框内的公式，每个有限截断也精确保持两个端点。

**收敛和固定轴误差。** 对每个固定的有限 $r_0>0$，$S'(v)=w(v)/J>0$，由解析反函数定理，$U$ 在闭区间的某个复邻域内解析。其切比雪夫系数随阶数几何衰减，截断波形及其一阶导数一致收敛。衰减速率随 $r_0$ 变化。若截到 $M$ 阶得到 $U_M(x)$，可直接计算下式，判断近似波形对固定轴条件的偏离：

$$
\boxed{\displaystyle
\frac{\delta_M(t)}{\delta_0}-1
  =\frac{w(U_M(x))}{J}\,U_M'(x)-1,\qquad
\delta_M(t)=\frac{\hbar\dot\beta_M(t)}{2\epsilon_M(t)}.}
$$

这里的撇号是对 $x$ 求导，$\beta_M,\epsilon_M$ 由 $U_M$ 代回模型得到。等式采用目标连续时长 $T_2$。在整个区间上控制此残差，即可控制进动轴倾角 $\arctan\delta_M$。[切比雪夫多项式定义](https://dlmf.nist.gov/18.5.E1) · [解析函数的切比雪夫系数界](https://www.chebfun.org/examples/approx/EntireBound.html)

[波形生成器](../../read/code/sample_fixed_axis_pulse.py)接受正实数校准比值。指定 `--order` 直接使用上述级数与给定截断阶数，依赖项目环境中的 NumPy 和 SciPy。程序报告的是求值网格上的最大相对残差。

在 $0.1\le r_0\le10$ 内选取六个校准比值，用原时钟独立求积和求根，每个中心比较 51 个内部时刻。截断阶数按残差选取，所得归一化包络的最大绝对差为 $1.47\times10^{-12}$。这是离散点对照，全区间的收敛性来自上述解析性论证。

<a id="sampled-pulse"></a>

### 可直接生成的第二段脉冲

对一圈校准 $\delta_0=1/\sqrt{15}$，取 $x=t/T_2$、$z=2x-1$，用下式直接生成连续包络

$$
u_{\rm fit}(t)=x+x(1-x)\frac{P(z)}{Q(z)},\qquad
P(z)=\sum_{j=0}^{4}p_jz^j,\qquad Q(z)=\sum_{j=0}^{4}q_jz^j .
$$

系数按 $j=0,1,2,3,4$ 排列。这里的 $P,Q$ 仅用于拟合波形。对固定轴微分方程在 201 个等间距归一化时刻的相对速度残差作最小二乘拟合，端点 $u(0)=0,\ u(T_2)=1$ 由公式精确保证。

| 校准中心 $r_0$ | $E_1T_2/\hbar$ | $p_0,\ldots,p_4$ | $q_0,\ldots,q_4$ |
|---|---:|---|---|
| 1 | 3.447066840 | −0.392605, −0.276574, 0.791964, −0.325155, −0.177884 | 1, −1.112940, −0.121891, 0.827513, −0.106081 |
| 1.1 | 3.275432906 | −0.275606, −0.429145, 0.662068, −0.195956, −0.208899 | 1, −0.785290, −0.250830, 0.816774, 0.050565 |

将 $u=u_{\rm fit}(t)$ 代入 $|t_3|=Cu$、$|t_2|=C(1-u)$、$|t_1|=rE_1(1-u)$，置 $d=0$。校准时取 $r=r_0$。考察邻域时固定该行的系数和时长，改变弱耦合峰值 $rE_1$。用 100001 个等间距时刻代回 $\delta(t)=\hbar\dot\beta/(2\epsilon)$，两条连续拟合脉冲在各自中心的最大相对偏差分别为 $0.089\%$ 和 $0.090\%$（向上取整），进动轴最大倾角偏差均小于 $0.013^\circ$。这些数值来自二维模型的网格核验。

**等间隔播放示例。** 取 $E_1/h=10$ MHz、$C/h=1$ GHz，任意波形发生器采样率为 2 GSa/s。每行从表内时刻起保持 0.5 ns，幅度取对应区间的中点值。表中三列是耦合幅度除以 $C$。实际栅压需要本器件的栅压到耦合标定。若虚拟栅已把耦合线性化，升通道电压可写为 $V_3=V_{3,\mathrm{off}}+(V_{3,\mathrm{on}}-V_{3,\mathrm{off}})u$，降通道将 $u$ 换为 $1-u$。耦合非线性或存在串扰时，对每行目标耦合使用标定的多栅映射求电压。

| $r_0$ | 目标时长 | CSV 点数 | 2 GSa/s 实播时长 | 用相同幅度序列还原目标时长的采样率 |
|---|---:|---:|---:|---:|
| 1 | 54.861773 ns | 110 | 55.0 ns | 2.005039113 GSa/s |
| 1.1 | 52.130134 ns | 104 | 52.0 ns | 1.995007349 GSa/s |

按 CSV 逐点保持并相乘每步的二维传播矩阵，固定 2 GSa/s 时，末端与一圈目标 $-F_f$ 的矩阵谱范数差分别为 $7.38\times10^{-3}$ 和 $7.41\times10^{-3}$。若设备支持表中末列的播放速率，沿用相同的幅度列并按新时钟播放，两者分别降至 $4.66\times10^{-5}$ 和 $5.68\times10^{-5}$。这里的播放核验采用理想采样保持，器件上的门线滤波、幅度量化、辅助模泄漏及段间接续需按实物评估。[中心 1 的波形 CSV](../data/gate_waveform_r1_2Gsps.csv) · [中心 1.1 的波形 CSV](../data/gate_waveform_r1p1_2Gsps.csv)

要换用实测能量和采样率，可以在项目根目录重新生成波形。下例在 $r_0=1$ 标定的脉冲上设置实际 $r=1.05$。[波形生成器](../../read/code/sample_fixed_axis_pulse.py)

~~~sh
python3 read/code/sample_fixed_axis_pulse.py --center 1 --ratio 1.05 --e1-mhz 10 --c-ghz 1 --rate 2 pulse.csv
~~~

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

<a id="elliptic-clock"></a>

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

## 5. 守恒的两条分支

令 $N_0=(Z+\delta_0X)/\sqrt{1+\delta_0^2}$，$J(t)=F(t)N_0F(t)^\dagger$。在 $F$ 标架中，$J$ 的不变量方程等价于 $[\widetilde h_2,N_0]=0$，即式 (1)。这给出固定轴条件的物理含义：沿 $F(t)|\pm N_0\rangle$ 的两个分支权重守恒，各自积累相位。传播矩阵的全时表达见[固定轴解](phase_control_derivation.md#literature)，不变量的文献出处见[符号与文献](literature.md)。

## 附录 A　时间函数非初等的证明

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

<a id="reference-clock"></a>

## 附录 B　参考脉冲的时间换算

一圈协议取 $\delta_0=1/\sqrt{15}$。固定杂化能 $E_1>0$ 后，设计第二段只需选一个参数 $r_0=\eta_0/E_1>0$。用 $t_{\rm ref}$ 表示中心为 1 的参考时间，$u$ 表示门控进度。参考表已逐点给出 $(t_{\rm ref},u,\beta_{\rm ref})$，其中 $\beta_{\rm ref}$ 是该点有效场相对 $+Z$ 的角度。参考和目标使用相同的 $E_1,\delta_0$。[参考波形 CSV](../data/gate_waveform_001.csv)

在**同一个门控进度**比较，目标波形相邻进度点间的时间由一个倍率给出：

$$
\boxed{\displaystyle
dt_{r_0}=m_{r_0}(\beta_{\rm ref})\,dt_{\rm ref},\qquad
m_{r_0}(\beta)=
\frac{r_0}{[r_0^2\cos^2\beta+\sin^2\beta]^{3/2}} .}
$$

因为弱隧穿只改变 $Z$ 场，参考场的 $(Z,Y)$ 分量从 $\epsilon_{\rm ref}(\cos\beta,\sin\beta)$ 变为 $\epsilon_{\rm ref}(r_0\cos\beta,\sin\beta)$。记 $g^2=r_0^2\cos^2\beta+\sin^2\beta$，则能量变为 $g\epsilon_{\rm ref}$，方向角增量变为 $(r_0/g^2)d\beta$。由固定轴条件 $dt=\hbar\,d\beta/(2\delta_0\epsilon)$，两次时间增量之比恰为 $r_0/g^3$。因此换算在连续二维模型内精确。

实际生成时，从 $t_{r_0,0}=0$ 开始，每个旧时间间隔乘以两端倍率的平均值后累加。给新时刻 $t_{r_0,i}$ 配上原表进度 $u_i$，就得到整条包络，最后一个时刻就是 $T_2$。三路耦合分别为 $|t_3|=Cu_i$、$|t_2|=C(1-u_i)$、$|t_1|=r_0E_1(1-u_i)$。生成器的 `--reference-clock` 选项先把参考时间换算成 $E_1t/\hbar$，再用输入的实测 $E_1$ 恢复实际时间，并将新波形插值到等时间隔。[生成器的参考时钟选项](../../read/code/sample_fixed_axis_pulse.py)

起点的倍率是 $1/r_0^2$，终点是 $r_0$，所以 $r_0>1$ 的固定轴协议压缩前部时间、拉长后部时间，$r_0<1$ 时相反。研究标定后比值漂移时，沿用已生成的时间表，只将弱耦合峰值改为实际 $rE_1$。

用 2001 点参考表做梯形累加和保形三次插值，在 $[0.1,10]$ 内抽查五个中心，与原方程独立积分所得包络比较，每个中心 111 个进度点的最大绝对差均小于 $10^{-6}$。这项核验针对连续包络的数值重建。

<a id="bessel-coefficients"></a>

## 附录 C　波形系数与广义贝塞尔函数

$a_k$ 描述正向时钟 $S_{r_0}(v)$，$b_n$ 描述逆函数 $U(x)$，即按时间播放的包络。采用下列符号约定，将正向时钟写成

$$
\pi S_{r_0}(v)=\pi v-\sum_{k=1}^{\infty}a_k(r_0)\sin(k\pi v),\qquad
a_k(r_0)=-\frac{2}{k}\int_0^1 S_{r_0}'(v)\cos(k\pi v)\,dv .
$$

第二式来自对 $v-S_{r_0}(v)$ 的正弦系数分部积分。由固定轴方程得到 $S_{r_0}'=w_{r_0}/J$，故只要对已知代数权重作余弦积分，就得到贝塞尔函数的全部自变量。

单指标、$K$ 变量的第一类广义贝塞尔函数可定义为

$$
\mathcal J_n(x_1,\ldots,x_K)=\frac1\pi\int_0^\pi
\cos\!\left(n\theta-\sum_{k=1}^K x_k\sin(k\theta)\right)d\theta .
$$

将正向时钟代入 $b_n$ 的原积分，令 $\theta=\pi v$，直接得到

$$
\boxed{\displaystyle b_n(r_0)=\frac{2}{n\pi}
  \lim_{K\to\infty}\mathcal J_n\big(n a_1(r_0),\ldots,n a_K(r_0)\big).}
$$

由于 $S_{r_0}$ 光滑且 $S_{r_0}(v)-v$ 在两端为零，分部积分给出 $a_k=O_{r_0}(k^{-3})$。故时钟级数一致收敛，极限可以通过余弦积分。该表示需要保留极限，因为 $S_{r_0}''(0)=5/(r_0^2J)>0$，而任意有限个正弦加线性项在原点的二阶导数均为零。$K$ 截断的是正向时钟，用于产生第 $n$ 个输出谐波。有限变量的反演与广义开普勒方程的傅里叶解有相同形式。[Dattoli 等，Generalized Bessel Functions and Kapteyn Series](https://www.sciencedirect.com/science/article/pii/S0898122198000509)

普通第一类贝塞尔函数 $J_m$ 给出另一种求值方式。将 Jacobi–Anger 展开逐因子相乘后有

$$
\mathcal J_n(x_1,\ldots,x_K)=
\sum_{\substack{\ell_1,\ldots,\ell_K\in\mathbb Z\\
                 \ell_1+2\ell_2+\cdots+K\ell_K=n}}
\prod_{k=1}^K J_{\ell_k}(x_k).
$$

例如只取两个时钟谐波时，输出系数为 $b_n^{(2)}=\frac{2}{n\pi}\sum_{\ell\in\mathbb Z}J_{n-2\ell}(na_1)J_\ell(na_2)$。在 $r_0=1$ 处，用前 32 个时钟谐波按普通贝塞尔函数卷积计算，与原时钟直接求积比较，$b_1,\ldots,b_4$ 的最大绝对差小于 $1.4\times10^{-9}$。该数值比较针对这四个系数。[Jacobi–Anger 展开](https://dlmf.nist.gov/10.12)
