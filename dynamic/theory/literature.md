# 当前推导的文献依据与符号对应

在选定的参考点 $r_0$ 使用 Fehse 等的常 $\delta$ 解。固定同一脉冲并改变比值后，Schmidt 的椭圆驱动模型和 Martinis–Geller 的相位积分分别解释驱动场的形状与分支转移的干涉。[变比值动力学正文](../research/fixed_E_ratio_dynamics.md) · [原始论文库](../../arts/README.md)

## 1. 原模型

[PRB 111](../../arts/prb111.pdf)与[原模型记录](../../model.md)规定 Majorana 耦合及三段路径。本文保留路径和 $u_1=(\eta/C)u_2$ 联动，在选定的 $r_0>0$ 确定一次时间安排。随后固定 $E_1$ 与这张时间表，只在不同次运行之间改变 $\eta$。

## 2. Fehse 等：固定轴解和整圈返回

F. Fehse、M. David、M. Pioro-Ladrière、W. A. Coish，*Generalized fast quasiadiabatic population transfer for improved qubit readout, shuttling, and noise mitigation*，PRB **107**, 245303 (2023)。

[本地全文](../../arts/2023_Fehse_generalized_fast_quasiadiabatic_transfer.pdf) · [期刊](https://doi.org/10.1103/PhysRevB.107.245303)。重点读 Fig. 2、式 (17)、(20) 与附录 A。

固定 Pauli 轴对应为 $(\sigma_x,\sigma_y,\sigma_z)_{\rm paper}=(Y,-X,Z)$：

| 论文变量 | 本文变量 |
|---|---|
| 能隙频率 $B_{\rm p}$ | $2\epsilon/\hbar$，与几何矩阵 $B$ 不同 |
| 场方向 $\theta$ | $\beta$ |
| $\delta=\dot\theta/B_{\rm p}$ | $\hbar\dot\beta/(2\epsilon)$ |
| 固定倾角 $\varphi$ | $\arctan\delta_0$ |
| 相对累计相位 | $\Phi=2\sqrt{1+\delta_0^2}\int\epsilon\,dt/\hbar$ |

两次换基给出 $D_2=F G e^{-i\Phi Z/2}G^\dagger$。我们的路径满足 $\Delta\beta=\pi/2$，因此 $\Phi_f=\frac\pi2\sqrt{1+\delta_0^{-2}}$；选择 $\delta_n=(16n^2-1)^{-1/2}$，就得到整圈返回 $D_2=(-1)^nF_f$。

式 (20) 的布居转移结果不能单独代替完整门的判断；正文保留完整复矩阵。式 (9) 及附录 A 的 generalized 方案需要实际首尾旋转，这是另一项控制假设。当前主线采用整圈返回，不以这些额外旋转为前提。

文献允许两态内部发生非绝热转移。它不保证我们原模型中的辅助激发很小；这一点由[辅助误差分析](../../read/error_bounds.md)单独处理。

## 3. FAQUAD：通过时间安排实现常数条件

S. Martínez-Garaot 等，*Fast quasiadiabatic dynamics*，PRA **92**, 043406 (2015)。

[本地全文](../../arts/2015_Martinez_Garaot_fast_quasiadiabatic_dynamics.pdf) · [期刊](https://doi.org/10.1103/PhysRevA.92.043406)。式 (1)–(3) 中

$$
c_{\rm F}=\hbar\left|\frac{\langle+|\partial_t-\rangle}{E_+-E_-}\right|
=\frac{\hbar|\dot\beta|}{4\epsilon}=\frac{|\delta|}{2}.
$$

本模型的多个门控都由同一个 $u(t)$ 决定，因而可以沿给定路径设计其速度。一般多能级 FAQUAD 的结论不应直接当作本模型完整四维传播的精确解。

## 4. 当前论证的归属

- 固定轴解及相位干涉机制来自上述两态控制思想。
- 本联动路径的速度函数、三段组合与第三段时长调相公式由本模型代入得到。
- $J_m$ 的递推、收敛及全阶和证明两种矩阵表达一致。
- 原始器件的控制精度、辅助泄漏和误差大小需要对选定协议另行核验。

## 5. Lewis–Riesenfeld 不变量：同一波形约束的另一种推导

X. Chen、E. Torrontegui、J. G. Muga，*Lewis-Riesenfeld invariants and transitionless quantum driving*，PRA **83**, 062116 (2011)。

[期刊](https://doi.org/10.1103/PhysRevA.83.062116) · [作者预印本](https://arxiv.org/pdf/1102.3449)。预印本标题使用 *transitionless tracking algorithm*；重点读第 II.A 节的不变量方程及 LR 相位公式。

在本模型中选取 $J=F N_0F^\dagger$，其中 $N_0=(Z+\delta_0X)/\sqrt{1+\delta_0^2}$。不变量条件 $\dot J+(i/\hbar)[h_2,J]=0$ 恰好要求 $\dot\beta=2\delta_0\epsilon/\hbar$，于是给出与固定轴法相同的波形。LR 相位恢复 $D_2=F e^{-i\Theta N_0}$。具体代入、波形求解与积分分类见[固定轴波形](fixed_axis_waveform.md)。

<a id="fixed-waveform-sources"></a>

## 6. 固定波形下的椭圆驱动与相位干涉

**模型对应。** H.-J. Schmidt 在 *The Rabi problem with elliptic polarization* 的式 (2)、(9) 中研究两正交简谐场驱动的自旋。记 $p=r/r_0=1+\varepsilon$。取文中的无量纲静场 $\nu=0$、余弦幅度 $g=p/\delta_0$、正弦幅度 $f=1/\delta_0$，选 $(\sigma_1,\sigma_2,\sigma_3)=(-X,Z,Y)$，再取 $\tau=s=\beta_{r_0}(t)\in[0,\pi/2]$，其薛定谔方程恰好给出我们的第二段。这个对应在投影后的两态模型中对任意 $p>0$ 成立。第 III 节讨论四分之一周期，第 V、VII 节分别给出 Bloch 分量的级数方法和数值对照。这里的正弦和余弦以校准角为自变量。PRB 111 原文按物理时间规定门控，应用到其波形时须重新处理时钟。[Schmidt 全文](https://arxiv.org/pdf/2006.16948)

**固定一条半轴，只改变另一条。** 第 X.C.2 节保持正弦幅度 $F$，以半轴差 $\delta_{\rm S}=F-G$ 为小量，在零静场的圆偏振解附近作 Fourier–Taylor 展开。论文取 $\tau=\omega t$，故 $\delta_{\rm S}/\omega=f-g=-\varepsilon/\delta_0$。式 (226)–(228) 和图 10 给出一条特定周期 Bloch 轨道的一阶修正，垂直驱动平面的分量出现二次谐波，平面内分量出现基波修正和三次谐波。我们的边界条件固定输入并在 $s=\pi/2$ 读出。比较时须匹配初态，一般还需包含圆场下由初值决定的进动。[Schmidt，第 X.C.2 节与图 10](https://arxiv.org/pdf/2006.16948#page=30)

**用相位积分解释转移。** Martinis 和 Geller 在 *Fast adiabatic qubit gates using only $\sigma_z$ control* 的第 II、IV 节及 Fig. 1 中，把场方向的微小转动按此前积累的进动相位相干相加，并在频率变化时以累计相位重新标记时间。我们将这一方法用在瞬时**进动轴**标架，此处场的倾角为 $\vartheta_r$，两支相对进动频率为 $2\Omega_r$。保留精确的 $\vartheta_r,\Phi_r=\int_0^s\Omega_r(v)dv$，只按轴耦合的插入次数截断。[Martinis 与 Geller 全文](https://web.physics.ucsb.edu/~martinisgroup/papers/Martinis2014.pdf)

在本模型中，一次转移的核为 $k_r=\vartheta_r'e^{-2i\Phi_r}/2$。它的实系数表示局部轴转动量，复相位给出该段振幅在平面上的方向。按轴转动次数递推得到 $P_{\rm branch}=|B_1-B_3+B_5-\cdots|^2$。[有序级数与直接传播对照](../research/fixed_E_ratio_checks.md#branch-flips)

## 7. 改变比值为何产生反向旋转分量

以下以 $r_0=1$ 为例，在中心标定一圈波形后固定时钟。每次演化取单一 $r=\eta/E_1$，第二段生成元在参考角 $0\le s\le\pi/2$ 下为 $H_r=(r\cos s\,Z+\sin s\,Y)/(2\delta_0)$。令 $R_\pm(s)=\cos s\,Z\pm\sin s\,Y$，则精确有
$$
2\delta_0 H_r=\frac{r+1}{2}R_+(s)+\frac{r-1}{2}R_-(s).
$$
第一个分量跟随参考圆场转动，第二个分量反向转动。在固定的参考旋转坐标 $F_0=e^{isX/2}$ 中，生成元为
$$
F_0^\dagger H_r F_0-i F_0^\dagger F_0'
=\frac{X}{2}+\frac{r+1}{4\delta_0}Z
+\frac{r-1}{4\delta_0}\big[\cos(2s)Z-\sin(2s)Y\big].
$$
改变比值同时改变静态项和随参考角以双倍速率转动的项。系数比 $(r-1)/(r+1)$ 衡量两种旋转分量的相对权重；具体占据还取决于进动相位、初态以及末态投影。

Schmidt 的式 (2)、(9) 在零静场下覆盖上述椭圆驱动，可用于四分之一周期内的传播对照。London 等在金刚石 NV 自旋上研究任意偏振下的强驱动；Rower 等用 fluxonium 的电荷、磁通驱动研究反旋转项。后两项实验说明这种旋转分解的物理含义，对应平台各自具有不同的静态能级结构及控制。[Schmidt 全文](https://arxiv.org/pdf/2006.16948) · [London 等](https://arxiv.org/abs/1404.6282) · [Rower 等](https://doi.org/10.1103/PRXQuantum.5.040342)

对于一圈校准解 $\delta_0=1/\sqrt{15}$，在实际进动分支标架中相对相位领先项为 $4s$，轴倾角导数领先项正比于 $(r-1)\sin(2s)$。将其代入第 6 节的 Martinis–Geller 型一次转移积分即出现 $\sin(2s)e^{-4is}=(e^{-2is}-e^{-6is})/(2i)$。这里的速率均按参考角计，两支间转移与末端回落仍由有限段相干积分给出。[全过程解析式](../research/fixed_E_ratio_checks.md#branch-peak)

## 8. 固定输入时，如何对比值求导

Pang 和 Jordan 在 *Optimal adaptive control for quantum metrology with time-dependent Hamiltonians* 的式 (6) 给出了含时传播矩阵对参数的导数。令 $D_p(s)=D_2(s;p)$，以 $s$ 为自变量，$H_p=(p\cos s\,Z+\sin s\,Y)/(2\delta_0)$ 为无量纲生成元。其公式在第二段具体为

$$
iD_p^\dagger(s)\partial_p D_p(s)
=\int_0^s D_p^\dagger(v)\frac{\cos v}{2\delta_0}Z D_p(v)\,dv .
$$

在 $p=1$ 处右边正是正文的一阶矩阵 $A(s)$。记校准传播为 $D_{2,0}(s)$。给定初态 $|\psi\rangle$，在输入坐标中有 $D_{2,0}^\dagger(s)D_{1+\varepsilon}(s)|\psi\rangle=|\psi\rangle-i\varepsilon A(s)|\psi\rangle+O(\varepsilon^2)$。沿 $|\psi\rangle$ 的投影给出相对校准输出的一阶相位 $-\varepsilon\langle A\rangle_\psi$，沿正交态的投影给出偏转振幅。这样可以对同一输入同时读出相位和方向响应。对三段总传播做同一参数求导，就得到正文的 $K(t)$。[Pang 与 Jordan，式 (5)–(6)](https://arxiv.org/pdf/1606.02166#page=3) · [本模型的 $A(s)$ 和 $K(t)$](../research/fixed_E_ratio_dynamics.md#cycle-response)
