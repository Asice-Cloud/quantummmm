# 从固定轴进动到可调相位

我们研究三段编织路径中的**低能动力学矩阵**：怎样通过安排波形，使第二段成为固定轴进动，并使三段末端成为“已知固定旋转 × 可调相位”。文献提供常 $\delta$ 的构造思路，我们的有序级数给出同一传播矩阵的全阶结果。

以下采用固定宇称的二维低能模型，省略共同能量相位。$X,Y,Z$ 是 Pauli 矩阵，$I$ 是单位矩阵。$E_1>0$ 是固定杂化能，$\eta>0$ 是弱耦合最大幅度。**各段都用从零计起的局部时间 $t$，总时长分别为 $T_1,T_2,T_3$。**

## 1. 起点：三段矩阵与有序级数

用 $u(t):0\to1$ 表示每段的路径进度，各段可以采用不同的速度。路径因子统一写成 $q(u)=\sqrt{u^2+(1-u)^2}$。

**第一、三段：固定轴旋转。** 第一段绕 $Z$，第三段绕 $Y$。各矩阵内部省略相位与振幅的时间自变量：
$$
\begin{aligned}
D_1(t)&=
\begin{pmatrix}e^{-i\phi_1}&0\\0&e^{i\phi_1}\end{pmatrix},\\[3pt]
D_3(t)&=
\begin{pmatrix}
\cos\phi_3&-\sin\phi_3\\
\sin\phi_3&\cos\phi_3
\end{pmatrix}.
\end{aligned}
$$

$\phi_1,\phi_3$ 是这两段的累计相位，分别为

$$
\phi_1(t)=\frac1\hbar\int_0^t
\frac{\eta u(v)^2-E_1[1-u(v)]}{q(u(v))}\,dv,
\qquad
\phi_3(t)=\frac{E_1t}{\hbar}.
$$

**第二段：一般为变轴演化。** 只用两个实函数表示它的能量分量：
$$
h_2(t)=h_Z(t)Z+h_Y(t)Y,
\qquad
h_Z=\eta(1-u),\quad h_Y=\frac{E_1u}{q(u)}.
$$

先记 $p(t)=\hbar^{-1}\int_0^t h_Z(v)\,dv$，即提出的 $Z$ 旋转中的累计相位。完整矩阵为

$$
D_2(t)=
\begin{pmatrix}
e^{-ip}\mathsf C&-e^{-ip}\mathsf S\\
e^{ip}\mathsf S^*&e^{ip}\mathsf C^*
\end{pmatrix}.
$$

$\mathsf C,\mathsf S$ 是两个**复振幅函数**，上标 $*$ 表示复共轭。它们由偶数阶、奇数阶有序积分组成：

$$
\begin{aligned}
\mathsf C(t)&=\sum_{j=0}^{\infty}(-1)^j\mathcal I_{2j}(t),\\
\mathsf S(t)&=\sum_{j=0}^{\infty}(-1)^j\mathcal I_{2j+1}(t),\\[3pt]
\mathcal I_0(t)&=1,\qquad
\mathcal I_m(t)=\frac1\hbar\int_0^t
h_Y(v)e^{2ip(v)}\mathcal I_{m-1}(v)^*\,dv.
\end{aligned}
$$



## 2. 控制条件：怎样让进动轴固定

将第二段的能量分量改写为“大小 + 方向”：

$$
\epsilon(t)=\sqrt{h_Z(t)^2+h_Y(t)^2},
\qquad
\beta(t)=\operatorname{atan2}\!\bigl(h_Y(t),h_Z(t)\bigr).
$$

$\epsilon$ 是正能量尺度，两态能隙为 $2\epsilon$；$\beta$ 是**能量轴的方向角**，沿本路径从 $0$ 增至 $\pi/2$。因此 $h_2=\epsilon(\cos\beta\,Z+\sin\beta\,Y)$。

继续用活动标架：令 $c$ 表示连续低能基底中的态系数，$\chi$ 表示跟随能量轴的活动标架中的系数。二者描述同一个态，关系是

$$
c(t)=F(t)\chi(t),
\qquad F(t)=e^{i\beta(t)X/2}.
$$

$F$ 绕 $X$ 轴转动坐标，使新的 $Z$ 轴对准原哈密顿量的能量轴，因此 $F^\dagger h_2F=\epsilon Z$。由于标架随时间转动，还会产生 $-i\hbar F^\dagger\dot F=(\hbar\dot\beta/2)X$ 项；这来自换基，不是额外施加的控制场。

活动标架中的哈密顿量及控制条件为

$$
\begin{aligned}
\widetilde h_2(t)&=F^\dagger h_2F-i\hbar F^\dagger\dot F\\
&=\epsilon(t)Z+\frac{\hbar\dot\beta(t)}{2}X
=\epsilon(t)\,[Z+\delta(t)X].
\end{aligned}
$$

$$
\boxed{\delta(t)=\frac{\hbar\dot\beta(t)}{2\epsilon(t)}=\delta_0>0.}
$$

**在这个指定标架中，$\epsilon>0$ 时，任意初态的全过程固定轴进动，当且仅当 $\delta$ 恒定。** 此时 $X$ 项与 $Z$ 项的系数之比固定为 $\delta_0$，而 $\epsilon(t)$ 仍可变化。

参考了:[Fehse 等Generalized fast quasiadiabatic population transfer for improved qubit readout,
shuttling, and noise mitigation](../../arts/2023_Fehse_generalized_fast_quasiadiabatic_transfer.pdf)研究能量轴随时间转动的两态系统，参考其思想，用这一恒定比值，把活动标架中的演化化成固定轴旋转。我们将该思路用于本模型的联动控制路径。



**对应的实际参数约束：** 设 $C$ 为强控制能量尺度。第二段保持
$$
d=0,\qquad |t_2|=C(1-u),\qquad
|t_3|=Cu,\qquad |t_1|=\eta(1-u),
$$

并按下面的速度走过这条路径：

$$
\boxed{\frac{dt}{du}
=\frac{\hbar}{2\delta_0\epsilon(u)}\frac{d\beta(u)}{du}.}
$$

这里 $d$ 是量子点能量控制，$t_1,t_2,t_3$ 是隧穿耦合，不是时间；$\epsilon(u),\beta(u)$ 已由前面的 $h_Z,h_Y$ 完全指定。第二段时长由 $T_2=\int_0^1(dt/du)\,du$ 决定。约束的是**波形速度和时长**，不需要把 $E_1/\eta$ 调到某个特殊值。

## 3. 固定轴进动与累计相位

常 $\delta_0$ 下，定义固定轴及其对应矩阵：

$$
\boldsymbol n_0=\frac{(\delta_0,0,1)}{\sqrt{1+\delta_0^2}},
\qquad
N_0=\frac{Z+\delta_0X}{\sqrt{1+\delta_0^2}}.
$$

$\boldsymbol n_0$ 是 Bloch 球上的单位方向，$N_0$ 是作用于两态的矩阵。**绕该轴的进动角**记为 $\Phi$：

$$
\Phi(t)=\frac{2\sqrt{1+\delta_0^2}}{\hbar}
\int_0^t\epsilon(v)\,dv
=\frac{\sqrt{1+\delta_0^2}}{\delta_0}\,\beta(t).
$$

第二段的完整结果是

$$
\boxed{
D_2(t)=
\underbrace{e^{i\beta(t)X/2}}_{\text{标架旋转}}
\underbrace{\left[
\cos\frac{\Phi(t)}2\,I
-i\sin\frac{\Phi(t)}2\,N_0
\right]}_{\text{固定轴进动}}.
}
$$

固定轴的两个本征态 $|\pm\boldsymbol n_0\rangle$ 分别乘上 $e^{\mp i\Phi/2}$。**两支权重不变，相对相位增加 $\Phi$，是 Bloch 向量的进动角。** $\beta$ 描述能量轴方向，$\Phi$ 描述态绕固定轴转了多少

![固定轴进动、标架旋转与累计相位](../figures/constant_delta_geometry.png)

图 1 取 $\delta_0=1/\sqrt{15}$、初态 $|+Z\rangle$：左图是 $\chi$ 绕固定轴走一圈；中图是还原 $F$ 后，$c$ 从 $+Z$ 到 $+Y$；右图是两支相位分别从 $0$ 积累到 $\mp\pi$。图中的 $\boldsymbol n_1$ 就是该例的固定轴 $\boldsymbol n_0$。

**第二段终点条件：** $u(T_2)=1$，所以 $h_Z(T_2)=0$、$h_Y(T_2)=E_1>0$，即 $\beta(T_2)=\pi/2$。此时

$$
F_f=e^{i\pi X/4},\qquad F_f|+Z\rangle=|+Y\rangle.
$$

因此左图的 Bloch 方向回到 $+Z$ 后，换回 $c=F\chi$，中图的终点方向为 $+Y$。

## 4. 级数方法的结果：同一个完整矩阵

将常 $\delta_0$ 波形代入第 1 节的递推，改用 $\beta$ 参数化，有

$$
p(\beta)=\frac{\sin\beta}{2\delta_0},
\qquad
\mathcal I_m(\beta)=\frac1{2\delta_0}\int_0^\beta
\sin v\,e^{i\sin v/\delta_0}\mathcal I_{m-1}(v)^*\,dv.
$$

进一步提出相同的标架旋转 $F$，有序级数可以重组为常矩阵的指数级数：

$$
\begin{aligned}
F^\dagger D_2
&=\sum_{m=0}^{\infty}\frac1{m!}
\left[-\frac{i\beta}{2\delta_0}(Z+\delta_0X)\right]^m\\
&=\cos\frac\Phi2\,I-i\sin\frac\Phi2\,N_0.
\end{aligned}
$$

**因此，两种方法得到同一个完整 $D_2$。** 参考文献方法直接识别固定轴，级数方法给出同一波形上原有序级数的全阶和。高阶项经过重组求和，并未逐项消失；重组后的幂次也不是原耦合展开的阶数。非常数 $\delta$ 时原级数仍然有效，只是不能直接使用这一固定轴闭式。

![原级数与固定轴闭式的对照](../figures/report_series_equivalence.png)

图 2：同一条常 $\delta$​ 波形上，有限阶级数逐步逼近闭式。**左图**比较低能态之间的混合：比较演化过程中一个态的转移概率。初态取 \(|+Z\rangle\)，纵轴\[ P_-(t)=\left|[F^\dagger(t)D_2(t)]_{21}\right|^2 \]表示：换到活动标架后，态在 \(|-Z\rangle\)​ 上的概率。闭式给出\[ P_-(t)=\frac{\delta_0^2}{1+\delta_0^2} \sin^2\frac{\Phi(t)}2. \]图中取 \(\delta_0=1/\sqrt{15}\)，因此概率从零上升，最高为 \(1/16=6.25\%\)，进动一圈后回到零。这是低能空间内部的转移，不是辅助高能态的泄漏。**右图**比较全过程的矩阵差: \[ \max_{\beta\in[0,\pi/2]} \left\|D_2^{(M)}(\beta)-D_2^{\mathrm{闭式}}(\beta)\right\|_2. \]蓝线是计算得到的差值，橙色虚线是保守的截断余项上界。随着保留阶数增加，差值迅速下降，说明级数连同相位信息一起逼近完整闭式矩阵。

## 5. 协议结果：固定旋转乘可调相位

**常 $\delta$ 保证固定轴；末端整圈返回还需要进一步选值。** 由于第二段终点 $\beta=\pi/2$，令进动角为整数圈，可得
$$
\delta_0=\delta_n=\frac1{\sqrt{16n^2-1}},
\qquad \Phi(T_2)=2\pi n,
\qquad n=1,2,\ldots
$$

于是 $D_2(T_2)=(-1)^nF_f$，其中 $F_f=F(T_2)=e^{i\pi X/4}$ 是第二段末端的固定旋转。

接回第一、三段，在第三段结束时取结果。两种方法均给出

$$
\boxed{D=D_3D_2D_1=F_f e^{-i\Gamma Z},}
$$

$$
\Gamma=\phi_1(T_1)+\frac{E_1T_3}{\hbar}+n\pi.
$$

$\Gamma$ 是**最终相位参数**：两个输入 $Z$ 分量分别获得 $-\Gamma$ 和 $+\Gamma$，再经过同一个固定旋转 $F_f$；相对相位为 $2\Gamma$，$n\pi$ 只贡献共同符号。

这里得到的是动力学矩阵 $D$。物理循环门仍为 $U=BD$，$B$ 是低能基底闭环后的几何返回；在本约定下 $B=e^{i\pi X/4}$
