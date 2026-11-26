

沿用上次汇报的一圈固定轴条件 $\delta_0=1/\sqrt{15}$。这次只做一次校准：给定杂化能 $E_1>0$ 和弱隧穿峰值 $\eta_0=\max_t|t_1(t)|$，在 $r_0=\eta_0/E_1$ 生成波形



ref: arXiv:2203.07517v2 [cond-mat.mes-hall] 26 Jun 2023 ,  https://arxiv.org/abs/2006.16948v2 The Rabi problem with elliptical polarization

### 一、用固定轴条件决定门控波形的速度

用 $\tau$ 表示本段经过的时间，$u(\tau)$ 表示实际播放的门控幅度，从 $0$ 升到 $1$。沿第二段给定的门控路径，每个幅度都对应一个能量轴方向 $\beta(u)$ 和一个能隙 $2\epsilon(u)$。校准时这两个量由低能哈密顿量直接读出：

$$
h_2(u)=\eta_0(1-u)Z+\frac{E_1u}{\sqrt{(1-u)^2+u^2}}Y
      =\epsilon(u)\big[\cos\beta(u)\,Z+\sin\beta(u)\,Y\big].
$$

**能量轴该转多快？** 在跟随能量轴的标架中，进动由 $\epsilon Z+(\hbar\dot\beta/2)X$ 产生。只要两项保持固定比例 $\delta_0$，进动方向就始终沿 $Z+\delta_0 X$。因此，能量轴从 $+Z$ 转向 $+Y$ 的角速度必须满足

$$
\boxed{\frac{d\beta}{d\tau}=\delta_0\,\frac{2\epsilon(u)}{\hbar}} .
$$

**门控幅度该升多快？** 能隙越小，能量轴就应转得越慢。同样的幅度增量能让能量轴转过多少，由路径的斜率 $d\beta/du$ 决定。用链式法则把角速度换成门控幅度的上升速度，即得精确波形的方程
$$
\boxed{\frac{du}{d\tau}=
\frac{2\delta_0\,\epsilon(u)}{\hbar\,d\beta/du}},\qquad u(0)=0 .
$$

给定 $E_1,\eta_0$ 和 $\delta_0$，右端只依赖当前幅度 $u$。从 $u=0$ 按这个速度走到 $u=1$，沿途的 $u(\tau)$ 就是波形，到达时刻就是段长 $T$。本协议用第二段确定这条波形，第一、三段按相同段长重播。

**由速度得到的波形解。** 对任意校准比值 $r_0>0$，将上述方程求得的门控速度 $\dot u$ 作余弦投影，就得到包络的各阶正弦系数。精确解按每段的实际时间 $\tau$ 写为

$$
\begin{aligned}
u(\tau)&=\frac{\tau}{T}+
  \sum_{n=1}^{\infty}b_n(r_0)\sin\!\left(\frac{n\pi\tau}{T}\right),
  \qquad 0\leq\tau\leq T,\\
b_n(r_0)&=\frac{2}{n\pi}\int_0^T
  \dot u(t)\cos\!\left(\frac{n\pi t}{T}\right)\,dt .
\end{aligned}
$$

### 二、代入这条波形后三段演化

**第一段沿 $Z$ 轴走一条直线。** 在平行输运标架中，写 $H_1=h_{1Z}Z$。校准点的场只有一个分量，包含两个相反的贡献：
$$
h_{1Z}(u)=
\underbrace{-E_1\frac{1-u}{q(u)}}_{\text{$E_1$贡献}}
+\underbrace{\eta_0\frac{u^2}{q(u)}}_{\text{$t_1$贡献}},
\qquad q(u)=\sqrt{(1-u)^2+u^2}.
$$

门控刚开始时，弱隧穿为零，场指向 $-Z$。随着 $u$ 升高，杂化项的投影逐渐减弱，弱隧穿幅度 $\eta_0u$ 与它的投影因子 $u/q(u)$ 同时增大。场端点因而沿 $Z$ 轴从 $-E_1$ 走到 $+\eta_0$。两项恰好抵消的位置满足

$$
r_0u_*^2=1-u_*,\qquad u_*=\frac{2}{1+\sqrt{1+4r_0}} .
$$

对 $r_0>0$，等式左边随 $u$ 增大，右边随 $u$ 减小，因此段内只反号一次。穿过原点时，Bloch 角速度 $2h_{1Z}/\hbar$ 变号。



**第二段沿四分之一圆弧从 $+Z$ 转到 $+Y$。**用校准能量轴的角度 $s=\beta_{r_0}(\tau)$ 标记时间。于是可以把固定轴解写成

$D_{2,0}(s)=F(s)\exp[-is(Z+\delta_0 X)/(2\delta_0)]$，其中 $F(s)=e^{isX/2}$。这里第二段哈密顿\(H_2(\tau)=\epsilon(\tau)(\cos s\,Z+\sin s\,Y)\)

对 $s$ 求导，即可在平行输运标架中读出驱动
$$
\begin{aligned}

&K(s)=\frac{H_2(\tau)}{\hbar\,ds/d\tau}=
i(\partial_s D_{2,0})D_{2,0}^{\dagger}\\
&=-\frac X2+F(s)\frac{Z+\delta_0X}{2\delta_0}F^\dagger(s)\\
&=\frac{\cos s\,Z+\sin s\,Y}{2\delta_0}.
\end{aligned}
$$



#### 三段轨迹

取 $E_1=\eta_0=0.01C$，用完整的一圈校准波形，令 $|+X\rangle$ 从第一段连续演化到第三段。这个输入在两个 $Z$ 分支上都有振幅，因此相对相位的变化可以从 Bloch 矢量转过的角度读出。

![固定轴下一次连续演化，上排为两段轨道平面和第二段能量标架中的 Bloch 球，下排为同一进度的转角](../figures/fixed_axis_three_stage_geometry.png)

左图从 $+Z$ 方向俯视。蓝弧从 $+X$ 走到方块，橙弧折返到菱形。本例比值 $r_0=1$，在 $\tau/T=0.7582$ 抵达抵消点 $u_*\simeq0.618$。

三段的相位相加: 第二段末端的 $F_f$ 把 $Z$ 轴转为 $Y$ 轴，即 $F_fZF_f^\dagger=Y$。第一段是在输入 $Z$ 分支上积累相位，第三段是在它对应的输出 $Y$ 分支上继续积累。因此
$$
D_{\rm cal}=D_3(T)D_2(T)D_1(T)
=-F_f e^{-i\Gamma Z},\qquad
\Gamma=\phi_1(1)+\frac{E_1T}{\hbar}.
$$

### 三、同一条脉冲上，比值偏移怎样改变动力学？

固定 $r_0$ 校准的包络、公共段长 $T$ 和 $E_1$，只把弱隧穿峰值从 $\eta_0$ 改为 $\eta$。记 $p=r/r_0=1+\varepsilon$。下图放大比值变化以看清椭圆，随后用 $r_0=1$、$\varepsilon=\pm0.01$ 研究小漂移对态的影响。

| 驱动 | 固定波形后，把比值从 $r_0$ 改为 $r=\eta/E_1>0$ |
|---|---|
| 第一段，物理时间中的 $Z$ 分量 | 场仍沿 $Z$ 轴从 $-E_1$ 走到 $+rE_1$。抵消点移到 $u_*(r)=2/(1+\sqrt{1+4r})$。增大 $r$ 时，在更小的门控幅度就折返，因此同一条上升波形上反向时刻提前；减小 $r$ 时推迟。 |
| 第二段，按同一校准角 $s$ 写出的归一化 $(Z,Y)$ 分量 | $(\cos s,\sin s)$ 变为 $(p\cos s,\sin s)$。增大 $r$ 将圆沿 $Z$ 方向拉宽，减小 $r$ 将圆压窄，两者都产生椭圆弧。 |



#### 第一段的段末相位随比值沿直线变化

第一段始终绕 $Z$ 轴转动，$D_1(T;r)=e^{-i\phi_1(T;r)Z}$。在不同次运行之间改变 $r=\eta/E_1$，哈密顿量中只有弱隧穿项的系数随 $r$ 缩放。对同一条波形 $U(t)$，易得

\[ \boxed{ \phi_1(\tau;r)-\phi_1(\tau;r_0) =(r-r_0)\frac{E_1}{\hbar} \int_0^\tau\frac{U(t)^2}{\sqrt{(1-U(t))^2+U(t)^2}}\,dt . } \]

![image-20261127003927204](/home/asice-cloud/.config/Typora/typora-user-images/image-20261127003927204.png)



#### 第二段的驱动从圆变成椭圆

固定校准波形，取 $p=r/r_0=\eta/\eta_0>0$。在同一物理时刻 $\tau$，令 $u=U(\tau)$。校准能量轴从 $+Z$ 转过的角度为 $s=\beta_{r_0}(\tau)$，校准正能量为 $\epsilon_0(\tau)$。由 $\epsilon_0\cos s=\eta_0(1-u)$ 和 $\epsilon_0\sin s=E_1u/q(u)$，实际驱动的哈密顿量为

$$
H_2(\tau;p)=p\eta_0(1-u)Z+\frac{E_1u}{q(u)}Y
=\epsilon_0(\tau)\big[p\cos s\,Z+\sin s\,Y\big].
$$

所有运行共用校准时间表 $\hbar\,ds/d\tau=2\delta_0\epsilon_0(\tau)$。在 $i\hbar\,\partial_\tau D_2=H_2D_2$ 中换元，就得到椭圆驱动：

$$
\boxed{K_2(s;p)=\frac{H_2(\tau;p)}{\hbar\,ds/d\tau}
=\frac{p\cos s\,Z+\sin s\,Y}{2\delta_0}},
\qquad i\partial_sD_2=K_2D_2,\quad D_2(0;p)=I.
$$

图中的横纵坐标 $(h_Z,h_Y)$ 是 $2\delta_0K_2$ 的两个系数。随着 $s$ 从 $0$ 增至 $\pi/2$，场端点走过的弧满足

$$
\underbrace{(\cos s,\sin s)}_{\text{校准圆弧}}
\ \longrightarrow\
\underbrace{(p\cos s,\sin s)}_{\text{变比值后的场}},\qquad
\boxed{\left(\frac{h_Z}{p}\right)^2+h_Y^2=1}.
$$

沿这条驱动弧，第二段的传播矩阵为

$$
\boxed{D_2(s;p)=\mathcal T_s\exp\!\left[
-\frac{i}{2\delta_0}\int_0^s
\underbrace{(p\cos v\,Z+\sin v\,Y)}_{\text{椭圆偏振驱动}}\,dv\right].}
$$

这里的正弦、余弦以校准角 $s$ 为变量，实际播放的门控包络仍由第一部分给出。$\mathcal T_s$ 表示按经过弧上各点的先后顺序相乘，较晚的小旋转写在左边。校准时，取出 $F(s)$ 后各步绕同一根轴，可以直接累加转角。偏离校准比值后，随动标架中的进动轴也沿途改变。



#### 在三维 Bloch 球上看椭圆驱动后的三段演化

![两行分别从正 X 态与正 Z 态出发，三列给出三个阶段的 Bloch 轨迹。第二段北极局部放大标出校准终点及两个偏移终点](../figures/ellipse_dynamics_bloch_3d.png)

每行沿同一颜色从左往右读，上一段的末态接入下一段。右上角小图给出第二段从 $+Z$ 转向 $+Y$ 的归一化驱动场。中列跟随各次运行自己的能量轴，进动轴倾角为 $\arctan[\delta_0p/(p^2\cos^2 s+\sin^2 s)^{3/2}]$。本例 $E_1=\eta_0=0.01C$，一圈校准条件 $\delta_0=1/\sqrt{15}$ 给出固定倾角 $14.48^\circ$。蓝线对应的倾角逐渐减小，橙线对应的倾角逐渐增大。

**下排看第二段产生的偏转。** 从 $|+Z\rangle$ 出发，第一段只给这个态积累相位，三个比值都从中列同一个北极进入第二段。在放大的球面上，灰色校准轨迹绕 $\mathbf n_0$ 一圈回到北极，蓝色和橙色方块落在北极两侧，与北极的球面夹角分别为 $15.1^\circ$ 和 $15.3^\circ$。段末中列的 $+Z$ 对应右列的 $+Y$。第三段绕 $Y$ 旋转，灰点停在轴上，蓝、橙两点各自沿圆弧运动，保留进入第三段时与校准态的夹角。

**上排看第一段积累的相对相位。** 从 $|+X\rangle$ 出发，同一个绕 $Z$ 的演化使态沿赤道前进再折返。各比值的段末方块分开，第二段入口也随之分开。两行一起给出同一演化对两个垂直 Bloch 方向的作用，足以确定任意输入态的球面旋转。
