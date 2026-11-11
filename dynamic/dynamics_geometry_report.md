# 动力学演化的几何解释与可调相位

## 先看约束与结果

在第二段保持原模型的联动关系 $d=0$、$|t_2|=C(1-u)$、$|t_3|=Cu$、$|t_1|=\eta(1-u)$，其中 $u:0\to1$，$E_1,\eta,C>0$。定义

$$
q(u)=\sqrt{u^2+(1-u)^2},\qquad
\epsilon(u)=\sqrt{\eta^2(1-u)^2+\frac{E_1^2u^2}{q(u)^2}}.
$$

**需要施加的参数约束是第二段的速度方程**：

$$
\boxed{\delta(u)=
\frac{\hbar E_1\eta\,\dot u}{2\epsilon(u)^3}
\left[\frac{(1-u)^2}{q(u)^3}+\frac{u}{q(u)}\right]
=\delta_n=\frac{1}{\sqrt{16n^2-1}},\qquad n=1,2,\ldots.}
$$

等价地，给定 $E_1$、$\eta$ 和整数 $n$ 后，按

$$
\begin{aligned}
\dot u&=\frac{2\delta_n\epsilon(u)^3}
{\hbar E_1\eta\left[(1-u)^2/q(u)^3+u/q(u)\right]},\\
T_{2,n}&=\frac{\hbar}{2\delta_n}\int_0^1\frac{\beta_u(u)}{\epsilon(u)}\,du,
\quad \beta_u=\frac{E_1\eta}{\epsilon^2}
\left[\frac{(1-u)^2}{q^3}+\frac{u}{q}\right]
\end{aligned}
$$

安排波形与总时长，取边界条件 $u(0)=0$、$u(T_{2,n})=1$。这里 $\eta$ 是 $|t_1|$ 的最大幅度，$E_1/\eta$ **无需取某个特殊常数**；改变该比值会改变所需波形。常 $\delta$ 使活动标架的进动轴固定；离散值 $\delta_n$ 进一步使第二段走完 $n$ 圈并在末端消除低能态之间的混合。$C$ 不出现在领先二维速度方程中，但决定辅助模式能隙，不能据此任意取小。

在该条件下，循环终点再等待 $w$，完整低能动力学为

$$
\boxed{\begin{aligned}
D(w)&=F_f e^{-i\Gamma(w)Z},\qquad F_f=e^{i\pi X/4},\\
\Gamma(w)&=\phi_1+\frac{E_1T_3}{\hbar}+n\pi+\frac{E_1w}{\hbar}.
\end{aligned}}
$$

其中 $\phi_1$ 是第一段累计角，$T_3$ 是第三段时长。这是**固定旋转乘可调相对相位**，不是原基底中的纯 $Z$ 相位；物理循环门还需乘几何返回 $B$，即 $U=BD$。以下解释约束的来源和级数证明；完整物理误差条件见[研究正文](phase_control_derivation.md)。

## 1. 参考文献的模型与处理思路

[Fehse 等的 fast-QUAD 论文](../arts/2023_Fehse_generalized_fast_quasiadiabatic_transfer.pdf)考虑有效两态哈密顿量 $H_{\rm p}=\hbar B_{\rm p}(\cos\theta\,\sigma_z+\sin\theta\,\sigma_x)/2$。它通过安排参数速度，使 $\delta=\dot\theta/B_{\rm p}$ 保持常数。在瞬时本征态标架中，能量劈裂项与标架转动项的比例因而不变，Bloch 向量绕固定倾斜轴进动；整圈后，两个分支的相位干涉使态返回。论文还讨论额外首尾旋转的 generalized 协议；这里借鉴的是**不加那些物理旋转的标准常 $\delta$ 思路**。[FAQUAD 论文](../arts/2015_Martinez_Garaot_fast_quasiadiabatic_dynamics.pdf)提供了沿固定参数路径安排速度的背景。

对我们的第二段，$B_{\rm p}=2\epsilon/\hbar$、$\theta=\beta$，所以文献的 $\delta$ 正是上面的 $\hbar\dot\beta/(2\epsilon)$。文献主要关心末端布居转移；我们保留**完整二维传播矩阵和相对相位**。上式的常轴性质是设计出来的活动标架动力学性质，不是原 Majorana 哈密顿量的额外守恒对称性。

## 2. 我们的模型与移动低能标架

从 [PRB 111 的非理想编织模型](../arts/prb111.pdf)采用的有效 Majorana 哈密顿量出发，取与原模型对应的记号

$$
H=i\gamma_a(d\gamma_b+u_2\gamma_2-u_3\gamma_3)
+i\gamma_1(u_1\gamma_b+E_1\gamma_2).
$$

其中 $u_1=|t_1|$、$u_2=|t_2|$、$u_3=|t_3|$，三段均用 $u:0\to1$ 参数化，令 $v=1-u$；控制分别为

| 段 | $d$ | $u_2$ | $u_3$ | $u_1$ |
|---|---|---|---|---|
| I | $Cv$ | $Cu$ | $0$ | $\eta u$ |
| II | $0$ | $Cv$ | $Cu$ | $\eta v$ |
| III | $Cu$ | $0$ | $Cv$ | $0$ |

强耦合先将 $\gamma_a$ 与 $\gamma_c=(d\gamma_b+u_2\gamma_2-u_3\gamma_3)/(Cq)$ 配对成辅助模式。固定总宇称并近似保持其基态后，剩下两个多体低能态；沿同一连续平行输运基底 $\mathcal Q(t)$ 描述它们：

$$
\begin{aligned}
\mathcal Q^\dagger\mathcal Q&=I,\qquad
\mathcal Q^\dagger\dot{\mathcal Q}=0,\\
|\psi(t)\rangle&\simeq e^{i\int_0^tR(t')\,dt'/\hbar}\mathcal Q(t)c(t).
\end{aligned}
$$

对 $c(t)$，三段领先低能哈密顿量为

$$
\boxed{\begin{aligned}
h_1&=\frac{\eta u^2-E_1(1-u)}{q}Z,\\
h_2&=\eta(1-u)Z+\frac{E_1u}{q}Y,\\
h_3&=E_1Y,\qquad q=\sqrt{u^2+(1-u)^2}.
\end{aligned}}
$$

于是 $D_1=e^{-i\phi_1Z}$、$D_3=e^{-iE_1T_3Y/\hbar}$，只有第二段通常含非对易的时间排序。低能态在 Bloch 球上满足 $\dot{\boldsymbol m}=2\boldsymbol h\times\boldsymbol m/\hbar$：第一段绕 $Z$ 轴，第三段绕 $Y$ 轴；第二段的有效轴从 $Z$ 转向 $Y$。

![三段控制路径与平行输运标架](../read/figures/parallel_transport/parallel_transport_frame.png)

图 1：图中的箭头是 Majorana 线性组合的系数方向，不是两个多体态。基底沿闭环连续移动，最后回到同一低能空间却发生几何返回 $\mathcal Q_f=\mathcal Q_0B$、$B=e^{i\pi X/4}$。因而固定起点基底中的门是 $U=BD_3D_2D_1$；这里的 $B$ 来自基底变化，不要求原哈密顿量的强、弱两项对易。[PDF](../read/figures/parallel_transport/parallel_transport_frame.pdf)

## 3. 常轴进动如何产生可调相位

借鉴 [Fehse 等的 fast-QUAD 两态解](../arts/2023_Fehse_generalized_fast_quasiadiabatic_transfer.pdf)，并按 [FAQUAD 的时间安排思想](../arts/2015_Martinez_Garaot_fast_quasiadiabatic_dynamics.pdf)选择路径速度。第二段写作

$$
\begin{aligned}
h_2&=\epsilon(\cos\beta\,Z+\sin\beta\,Y),\\
\epsilon&=\sqrt{\eta^2(1-u)^2+E_1^2u^2/q^2},\\
\beta&=\operatorname{atan2}\!\left(\frac{E_1u}{q},\eta(1-u)\right).
\end{aligned}
$$

$\beta$ 从 $0$ 增加到 $\pi/2$。记 $z=\eta(1-u)$、$y=E_1u/q$，由 $\beta=\operatorname{atan2}(y,z)$ 得

$$
\beta_u=\frac{z\,y_u-y\,z_u}{z^2+y^2}
=\frac{E_1\eta}{\epsilon^2}
\left[\frac{(1-u)^2}{q^3}+\frac{u}{q}\right].
$$

因此 $\delta=\hbar\beta_u\dot u/(2\epsilon)$，恰好是开头的速度约束。令 $c=F\chi$、$F=e^{i\beta X/2}$，则这个换基给出

$$
i\hbar\dot\chi=\left(\epsilon Z+\frac{\hbar\dot\beta}{2}X\right)\chi.
$$

其中 $\epsilon Z$ 是瞬时能量，$\hbar\dot\beta X/2$ 是移动能量标架的联络项。它与上一节的 $\mathcal Q$ 不同：$\mathcal Q$ 跟随整个低能空间，$F$ 在这个二维空间**内部**旋转坐标。$F$ 只是换基，不对应额外施加的控制脉冲。

选择 $\delta=\hbar\dot\beta/(2\epsilon)=\delta_0>0$ 为常数，活动标架中的生成元变成 $\epsilon(Z+\delta_0X)$。不同时刻的生成元因而对易；**这就是本汇报所说的固定轴动力学对称性**，它不要求原来的 $h_2(t)$ 在不同时刻对易。取

$$
N_0=\frac{Z+\delta_0X}{\sqrt{1+\delta_0^2}},\qquad
\Phi(t)=\frac{2\sqrt{1+\delta_0^2}}{\hbar}\int_0^t\epsilon(t')\,dt',
$$

立即得到完整第二段传播，而不必留下时间有序指数：

$$
\boxed{D_2(t)=F(t)e^{-i\Phi(t)N_0/2}.}
$$

它表示 Bloch 向量在活动标架中绕固定倾斜轴 $N_0$ 进动。两条固定轴分支分别积累 $e^{\mp i\Phi/2}$，投回输入基底后形成干涉；中途可以混合，而在 $\Phi=2\pi n$ 时重新相消：

$$
|(F_f^\dagger D_2)_{21}|^2
=\frac{\delta_0^2}{1+\delta_0^2}\sin^2\frac{\Phi_f}{2},\qquad F_f=F(T_2)=e^{i\pi X/4}.
$$

![常轴进动与分支相位干涉](figures/fastquad_mechanism.png)

图 2：以 $\delta_1=1/\sqrt{15}$ 为例，固定轴的 Bloch 轨道转一圈；两支相位在终点重新相消。右侧画的是**两个低能态之间**的转移，不是辅助激发。[PDF](figures/fastquad_mechanism.pdf)

常 $\delta$ 的实际控制要求 $dt/du=\hbar\beta_u/(2\delta_0\epsilon)$；这指定的是第二段的时间安排，并未要求 $E_1/\eta$ 固定。因 $\beta_f=\pi/2$，有

$$
\Phi_f=\frac{\pi}{2}\sqrt{1+\delta_0^{-2}}.
$$

常 $\delta_0$ 只保证固定轴，**不自动保证终点无混合**。再令 $\Phi_f=2\pi n$，才得到 $\delta_n=(16n^2-1)^{-1/2}$ 与 $D_2(T_2)=(-1)^nF_f$。第一段的路径坐标记为 $u_{\rm I}(t)$，其累计角为

$$
\phi_1=\frac{1}{\hbar}\int_0^{T_1}
\frac{\eta u_{\rm I}(t)^2-E_1[1-u_{\rm I}(t)]}
{q(u_{\rm I}(t))}\,dt.
$$

接回第一、三段，利用 $YF_f=F_fZ$：

$$
\boxed{D_{\rm core}=D_3D_2D_1
=F_f e^{-i\Gamma_0Z},\qquad
\Gamma_0=\phi_1+E_1T_3/\hbar+n\pi.}
$$

在终点保持 $d=C$、$u_1=u_2=u_3=0$，等待 $w\ge0$；此时二维哈密顿量为 $E_1Y$。等待矩阵从左侧乘入，仍利用 $YF_f=F_fZ$，得到

$$
\boxed{D(w)=e^{-iE_1wY/\hbar}D_{\rm core}
=F_f e^{-i(\Gamma_0+E_1w/\hbar)Z}.}
$$

因此可连续调节的相对相位是 $2\Gamma(w)$。$n\pi$ 只给共同符号；连续旋钮是 $w$，第一、三段时长也能改变 $\Gamma_0$。整个推导保留固定旋转 $F_f$，没有做额外的物理补偿。

## 4. 从我们的级数推出同一结果

对第二段任意联动波形 $u=\rho(s)$、$s=t/T_2$，令

$$
\begin{aligned}
b&=1-\rho,\qquad g=\rho/q,\qquad P(s)=\int_0^s b(v)\,dv,\\
\nu&=\eta T_2/\hbar,\qquad\alpha=E_1T_2/\hbar.
\end{aligned}
$$

从 $iD_2'=(\nu bZ+\alpha gY)D_2$ 提出 $Z$ 传播，写 $D_2=e^{-i\nu PZ}W$。Dyson–Volterra 迭代得到

$$
J_0=1,\qquad
J_m(s;\nu)=\int_0^s g(v)e^{2i\nu P(v)}J_{m-1}(v;-\nu)\,dv,
$$

$$
\mathsf C_\nu=\sum_{j\ge0}(-1)^j\alpha^{2j}J_{2j},\qquad
\mathsf S_\nu=\sum_{j\ge0}(-1)^j\alpha^{2j+1}J_{2j+1}.
$$

偶数阶作用回到原 $Z$ 分量，奇数阶作用进入另一分量。两条复振幅组成**完整矩阵**：

$$
\boxed{D_2(s)=
\begin{pmatrix}
e^{-i\nu P}\mathsf C_\nu&-e^{-i\nu P}\mathsf S_\nu\\
e^{i\nu P}\mathsf S_\nu^*&e^{i\nu P}\mathsf C_\nu^*
\end{pmatrix}.}
$$

常 $\delta_0$ 不是让高阶项逐项消失，而是让核中的累计相位与权重彼此锁定。以 $\beta$ 为积分变量，有

$$
\nu P=\frac{\sin\beta}{2\delta_0},\qquad
\alpha g\,ds=\frac{\sin\beta}{2\delta_0}\,d\beta.
$$

定义 $I_m(\beta)=\alpha^mJ_m(s(\beta);\nu)$，对实参数的递推变成

$$
I_0=1,\qquad
\boxed{I_m(\beta)=\frac1{2\delta_0}\int_0^\beta
\sin\theta\,e^{i\sin\theta/\delta_0}I_{m-1}(\theta)^*\,d\theta.}
$$

该积分方程的矩阵初值问题经同一个 $F=e^{i\beta X/2}$ 换基，化为

$$
i\frac{d\widetilde D}{d\beta}
=\underbrace{\frac{Z+\delta_0X}{2\delta_0}}_{A_0}\widetilde D,\qquad
\widetilde D(0)=I.
$$

因 $A_0^2=(1+\delta_0^2)I/(4\delta_0^2)$，重新组织后的全阶级数可直接求和。记 $k=\sqrt{1+\delta_0^2}$、$\Theta=k\beta/(2\delta_0)$，得到

$$
\boxed{D_2(\beta)=e^{i\beta X/2}
\left[\cos\Theta\,I-i\sin\Theta\frac{Z+\delta_0X}{k}\right].}
$$

这与第 3 节的固定轴闭式是同一个**全过程矩阵**。原递推级数按 $\alpha$ 的幂次排列；上式是在常 $\delta$ 约束下对其全阶重新求和，不意味着原递推的高阶项逐项为零。利用 $|I_m(\beta)|\le[(1-\cos\beta)/(2\delta_0)]^m/m!$，级数一致收敛；其和与闭式满足同一初值问题，故由唯一性证明整个 $D_2(t)$ 矩阵相等。这比只核对一个末端重叠更强，但不是独立于低能模型的第二份物理验证。

在 $\beta_f=\pi/2$，级数给出的目标非对角元化为

$$
\boxed{(F_f^\dagger D_2)_{21}
=-i\frac{\delta_0}{\sqrt{1+\delta_0^2}}
\sin\!\left(\frac{\pi\sqrt{1+\delta_0^2}}{4\delta_0}\right).}
$$

令其为零，恢复同一个 $\delta_n$ 与 $D_2=(-1)^nF_f$，再乘 $D_3,D_1$ 和终点等待便得到同一个 $\Gamma(w)$。

![同一常 delta 波形上的闭式与级数对照](figures/report_series_equivalence.png)

图 3：左图显示 $n=1$ 时中途混合、终点返回零；有限阶级数逐渐逼近文献闭式。右图比较**完整二维矩阵**的全过程最大差及阶乘型余项界。它验证计算表达，不是完整四维模型的泄漏数据。[PDF](figures/report_series_equivalence.pdf) · [绘图代码](../read/code/plot_report_series_equivalence.py)

## 汇报结论

常 $\delta$ 把变轴动力学化为固定轴进动；整圈返回让两支振幅在终点相消；终点等待只改相对相位，不改变核心波形。文献方法最直接地**构造和解释**相位，级数方法证明我们先前的通用传播式在同一波形上**全矩阵一致**。

这些结论在领先低能二维模型内成立。辅助模式泄漏、控制接头和累计投影修正仍需对选定的 $C,E_1,\eta,T_j$ 作完整模型核验，不能由图 3 的级数收敛推出物理误差大小。
