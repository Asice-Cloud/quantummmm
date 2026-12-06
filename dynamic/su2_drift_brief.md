# 比值漂移如何改变 Majorana 编织动力学？

|  | 符号与含义 |
| --- | --- |
| 保持固定 | 门控波形、各段时钟和杂化能 $E_1>0$ |
| 发生漂移 | 弱隧穿峰值 $\eta=\max_t\lvert t_1(t)\rvert$，校准值为 $\eta_0$ |
| 比值相对校准值的倍数 | $p=r/r_0=\eta/\eta_0>0$，其中 $r=\eta/E_1$、$r_0=\eta_0/E_1$，校准时 $p=1$ |

每次运行取定一个 $p$。传播方程对任意 $p>0$ 成立。本文关心 $r$ 接近所选校准比值 $r_0$ 时的响应，对应 $p$ 接近 $1$。

## 1. 固定轴判据

**在校准标架中，传播只绕原轴进动，当且仅当它保持固定轴算符 $N_0$。**

以校准能量轴的转角 $s$ 表示第二段进度，段末 $S=\pi/2$。校准波形使 $\delta_0=\hbar\dot s/(2E_c)>0$ 保持常数，其中 $2E_c$ 是校准时的低能劈裂。

在二维低能空间中去掉共同相位，第二段传播 $D_p\in SU(2)$ 满足

$$
\begin{aligned}
i\partial_sD_p &= G_p D_p,\qquad D_p(0)=I,\\
G_p &= \frac{p\cos s\,Z+\sin s\,Y}{2\delta_0}.
\end{aligned}
$$

$(Z,Y)$ 平面上的驱动走过四分之一椭圆。校准时 $p=1$，驱动走过四分之一圆。在标架 $F=e^{isX/2}$ 中写 $V_p=F^\dagger D_p$，校准解为

$$
V_1(s)=e^{-ihsN_0/2},\qquad
hN_0=X+Z/\delta_0,\qquad h=\sqrt{1+\delta_0^{-2}} .
$$

$\boldsymbol\sigma=(X,Y,Z)$ 是逻辑 Pauli 矩阵，$N_0=\boldsymbol n_0\cdot\boldsymbol\sigma$ 对应单位校准轴 $\boldsymbol n_0$。所有绕它的旋转组成稳定子群 $H=\{e^{-i\theta N_0/2}:\theta\in\mathbb R\}\simeq U(1)$。判断漂移后的传播是否仍在这个子群，只需检验是否成立

$$
\boxed{V_p\in H\quad\Longleftrightarrow\quad V_pN_0V_p^\dagger=N_0.}
$$

## 2. 第二段末的轴偏转

**对每个有限的校准参数 $\delta_0>0$，小漂移都会留下一阶轴偏转,即一个小旋转+垂直偏移。**

### 在校准点比较两次传播

记校准传播为 $D_c=D_{p=1}$。在同一进度 $s$，用相对传播 $W(s;p)=D_c^\dagger D_p=V_1^\dagger V_p$ 扣除校准旋转。已知 $V_1\in H$，又有 $V_p=V_1W$，因此

$$
V_p\in H\quad\Longleftrightarrow\quad W\in H
\quad\Longleftrightarrow\quad WN_0W^\dagger=N_0 .
$$

段末记 $W_2=W(S;p)$。校准时 $W_2=I$。比值漂移后，我们要检验 $W_2$ 是否仍保持 $N_0$ 的方向，从而判断漂移是否只改变了绕原轴的累计转角。

令 $\varepsilon=p-1=(r-r_0)/r_0$，于是 $p=1+\varepsilon$ 是恒等式，生成元之差 $G_p-G_1=\varepsilon\cos s\,Z/(2\delta_0)$ 也是精确的。以下取 $|\varepsilon|\ll1$，用校准点的斜率计算小漂移的一阶响应。对传播方程 $i\partial_sW=D_c^\dagger(G_p-G_1)D_cW$ 在校准点沿 $p$ 求导，得到李代数切向量

$$
\begin{aligned}
\left.\partial_pW_2\right|_{p=1}
  &= -\frac{i}{2}\boldsymbol k\cdot\boldsymbol\sigma,\\
\boldsymbol k\cdot\boldsymbol\sigma
  &= \frac1{\delta_0}\int_0^S\cos s\,D_c^\dagger(s)ZD_c(s)\,ds .
\end{aligned}
$$

伴随作用 $D_c^\dagger ZD_c$ 把各时刻的扰动方向转回同一个入口坐标，积分给出段末的旋转向量 $\boldsymbol k$。

### 将小旋转投影到校准轴

写 $\boldsymbol k=k_\parallel\boldsymbol n_0+\boldsymbol k_\perp$。对固定轴判据作一阶展开，

$$
\begin{aligned}
W_2N_0W_2^\dagger-N_0
 &= -\frac{i\varepsilon}{2}[\boldsymbol k\cdot\boldsymbol\sigma,N_0]
    +O(\varepsilon^2)\\
 &= \varepsilon(\boldsymbol k_\perp\times\boldsymbol n_0)
             \cdot\boldsymbol\sigma+O(\varepsilon^2).
\end{aligned}
$$

| 相对校准轴的分量 | 第二段末的一阶效应 |
| --- | --- |
| 平行分量 $k_\parallel$ | 沿原轴多小旋转 $\varepsilon k_\parallel$。两个本征方向上的对角元分别增加相位 $\mp\varepsilon k_\parallel/2$。 |
| 垂直分量 $\boldsymbol k_\perp$ | 算符轴在方向球 $SU(2)/H$ (垂直方向)上偏转，角度为 $\lvert\varepsilon\rvert\,\lVert\boldsymbol k_\perp\rVert$。 |

在本模型中，段末积分给出 $\lVert\boldsymbol k_\perp\rVert>0$。校准进动走完 $m$ 圈时，$hS=2\pi m$，即 $h=4m$，两个分量简化为

$$
\begin{aligned}
k_\parallel &= \frac{\pi}{4}\left(h-\frac1h\right),\\
\boldsymbol k_\perp &= b_m\hat{\boldsymbol y},\qquad
b_m=\frac{3\sqrt{h^2-1}}{h^2-4}.
\end{aligned}
$$

### 单圈校准下的二阶偏角

当 $m=1$、$h=4$ 时，一阶给出共同的偏角斜率 $\sqrt{15}/4$。第二段各时刻的微小旋转依次相乘，其对易子给出二阶修正。令 $\varepsilon=p-1$，段末偏角以弧度计为

$$
\boxed{\displaystyle
\Theta_\perp=\frac{\sqrt{15}}4\,|\varepsilon|
\left(1-\frac54\varepsilon\right)+O(|\varepsilon|^3).}
$$

同样的漂移幅度下，升高比值使括号内的因子小于 $1$，降低比值使它大于 $1$。因此二阶已经给出了右图两支的分离方向和大小。[二阶系数的推导](research/su2_drift_geometry.md#second-order)

![图 1　单圈校准下的驱动、轴偏转与二阶预测误差](figures/operator_tilt_check.png)

**图 1　单圈校准下的轴偏转。** 左图是原始椭圆驱动，中图叠加相对传播的轴轨迹与原始驱动直接积分得到的方向。右上比较段末偏角，右下单独显示二阶预测减去直接积分的差值。漂移 $10\%$ 时，二阶预言升、降两支相差 $1.387^\circ$，直接积分给出 $1.384^\circ$。

