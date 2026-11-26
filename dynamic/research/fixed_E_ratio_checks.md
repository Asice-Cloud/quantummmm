# 局部响应的推导与核验

沿用[正文](fixed_E_ratio_dynamics.md)的一圈标定，$s=\beta_{r_0}(t)$、$L=\pi/2$、$\delta_0=1/\sqrt{15}$，定义 $p=r/r_0=1+\varepsilon$。所有矩阵均作用在二维低能空间。

<a id="three-stages"></a>

## A. 第一段相位和三段乘积

令 $\tau$ 为段内时间，$u=u_{\rm I}(t)$ 是第一段的进度，$q_{\rm I}=\sqrt{u^2+(1-u)^2}$。第一段实际弱隧穿为 $\eta u$，投影到低能空间后得到 $Z$ 分量 $[\eta u^2-E_1(1-u)]/q_{\rm I}$。代入 $\eta=r_0 E_1(1+\varepsilon)$，积分给出

$$
\begin{aligned}
\phi_{1,0}(\tau)&=\frac{E_1}{\hbar}\int_0^\tau\frac{r_0u^2-(1-u)}{q_{\rm I}}\,dt,\\
k_1(\tau)&=\frac{r_0E_1}{\hbar}\int_0^\tau\frac{u^2}{q_{\rm I}}\,dt,\\
D_1(\tau;p)&=e^{-i[\phi_{1,0}(\tau)+\varepsilon k_1(\tau)]Z}.
\end{aligned}
$$

第一段末端记 $D_{1,0}=e^{-i\phi_{1,0}(T_1)Z}$、$k_1=k_1(T_1)$。第二段期间，累计传播的相对矩阵精确等于
$$
D_{1,0}^\dagger[D_{2,0}^\dagger(s)D_2(s;p)]D_{1,0}\,e^{-i\varepsilon k_1 Z}.
$$
保留一阶得到 $K(t)=k_1Z+D_{1,0}^\dagger A(s)D_{1,0}$。进入第三段后，实际传播和校准传播都左乘 $D_3(\tau)=e^{-i E_1\tau Y/\hbar}$。在相对矩阵中 $D_3^\dagger D_3=I$，故沿用第二段末端的 $K(t)$。[三段末端结果](fixed_E_ratio_dynamics.md#cycle-response)

<a id="ordered-series"></a>

## B. 第二段的有序级数与误差界

令 $S=D_{2,0}^\dagger D_2$，$H_I(v)=\cos v\,D_{2,0}^\dagger(v)Z D_{2,0}(v)/(2\delta_0)$，则 $iS'=\varepsilon H_I S$、$S(0)=I$。有序积分递推为
$$
A_0=I,\qquad A_n(s)=\int_0^s H_I(v)A_{n-1}(v)\,dv,\qquad
S(s)=\sum_{n\ge0}(-i\varepsilon)^n A_n(s).
$$
正文的 $A(s)$ 即 $A_1(s)$。由 $\|H_I(v)\|=\cos v/(2\delta_0)$，令 $x=|\varepsilon|\sin s/(2\delta_0)$，则 $\|S-I+i\varepsilon A_1\|\le e^x-1-x$，故一阶展开的矩阵余项在整段上一致为 $O(\varepsilon^2)$。

把 $D_{2,0}=F_0U_0$、$U_0=e^{-2ivN_0}$ 代入递推。利用 $F_0^\dagger ZF_0=\cos v\,Z-\sin v\,Y$，有
$$
A_1(L)=\frac{1}{2\delta_0}\int_0^L U_0^\dagger
\left[\cos^2v\,Z-\sin v\cos v\,Y\right]U_0\,dv .
$$
用 $U_0=\cos(2v)I-i\sin(2v)N_0$ 逐项积分，沿 $X,Y,Z$ 的系数分别为 $15\pi/128,\sqrt{15}/8,15\sqrt{15}\pi/128$。合并 $X,Z$ 分量即得正文的 $15\pi N_0/32+\sqrt{15}Y/8$。误差界针对二维传播的级数截断；对原模型的低能投影另有能隙、门控速度和累计误差条件。[投影误差](../../read/error_bounds.md)

<a id="branch-flips"></a>
<a id="angle-bounds"></a>

## C. 瞬时分支的相位与转移

写 $g^2=p^2\cos^2s+\sin^2s$、$\beta=\operatorname{atan2}(\sin s,p\cos s)$。能量标架 $F=e^{i\beta X/2}$ 中的生成元为 $aZ+bX$，其中 $a=g/(2\delta_0)$、$b=p/(2g^2)$。进动轴倾角为 $\vartheta=\arctan(b/a)$，单支相位速率为 $\Omega=\sqrt{a^2+b^2}$。再用 $G=e^{-i\vartheta Y/2}$ 对准进动轴，原坐标中的态为 $c=FG(a_+,a_-)^T$。分支振幅 $(a_+,a_-)^T$ 按生成元 $\Omega Z-\vartheta'Y/2$ 演化。记 $\Phi(s)=\int_0^s\Omega(v)\,dv$、$\varphi=2\Phi$。

记 $R=FG$，精确传播可写成 $D_2(s)=R(s)e^{-i\Phi(s)Z}W(s)R^\dagger(0)$，其中 $W(0)=I$ 且 $dW=(i/2)(\sin\varphi\,X+\cos\varphi\,Y)W\,d\vartheta$。轴倾角的每次变化都产生一次小旋转，其方向由当时已积累的相对相位决定。

对正分支输入，$P_-=|a_-|^2$。定义 $q=-2e^{-i\varphi}a_+^*a_-$，则精确有
$$
dq=(1-2P_-)e^{-i\varphi}d\vartheta,\qquad |q|^2=4P_-(1-P_-).
$$
从 $a_-(0)=0$ 出发，由振幅方程可得 $|d|a_-|/ds|\le |\vartheta'|\sqrt{1-|a_-|^2}/2$（在模为零处取单侧界）。$\vartheta$ 在本脉冲上单调且属于 $(0,\pi/2)$，故 $P_-\le\sin^2(|\vartheta(s)-\vartheta(0)|/2)<1/2$。图上离原点越远，占据越大。

提出对角相位后，一次转移的核为 $k=\vartheta'e^{-i\varphi}/2$，定义 $B_0=1$、$B_m(s)=\int_0^s k(v)\overline{B_{m-1}(v)}\,dv$。瞬时分支占据为 $|B_1-B_3+B_5-\cdots|^2$。在校准点附近有
$$
\vartheta'=\frac{3\sqrt{15}}{16}\varepsilon\sin(2s)+O(\varepsilon^2),\qquad
\Phi(s)=2s+\varepsilon\left[\frac{15s}{16}+\frac{13\sin(2s)}{32}\right]+O(\varepsilon^2).
$$
因此 $B_1$ 的首项为 $(3\sqrt{15}/32)\varepsilon\int_0^s\sin(2v)e^{-4iv}\,dv$，模平方给出下文的瞬时分支占据。

若还要区分中心两侧的等幅对数失配，可取 $h=\ln(r/r_0)$。已有的端点展开给出 $P_-(L)=15h^2[1-27h/8+O(h^2)]/1024$。这个三次不对称项属于随实际轴读出的 $P_-$。其来源可用 $d=|\vartheta(L)-\vartheta(0)|/2$ 和 $\rho=|B_1(L)|/d$ 看出。此时 $d=(3\sqrt{15}/32)|h|(1-7h/16+O(h^2))$，$\rho=1/3-5h/12+O(h^2)$，而 $P_-(L)=d^2\rho^2+O(d^4)$。

另一种既有求值方式是直接在能量标架中算完整矩阵。令 $J=\int_0^s a(v)\,dv$、$K_E=b e^{2iJ}$、$I_0=1$、$I_m(s)=\int_0^s K_E(v)\overline{I_{m-1}(v)}\,dv$。以 $\mathcal C=\sum_{n\ge0}(-1)^nI_{2n}$、$\mathcal S=\sum_{n\ge0}(-1)^nI_{2n+1}$ 表示偶、奇两列系数，则
$$
D_2=F e^{-iJZ}
\begin{pmatrix}\mathcal C&-i\mathcal S\\-i\mathcal S^*&\mathcal C^*\end{pmatrix}.
$$
连续代入两次递推可得 $I_{m+2}(s)=\int_0^s K_E(v)\int_0^v\overline{K_E(w)}I_m(w)\,dw\,dv$。两列和都满足 $f''-(K_E'/K_E)f'+|K_E|^2f=0$，初值分别为 $(f,f')=(1,0),(0,K_E(0))$。要比较同一个输入，用 $D_{2,0}^\dagger D_2$；要计算瞬时分支占据，则取 $G^\dagger(s)F^\dagger(s)D_2(s)G(0)$ 的 $(2,1)$ 元的模平方。

<a id="amplitude-geometry"></a>
<a id="branch-peak"></a>

### 固定参考分支与瞬时分支的读出

固定第二段输入 $|+N_0\rangle$，沿校准后的 $D_{2,0}(L)|-N_0\rangle$ 读出，一圈标定下 $A(L)$ 的 $Y$ 分量给出 $P_{\rm ref}(L)=15\varepsilon^2/64+O(\varepsilon^3)$。下图采用另一种制备与读出：每次都从**该次运行自身的正进动分支**出发，逐时刻读出瞬时负分支占据 $P_-(s)$。

![第二段瞬时分支的相干轨迹与负分支占据](../figures/ratio_coherence_geometry.png)

左图画去掉对角进动相位后的横向 Bloch 分量，点距原点越远，右图中的负分支占据越大。图例取 $r_0=1$，两侧曲线对应 $\varepsilon=\pm0.1$。近中心时，每小段轴倾斜产生的转移振幅正比于 $\varepsilon\sin(2s)e^{-4is}\,ds$。相位随进度转动，后来的贡献可以指向原点，使占据回落。积分给出

$$
P_-(s)=\frac{15}{1024}\varepsilon^2\sin^4s\,(9-8\sin^2s)+O(\varepsilon^3).
$$

在领先阶，轴倾角对 $s$ 的变化率绝对值在 $s=\pi/4$ 达峰，占据到 $s=\pi/3$ 才达峰，段末降至峰值的 $16/27$。端点系数 $15/1024$ 属于瞬时分支读出。固定 $+Z$ 输入的读出见[累计响应曲线](#response-curve)。[分支方程](fixed_E_ratio_checks.md#branch-flips) · [已有核验](fixed_E_ratio_checks.md#near-balance)

<a id="near-balance"></a>

## D. 瞬时分支占据的局部核验

下图和数据采用 $r_0=1$、$E_1=0.01C$。表中相位是分支生成元的对角项积分 $2[\Phi(L)-\pi]$。转移概率采用每次运行自身的进动分支制备与读出。

![固定杂化能时的相位积累与分支混合](../figures/fixed_E_ratio_mechanism.png)

横轴为参考角度进度 $s/(\pi/2)$，与实际时间单调对应。左图实线是对角项的精确累计相位，点线是一阶展开。右图实线由原始二维方程传播得到，虚线为本附录 C 节给出的校准点展开。所示比值为 $r=0.95,1.05$，有限偏差造成两条归一化概率曲线分离。

| $r$ | 原二维方程的末端 $P_-$ | 二阶首项 | 对角相对相位积累变化（rad） |
|---|---:|---:|---:|
| 0.99 | $1.53116\times10^{-6}$ | $1.46484\times10^{-6}$ | $-0.0293898$ |
| 1 | 约零 | 0 | 0 |
| 1.01 | $1.40290\times10^{-6}$ | $1.46484\times10^{-6}$ | $+0.0295141$ |

已有记录在 $\varepsilon=\pm10^{-4},\pm5\times10^{-5}$ 处比较了瞬时分支占据的全过程。将 $|\varepsilon|$ 减半，除以 $\varepsilon^2$ 后的最大残差随之约减半，符合概率首项的 $O(\varepsilon^3)$ 余项。[核验记录](../data/fixed_E_ratio_mechanism.json) · [原始轨迹](../data/fixed_E_ratio_mechanism.npz) · [计算方法](../../read/code/analyze_fixed_E_ratio.py)

<a id="response-curve"></a>

## E. 固定输入的累计响应与容差

第二段内 $K(t)=k_1Z+D_{1,0}^\dagger A(s)D_{1,0}$，$A(s)$ 为 B 节的一阶积分 $A_1(s)$。令 $U_0(t)=\mathcal D(t;1)$，把参考态的进动吸收到坐标轴里。写 $K(t)=\boldsymbol k(t)\cdot\boldsymbol\sigma$，其中 $\boldsymbol\sigma=(X,Y,Z)$。全程的失配哈密顿量都能写成 $\varepsilon h(t)Z$。因此 $K$ 的三个实系数组成一条从原点出发的曲线，

$$
d\boldsymbol k=\boldsymbol n(t)\,d\ell,\qquad
\boldsymbol n(t)\cdot\boldsymbol\sigma=U_0^\dagger(t)Z U_0(t),\qquad
d\ell=h(t)dt/\hbar .
$$

本协议 $h\ge0$，所以 $d\ell$ 正是弧长。第一段 $d\ell=dk_1$ 且 $\boldsymbol n=\hat{\boldsymbol z}$，曲线沿 $+Z$ 走直线。第二段 $d\ell=\cos s\,ds/(2\delta_0)$，切线随参考进动转向。第三段 $d\ell=0$，曲线停在第二段终点。原点到曲线上当前点的矢量给出截至此刻的累计一阶旋转，微小旋转的合成在这一阶可用矢量加法表示。这个构造与 Zeng 等的误差空间曲线方法相同，这里弧长含有比值失配的门控包络。[Zeng 等，Phys. Rev. A 99, 052321](https://doi.org/10.1103/PhysRevA.99.052321)

对固定纯输入，设其 Bloch 方向为 $\boldsymbol m$。在校准标架中，其方向变化为 $2\varepsilon\,\boldsymbol k\times\boldsymbol m+O(\varepsilon^2)$。沿校准后的正交态读出时，概率首项就是横向投影长度的平方乘以 $\varepsilon^2$。例如从整段起点制备 $|+Z\rangle$，有

$$
P_\perp(t)=\varepsilon^2|w(s)|^2+O(\varepsilon^3),\qquad
w(s)=\langle -Z|A(s)|+Z\rangle
$$

（上式取第二段）。第一段只给这一输入加相位。将 $A$ 变回整次操作的输入坐标，横向复坐标乘 $e^{-2i\phi_{1,0}}$，只改变图的朝向。图中选取第二段入口的横轴，端点 $w(L)=15\pi/128+i\sqrt{15}/8$。左图切线朝外或朝内分别对应右图概率系数增长或回落。

![固定输入态的横向累计响应与概率系数](../figures/fixed_input_moving_frame.png)

对一圈标定和任意 $r_0>0$，按校准角计的进度约为 $0.829$ 时，图中概率系数达到约 $0.3933$，到末端降至 $0.3699$。这是小失配下固定输入的结果。曲线由上面的 $A(s)$ 积分求得，直接传播两次符号相反的微小失配并取中心差分，也恢复同一横向响应。

**左图的轨迹能回到原点吗？** 横向响应完全相消要求 $w(s)=0$。仅看图中纵坐标就能判定。将校准传播 $D_{2,0}$ 代入 $A(s)$ 的积分，取 $Y$ 分量，得到

$$
\begin{aligned}
\frac{d}{ds}\operatorname{Im}w(s)
  &=\frac{\sqrt{15}}{2}\cos s\,\sin^3s\,(5-6\sin^2s),\\
\operatorname{Im}w(s)
  &=\frac{\sqrt{15}}{8}\sin^4s\,(5-4\sin^2s).
\end{aligned}
$$

第二式用了 $w(0)=0$。在 $0<s\le\pi/2$ 内，$\sin s>0$ 且 $5-4\sin^2s\ge1$。因此在左图所用的坐标里，轨迹离开原点后始终位于上半平面。末段的回弯抵消了先前积累的一部分横向偏转，终点仍有一阶残余。第三段对实际态和参考态施加相同旋转，这一残余保留到三段结束。

**原波形的容差。** 在一圈校准、固定 $|+Z\rangle$ 输入下，令 $\varepsilon=r/r_0-1$。原协议第二段末端的正交输出概率满足

$$
\sqrt{P_{\perp,Z}}\le |w(L)|\,|\varepsilon|+\frac{15}{8}\varepsilon^2,\qquad
|w(L)|=\sqrt{(15\pi/128)^2+15/64}.
$$

对相对传播的积分方程迭代两次，在二重积分内保留精确幺正传播，余项范数至多为 $x^2/2$，其中 $x=|\varepsilon|\int_0^L\|H_I\|ds=\sqrt{15}|\varepsilon|/2$。将余项投影到正交态即得此界。举例说，若 $|\varepsilon|\le0.05$，则 $P_{\perp,Z}<0.124\%$。这也是三段结束时该输入的界。若关心途中瞬时进动轴，则由椭圆曲率的单调性，全程最大轴偏角恰为 $\max\{|\arctan(\delta_0/p^2)-\arctan\delta_0|,|\arctan(\delta_0p)-\arctan\delta_0|\}$。在同一比值范围内不超过 $1.49^\circ$。

在 $p=0.73,1,1.31$ 处，分别积分原 $s$ 方程和正文的椭圆 $\beta$ 方程，按各次运行的实际场方向比较 16 个时刻的传播矩阵，最大元差低于 $1.5\times10^{-12}$。在 $p=1$ 处用原方程取步长 $10^{-5}$ 的中心差分，相对传播 $S(L)$ 的导数与 $-iA_1(L)$ 的最大元差低于 $8\times10^{-11}$。这些对照均在二维低能模型内进行。
