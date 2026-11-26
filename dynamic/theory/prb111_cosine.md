# PRB 111 余弦协议的动力学对照

<a id="prb111-cosine"></a>

## 1. 直接用三段公式计算一次交换

对 Fig. 1(d) 的每个扫描点，直接把余弦波形代入已有的三段传播公式。固定轴解提供可解的参照，实际计算使用该点的 $E_1>0$、弱耦合峰值 $\eta=\max_t|t_1(t)|>0$ 和每段时长 $\tau$。以下用 $s=t/\tau$ 表示每一段从零计起的相对时间，令 $u(s)=[1-\cos(\pi s)]/2$、$q=\sqrt{u^2+(1-u)^2}$、$r=\eta/E_1$、$\lambda=E_1\tau/\hbar$。[PRB 111 第 II 节与 Fig. 1(d)](../../arts/prb111.pdf)

1. 第一段绕 $Z$ 轴演化，$D_1=e^{-i\phi_1 Z}$，其中 $\displaystyle\phi_1=\lambda\int_0^1[r u(s)^2-(1-u(s))]/q(s)\,ds$。
2. 第二段由 $\displaystyle i\,\partial_s D_2(s)=\lambda\big[r(1-u)Z+(u/q)Y\big]D_2(s)$、$D_2(0)=I$ 确定。把同一个 $u(s)$ 代入有序级数，可求出任意时刻的完整矩阵。[通用级数递推](../theory/phase_control_derivation.md#series)
3. 第三段绕 $Y$ 轴演化，$D_3=e^{-i\phi_3Y}$，其中 $\phi_3=\lambda$。

按时间顺序相乘，一次交换在平行输运坐标中的动力学矩阵为

$$
\boxed{D(r,\lambda)=D_3D_2(1)D_1
=e^{-i\lambda Y}\,D_2(1;r,\lambda)\,e^{-i\phi_1(r,\lambda)Z}.}
$$

固定 $E_1,\tau$ 扫描 $\eta$ 时，第一段的相位和第二段的矩阵随 $r$ 变化，第三段对各扫描点施加同一旋转。下节的进动轴描述这个 $D_2(s)$ 在段内如何演化。

## 2. 第二段的进动轴怎样转动

在平行输运坐标中，能量轴从 $+Z$ 转向 $+Y$，与 $+Z$ 的夹角是 $\beta=\operatorname{atan2}(u,r(1-u)q)$。在跟随能量轴的标架 $F=e^{i\beta X/2}$ 中，有效哈密顿量是 $\widetilde h_2=\epsilon Z+\hbar\dot\beta X/2$。其中 $\epsilon=E_1\sqrt{P}/q$，$P=u^2+r^2(1-u)^2q^2$，点表示对实际时间 $t$ 求导。此标架中的单位进动轴为 $\mathbf n=(\sin\vartheta,0,\cos\vartheta)$。由 $\tan\vartheta=\hbar\dot\beta/(2\epsilon)$ 得

$$
\boxed{\displaystyle
\tan\vartheta(s)=\frac{\pi r\sin(\pi s)}{4\lambda}
\frac{(1-u)^2+u q^2}{P^{3/2}}.}
$$

对每个有限正 $r$，$\vartheta(0)=\vartheta(1)=0$，段内 $\vartheta>0$。轴从 $+Z$ 倾出后再返回。上式还给出两端的斜率

$$
\vartheta'(0)=\frac{\pi^2}{4\lambda r^2},\qquad
\vartheta'(1)=-\frac{\pi^2 r}{4\lambda},\qquad
\frac{|\vartheta'(1)|}{|\vartheta'(0)|}=r^3 ,
$$

其中撇号表示对 $s$ 求导。在瞬时进动轴基底中， $-\dot\vartheta Y/2$ 驱动两支交换振幅。改变 $r$，会改变转轴发生的时刻以及两支在此之前积累的相对相位。取 $\lambda=3$，$r=0.1,1,10$ 时最大倾角分别出现在第二段的 14%、41%、87% 处。对固定 $r$，延长 $\tau$ 使 $\tan\vartheta$ 按 $1/\lambda$ 缩小，其峰值对应的 $s$ 保持不变。[余弦脉冲下的两根轴](../figures/prb111_cosine_axes.png)

## 3. 从一次交换到 Fig. 1(d)

在固定起点基底中，提出共同能量相位后，一次交换的低能传播为 $U_{\rm cyc}=BD$，其中 $B=e^{i\pi X/4}$ 表示平行输运基底的几何返回。把同一协议连续执行两次，两次都用这组固定基底表示，便有 $U_{\rm 2swap}=(BD)^2$。由此矩阵映射到 Fig. 1(d) 指定的单粒子态，可得两次交换后的重叠模 $f$。记 $F_f=e^{i\pi X/4}$、$v=(F_f^\dagger D_2(1))_{12}$，则 $p=|v|^2$，且在 $v\ne0$ 处

$$
f=4p(1-p)\sin^2\chi,\qquad \chi=\arg v-\phi_3+\phi_1 .
$$

这里各段相位均取对应波形的数值。$v=0$ 时 $f=0$。下列两点来自余弦协议的二维低能计算，均取 $r=1$。

| $\lambda$ | 第二段 $p$ | 读出上限 $4p(1-p)$ | 干涉因子 $\sin^2\chi$ | 两次交换的 $f$ |
|---:|---:|---:|---:|---:|
| 3.447 | 0.1221 | 0.4289 | 0.0510 | 0.0219 |
| 9 | 0.00557 | 0.0222 | 0.8738 | 0.0194 |

两个点都较暗。第一点仍有明显的第二段转移，读出主要受相位相消压低。第二点的干涉因子接近 1，较小的第二段转移已经把读出上限压到 0.0222。

![相同段时长下，两种波形的两次交换读出](../figures/two_swap_waveform_comparison.png)

上图的两条线都是理论截面，只有蓝线在 $r=1$ 的第二段满足固定轴条件。早先的论文对照图左侧取自 Fig. 1(d)，右侧直接对**余弦波形**计算有序级数。主要条纹趋势相符，峰数和宽度仍有差异。[旧图与计算约定](../../read/analytic_continuation_report.md)
