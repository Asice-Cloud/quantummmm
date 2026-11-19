# 当前推导的文献依据与符号对应

对应[完整推导](phase_control_derivation.md)：文献提供常 $\delta$ 的固定轴解，我们将它用于 PRB 111 的联动路径，并以有序级数证明完整传播一致。全部原始 PDF 见[论文库](../arts/README.md)。

## 1. 原模型

[PRB 111](../arts/prb111.pdf)与[原模型记录](../model.md)规定 Majorana 耦合及三段路径。当前研究保留路径和 $u_1=(\eta/C)u_2$ 联动，重新选择时间安排；没有把 $E_1$ 与弱耦合幅度假设为可在过程中任意独立调节。

## 2. Fehse 等：固定轴解和整圈返回

F. Fehse、M. David、M. Pioro-Ladrière、W. A. Coish，*Generalized fast quasiadiabatic population transfer for improved qubit readout, shuttling, and noise mitigation*，PRB **107**, 245303 (2023)。

[本地全文](../arts/2023_Fehse_generalized_fast_quasiadiabatic_transfer.pdf) · [期刊](https://doi.org/10.1103/PhysRevB.107.245303)。重点读 Fig. 2、式 (17)、(20) 与附录 A。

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

文献允许两态内部发生非绝热转移。它不保证我们原模型中的辅助激发很小；这一点由[辅助误差分析](../read/error_bounds.md)单独处理。

## 3. FAQUAD：通过时间安排实现常数条件

S. Martínez-Garaot 等，*Fast quasiadiabatic dynamics*，PRA **92**, 043406 (2015)。

[本地全文](../arts/2015_Martinez_Garaot_fast_quasiadiabatic_dynamics.pdf) · [期刊](https://doi.org/10.1103/PhysRevA.92.043406)。式 (1)–(3) 中

$$
c_{\rm F}=\hbar\left|\frac{\langle+|\partial_t-\rangle}{E_+-E_-}\right|
=\frac{\hbar|\dot\beta|}{4\epsilon}=\frac{|\delta|}{2}.
$$

本模型的多个门控都由同一个 $u(t)$ 决定，因而可以沿给定路径设计其速度。一般多能级 FAQUAD 的结论不应直接当作本模型完整四维传播的精确解。

## 4. 当前论证的归属

- 固定轴解及相位干涉机制来自上述两态控制思想。
- 本联动路径的速度函数、三段组合与终点等待公式由本模型代入得到。
- $J_m$ 的递推、收敛及全阶和证明两种矩阵表达一致。
- 原始器件的控制精度、辅助泄漏和误差大小需要对选定协议另行核验。

## 5. Lewis–Riesenfeld 不变量：同一波形约束的另一种推导

X. Chen、E. Torrontegui、J. G. Muga，*Lewis-Riesenfeld invariants and transitionless quantum driving*，PRA **83**, 062116 (2011)。

[期刊](https://doi.org/10.1103/PhysRevA.83.062116) · [作者预印本](https://arxiv.org/pdf/1102.3449)。预印本标题使用 *transitionless tracking algorithm*；重点读第 II.A 节的不变量方程及 LR 相位公式。

在本模型中选取 $J=F N_0F^\dagger$，其中 $N_0=(Z+\delta_0X)/\sqrt{1+\delta_0^2}$。不变量条件 $\dot J+(i/\hbar)[h_2,J]=0$ 恰好要求 $\dot\beta=2\delta_0\epsilon/\hbar$，于是给出与固定轴法相同的波形。LR 相位恢复 $D_2=F e^{-i\Theta N_0}$。具体代入、波形求解与积分分类见[固定轴波形](fixed_axis_waveform.md)。

一般不变量反向设计可以改变整个哈密顿量；此处保留既定联动路径，只反求其时间安排。能否实现其他不变量形状，还需检查可用控制是否足够。
