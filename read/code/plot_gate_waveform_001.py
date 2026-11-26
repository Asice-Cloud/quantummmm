"""One concrete second-stage pulse: E1/C=eta/C=.01, delta=1/sqrt(15).

Compute the inverse clock by quadrature, export pulse samples, and check the
interpolated pulse in the projected two-state Hamiltonian. No full-model
leakage or experimental bandwidth claim is made.
"""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_precession_schematic_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_simpson, quad, solve_ivp
from scipy.interpolate import PchipInterpolator

from plot_parallel_transport_frame import configure_style


ROOT = Path(__file__).resolve().parents[2]
ETA = ENERGY = .01  # C=1 and hbar=1
DELTA = 1/np.sqrt(15)


def components(u):
    q = np.hypot(u, 1-u)
    hz, hy = ETA*(1-u), ENERGY*u/q
    eps = np.hypot(hz, hy)
    beta_u = ENERGY*ETA/eps**2*((1-u)**2/q**3+u/q)
    return hz, hy, eps, beta_u


def clock_rate(u):
    _, _, eps, beta_u = components(u)
    return beta_u/(2*DELTA*eps)


def main():
    configure_style()
    fig_dir, data_dir = ROOT/"dynamic/figures", ROOT/"dynamic/data"
    fig_dir.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)
    grid = np.linspace(0, 1, 16001)
    clock = cumulative_simpson(clock_rate(grid), x=grid, initial=0)
    total, _ = quad(clock_rate, 0, 1, epsabs=1e-10, epsrel=1e-12)
    np.testing.assert_allclose(clock[-1], total, atol=1e-9, rtol=0)
    inverse = PchipInterpolator(clock, grid)
    t = np.linspace(0, total, 2001)
    u = inverse(t)
    u[0], u[-1] = 0, 1
    # Check the pulse reconstructed from exactly the exported sample grid.
    pulse = PchipInterpolator(t, u)
    dense_t = np.linspace(0, total, 12001)
    dense_u = pulse(dense_t)
    _, _, eps, beta_u = components(dense_u)
    delta_measured = beta_u*pulse.derivative()(dense_t)/(2*eps)
    relative_delta_error = float(np.max(abs(delta_measured/DELTA-1)))
    assert np.all(pulse.derivative()(dense_t) > 0)
    assert relative_delta_error < 1e-4

    identity = np.eye(2, dtype=complex)
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]], complex)
    z = np.diag([1, -1])

    def rhs(time, flat):
        hz, hy, _, _ = components(float(pulse(time)))
        return (-1j*(hz*z+hy*y)@flat.reshape(2, 2)).ravel()

    solution = solve_ivp(rhs, (0, total), identity.ravel(),
                         method="DOP853", rtol=2e-11, atol=2e-13)
    assert solution.success, solution.message
    target = -(identity+1j*x)/np.sqrt(2)
    endpoint_error = float(np.linalg.norm(solution.y[:, -1].reshape(2, 2)-target, 2))
    assert endpoint_error < 1e-8

    hz, hy, eps, _ = components(u)
    beta = np.arctan2(hy, hz)
    table = np.column_stack((t, t/total, u, np.zeros_like(t),
                              ETA*(1-u), 1-u, u, np.full_like(t, ENERGY), beta))
    csv_path = data_dir/"gate_waveform_001.csv"
    np.savetxt(csv_path, table, delimiter=",", fmt="%.15g", comments="",
               header="t_C_over_hbar,t_over_T2,u,d_over_C,t1_over_C,t2_over_C,t3_over_C,E1_over_C,beta_rad")

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.5))
    fig.subplots_adjust(left=.08, right=.97, bottom=.20, top=.74, wspace=.30)
    fig.text(.055, .925, "一条具体的常 δ 门控波形", fontsize=21, weight="bold")
    fig.text(.055, .835,
             fr"$E_1/C=\eta/C=0.01$，$\delta_0=1/\sqrt{{15}}$；第二段时长 $T_2C/\hbar={total:.2f}$",
             fontsize=12)
    a, b = axes
    a.plot(t, 1-u, color="#2374BC", lw=2.6, label=r"$|t_2|/C=1-u$")
    a.plot(t, u, color="#D26341", lw=2.6, label=r"$|t_3|/C=u$")
    a.set(title="强门控：一降一升，沿原路径联动", ylabel="耦合幅度 / C", ylim=(-.04, 1.1))
    a.legend(loc="upper center", fontsize=10, frameon=False)
    b.plot(t, ETA*(1-u), color="#008F81", lw=2.6, label=r"$|t_1|/C=0.01(1-u)$")
    b.plot(t, np.full_like(t, ENERGY), color="#607487", lw=1.9, ls="--", label=r"$E_1/C=0.01$（固定）")
    b.set(title="弱门控随动，杂化能保持不变", ylabel="能量 / C", ylim=(-.0004, .011))
    b.set_yticks([0, .005, .01])
    b.legend(loc="lower left", fontsize=10, frameon=False)
    for ax in axes:
        ax.set(xlim=(0, total), xlabel=r"时间 $tC/\hbar$")
        ax.set_xticks([0, 100, 200, 300, total], ["0", "100", "200", "300", "344.71"])
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=.18)
        ax.tick_params(labelsize=10)
    fig.text(.08, .07, r"$d=0$；路径进度 $u(t)$ 由常 δ 条件确定。本例在低能模型内使第二段进动一圈：$D_2(T_2)=-F_f$。",
             fontsize=11, color="#607487")
    for suffix in ("png", "pdf"):
        fig.savefig(fig_dir/f"gate_waveform_001.{suffix}", dpi=180, facecolor="white")
    plt.close(fig)

    sample_rows = []
    for s in np.linspace(0, 1, 9):
        value = float(pulse(s*total))
        sample_rows.append(f"| {s:.3f} | {s*total:.3f} | {value:.6f} | {ETA*(1-value):.6f} | {1-value:.6f} | {value:.6f} |")
    note = r"""# 具体波形示例：E₁ = η = 0.01

这次只构造第二段，取强耦合尺度 $C=1$、$\hbar=1$，即能量单位为 $C$、时间单位为 $\hbar/C$。用户给定的 $t_1=0.01$ 按此前的联动模型解释为其最大幅度 $\eta=0.01$：$E_1$ 始终固定，$t_1(t)$ 随门控下降。

取一圈进动对应的 $\delta_0=1/\sqrt{15}$。具体控制为

$$
d=0,\qquad |t_2(t)|=1-u(t),\qquad
|t_3(t)|=u(t),\qquad |t_1(t)|=0.01[1-u(t)].
$$

**波形的完整定义。** 先定义单调时钟，再取其反函数 $u(t)$：

$$
t(u)=\frac{\sqrt{15}}{0.02}\int_0^u
\frac{1-v-v^2+2v^3}
{(1-4v+8v^2-6v^3+2v^4)^{3/2}}\,dv.
$$

该式是将 $E_1=\eta=0.01$ 代入 $dt/du=\hbar\beta_u/(2\delta_0\epsilon)$ 后的具体表达；其导数在 $0\le u\le1$ 上为正，所以反函数唯一。它给出

$$
T_2=t(1)=__DURATION__\,\hbar/C.
$$

![强弱门控的具体波形](../figures/gate_waveform_001.png)

可直接使用的采样如下，耦合列均以 $C$ 为单位：

| $t/T_2$ | $tC/\hbar$ | $u(t)$ | $|t_1|/C$ | $|t_2|/C$ | $|t_3|/C$ |
|---|---|---|---|---|---|
__ROWS__

[完整 2001 点 CSV](../data/gate_waveform_001.csv) · [矢量图 PDF](../figures/gate_waveform_001.pdf) · [生成代码](../../read/code/plot_gate_waveform_001.py)

**这次核验到哪里。** 对导出采样使用保形三次插值，重建出的 $\delta(t)$ 相对目标值的最大偏差为 __DELTA_ERROR__。将这条插值波形直接代入原二维方程 $i\dot D_2=h_2(t)D_2$，末端与 $-F_f$ 的矩阵谱范数差为 __ENDPOINT_ERROR__。因此，这是一条已具体算出并在低能模型内核验的第二段波形。

本例的常 δ 波形在两端具有非零速度。段间连接和完整模型的辅助泄漏需按实际三段协议评估。
"""
    # Escape table-cell bars so the Markdown table has the intended columns.
    note = note.replace("$|t_1|/C$", "$\\lvert t_1\\rvert/C$")
    note = note.replace("$|t_2|/C$", "$\\lvert t_2\\rvert/C$")
    note = note.replace("$|t_3|/C$", "$\\lvert t_3\\rvert/C$")
    note = note.replace("__DURATION__", f"{total:.8f}")
    note = note.replace("__ROWS__", "\n".join(sample_rows))
    note = note.replace("__DELTA_ERROR__", f"{relative_delta_error:.2e}")
    note = note.replace("__ENDPOINT_ERROR__", f"{endpoint_error:.2e}")
    note_path = ROOT / "dynamic/theory/gate_waveform_001.md"
    note_path.parent.mkdir(parents=True, exist_ok=True)
    note_path.write_text(note, encoding="utf-8")
    print(f"T2 = {total:.12f}; delta = {DELTA:.12f}")
    print(f"Max relative delta deviation (exported pulse): {relative_delta_error:.3e}")
    print(f"Projected endpoint matrix error: {endpoint_error:.3e}")
    print("\n".join(sample_rows))
    print(fig_dir/"gate_waveform_001.png")
    print(csv_path)


if __name__ == "__main__":
    main()
