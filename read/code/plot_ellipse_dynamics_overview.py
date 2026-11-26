"""One frozen pulse: elliptical drive, energy-frame orbit, and three-stage SU(2)."""

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp

from analyze_fixed_E_ratio import axes
from plot_calibrated_bloch_spheres import N0
from scan_calibrated_ratio_dynamics import DELTA, configure_style, pulse, save
from validate_endpoint_protocol import I2, SIGMA, X, Y, Z, rotation
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


CASES = [(0.80, "#216ba4", "-"), (1., "#323e49", "--"), (1.25, "#c45226", "-")]
INK, MUTED, GRID = "#23384c", "#546977", "#d9e1e7"
S = np.linspace(0, np.pi/2, 801)


def stage_two(p):
    def rhs(s, matrix):
        generator = (p*np.cos(s)*Z + np.sin(s)*Y)/(2*DELTA)
        return (-1j*generator @ matrix.reshape(2, 2)).ravel()

    sol = solve_ivp(rhs, (0., S[-1]), I2.ravel(), dense_output=True,
                    method="DOP853", rtol=3e-13, atol=3e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.sol


def pulse_and_phases():
    # clock is E1*t/hbar; the same r0=1 clock serves all three cases.
    u, clock, phi0 = pulse(1.)
    q = np.hypot(1-u, u)
    tunnel_phase = cumulative_simpson(u*u/q, x=clock, initial=0.)
    return clock, np.arctan2(u, (1-u)*q), phi0, tunnel_phase


def three_stage_coefficients(p, solution, clock, angle, phi0, tunnel_phase):
    # The solver works in s. Sample the propagator at the actual pulse times.
    phi = phi0 + (p-1)*tunnel_phase
    first = rotation(Z, phi[:, None, None])
    second = solution(angle).T.reshape(-1, 2, 2) @ first[-1]
    third = rotation(Y, clock[:, None, None]) @ second[-1]
    np.testing.assert_allclose([second[0], third[0]], [first[-1], second[-1]], atol=2e-12)
    full = np.concatenate([first, second[1:], third[1:]])

    # For SU(2), the complex diagonal and the first column's other entry
    # contain all four real Pauli coefficients, including the spinor sign.
    a, b = full[:, 0, 0], full[:, 1, 0]
    vector = np.column_stack([-b.imag, b.real, -a.imag])
    reconstructed = a.real[:, None, None]*I2 - 1j*(vector @ SIGMA.reshape(3, 4)).reshape(-1, 2, 2)
    np.testing.assert_allclose(reconstructed, full, atol=2e-11, rtol=0.)
    np.testing.assert_allclose(a.real**2 + (vector**2).sum(axis=1), 1., atol=2e-11, rtol=0.)
    if p == 1.:
        analytic = rotation(X, -angle[:, None, None]/2) @ rotation(
            (Z+DELTA*X)/np.hypot(1, DELTA), angle[:, None, None]*np.hypot(1, DELTA)/(2*DELTA))
        np.testing.assert_allclose(second, analytic @ first[-1], atol=2e-11, rtol=0.)
        expected_end = -rotation(X, -np.pi/4) @ rotation(Z, phi[-1]+clock[-1])
        np.testing.assert_allclose(third[-1], expected_end, atol=2e-11, rtol=0.)
    return np.column_stack([a.real, vector])


def state_projection(solution, beta):
    # Express the positive-energy input in each run's instantaneous energy frame.
    d2 = solution(S).T.reshape(-1, 2, 2)
    state = (rotation(X, beta[:, None, None]/2) @ d2)[:, :, 0]
    m = np.einsum("bi,kij,bj->bk", state.conj(), SIGMA, state).real
    # Orthographic view along N0, with e1 = Y cross N0 and e2 = Y.
    # The selected paths stay on the visible hemisphere.
    assert np.all(m @ N0 > 0)
    xy = np.column_stack([m @ np.cross([0, 1, 0], N0), m[:, 1]])
    end_angle = np.degrees(np.arctan2(np.linalg.norm(m[-1, :2]), m[-1, 2]))
    return xy, end_angle


def style_axis(ax):
    ax.set_axisbelow(True)
    ax.grid(color=GRID, lw=.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#a8b7c0")
    ax.tick_params(labelsize=9.5, length=3, color="#80909b")


def main():
    configure_style()
    fig = plt.figure(figsize=(13.0, 8.15))
    fig.text(.065, .944, "一条校准波形上的椭圆驱动与三段动力学", fontsize=23, weight="bold")
    fig.text(.065, .897, r"$r_0=1$，$\delta_0=1/\sqrt{15}$，$E_1=\eta_0=0.01C$"
             r"　｜　固定波形和段长，只改变弱隧穿峰值　$p=\eta/\eta_0$", fontsize=12, color=MUTED)
    handles = [Line2D([], [], color=c, ls=ls, lw=2.5, label=fr"$p={p:.2f}$")
               for p, c, ls in CASES]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.055, .847),
               ncol=3, frameon=False, columnspacing=1.75)
    fig.text(.48, .847, r"菱形标记同一时刻 $s=45^\circ$　　方块标记第二段末端 $s=90^\circ$",
             va="center", color=MUTED, fontsize=10.5)

    top = fig.add_gridspec(1, 3, left=.072, right=.97, bottom=.492, top=.767, wspace=.36)
    field, tilt, orbit = [fig.add_subplot(cell) for cell in top]
    for ax in (field, tilt, orbit):
        style_axis(ax)
    field.set(aspect="equal", xlim=(-.05, 1.33), ylim=(-.045, 1.08),
              xticks=[0, .5, 1, 1.25], yticks=[0, .5, 1],
              xlabel=r"$Z$ 驱动分量   $p\cos s$", ylabel=r"$Y$ 驱动分量   $\sin s$")
    tilt.set(xlim=(-2, 92), ylim=(7, 24), xticks=[0, 30, 60, 90],
             yticks=[10, 15, 20], xlabel=r"校准角 $s$（°）", ylabel=r"进动轴与 $+Z$ 的夹角（°）")
    orbit.set(aspect="equal", xlim=(-.52, .49), ylim=(-.43, .49),
              xticks=[-.4, 0, .4], yticks=[-.4, 0, .4],
              xlabel=r"沿 $\hat{\mathbf{y}}\times\mathbf{n}_0$ 的分量", ylabel=r"沿 $Y$ 的分量")
    for ax, title in zip((field, tilt, orbit), ("第二段的驱动场", "能量标架中的进动轴", "沿校准轴俯视 Bloch 轨迹")):
        ax.set_title(title, fontsize=14, weight="bold", pad=12)
    orbit.plot(0, 0, "+", color=MUTED, ms=8)
    orbit.annotate(r"$\mathbf{n}_0$", (0, 0), (-4, 6), textcoords="offset points", color=MUTED)

    fig.text(.065, .373, "三段累积传播矩阵", fontsize=17, weight="bold")
    fig.text(.267, .373, r"$D(t)=w I-i(x X+y Y+z Z)$", fontsize=16)
    fig.text(.065, .335, r"平行输运标架　｜　竖线为各段交界，依次累乘 $D_1$、$D_2D_1$、$D_3D_2D_1$",
             color=MUTED, fontsize=10.5)
    bottom = fig.add_gridspec(1, 4, left=.071, right=.97, bottom=.116, top=.278, wspace=.26)
    parts = [fig.add_subplot(cell) for cell in bottom]
    for ax, label in zip(parts, ("$w$", "$x$", "$y$", "$z$")):
        style_axis(ax)
        ax.set(xlim=(-.04, 3.04), ylim=(-1.09, 1.09), xticks=[0, 1, 2, 3], yticks=[-1, 0, 1])
        ax.set_title(label, fontsize=16, pad=4)
        for boundary in (1, 2):
            ax.axvline(boundary, color="#92a0a9", lw=.9, ls=":")
    fig.text(.52, .055, r"自第一段起点经过的时间 $t/T$（每段时长均为 $T$）",
             ha="center", fontsize=11, color=MUTED)

    clock, angles, phi0, tunnel_phase = pulse_and_phases()
    progress = clock/clock[-1]
    times = np.r_[progress, 1+progress[1:], 2+progress[1:]]
    for p, color, ls in CASES:
        solution = stage_two(p)
        beta, theta, _, _ = axes(S, p)
        xy, end_angle = state_projection(solution, beta)
        curve = dict(color=color, ls=ls, lw=2.1, zorder=4 if p == 1. else 3)
        for ax, xx, yy in ((field, p*np.cos(S), np.sin(S)), (tilt, np.degrees(S), np.degrees(theta)),
                           (orbit, xy[:, 0], xy[:, 1])):
            ax.plot(xx, yy, **curve)
            mid = len(S)//2
            ax.plot(xx[mid], yy[mid], "D", ms=4.8, mfc="white", mec=color, zorder=6)
            ax.plot(xx[-1], yy[-1], "s", ms=5.8, color=color, zorder=5)
            if p == 1. and ax in (field, orbit):
                i, j = np.searchsorted(S, np.deg2rad([23, 26]))
                ax.annotate("", (xx[j], yy[j]), (xx[i], yy[i]), zorder=6,
                            arrowprops=dict(arrowstyle="-|>", color=color,
                                            mutation_scale=12, shrinkA=0, shrinkB=0))
        coefficients = three_stage_coefficients(p, solution, clock, angles, phi0, tunnel_phase)
        for ax, values in zip(parts, coefficients.T):
            ax.plot(times, values, **curve)
        print(f"p={p:.2f}: endpoint angle from +Z = {end_angle:.6f} deg")
    orbit.annotate(r"入口 $+Z$", xy=(-N0[0], 0), xytext=(-.48, -.115),
                   arrowprops=dict(arrowstyle="-", color=INK, lw=.7), color=INK, fontsize=10)
    save(fig, "ellipse_dynamics_overview")


if __name__ == "__main__":
    main()
