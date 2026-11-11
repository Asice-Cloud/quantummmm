"""Join all three analytic low-energy propagators in the continuous Q frame.

Example: E1 = eta > 0, initial |+X>, phi1_f = -pi/8,
delta = 1/sqrt(3), Phi_f = pi, alpha3_f = pi/4.
Time is measured in hbar/E1. Only scalar phase/time quadratures are evaluated;
there is no ODE simulation, fit, or auxiliary-mode leakage calculation.
"""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_fastquad_cycle_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.special import ellipk, ellipe

from plot_parallel_transport_frame import configure_style


OUT = Path(__file__).resolve().parents[2] / "dynamic" / "figures"
INK = "#19334A"
MUTED = "#66788A"
GRID = "#CBD7DF"
COLORS = ("#2374BC", "#009B89", "#DC6846")
I2 = np.eye(2, dtype=complex)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def spin_rotation(angle, axis):
    """SU(2) matrix exp(-i angle axis.sigma / 2), possibly batched."""
    angle = np.asarray(angle)
    generator = np.einsum("a,aij->ij", axis, PAULI)
    return (np.cos(angle / 2)[..., None, None] * I2
            - 1j * np.sin(angle / 2)[..., None, None] * generator)


def bloch(spinors):
    return np.real(np.einsum("...i,aij,...j->...a", spinors.conj(), PAULI, spinors))


def make_trajectory():
    # Exact dimensionless endpoint phases fix the first and third durations.
    j, k = ellipe(.5) / np.pi, ellipk(.5) / np.pi
    T1, T3 = np.pi / (8 * (k - j)), np.pi / 4
    sine, cosine = .5, np.sqrt(3) / 2
    delta = 1 / np.sqrt(3)
    axis = np.array([sine, 0, cosine])
    s = np.linspace(0, 1, 2401)
    a = (1 - np.cos(np.pi * s)) / 2
    b = 1 - a
    q = np.hypot(a, b)
    signed_split = (a*a - b) / q
    phi1 = T1 * cumulative_simpson(signed_split, x=s, initial=0)
    varphi = 2 * phi1[-1]
    r1 = np.column_stack((np.cos(2*phi1), np.sin(2*phi1), np.zeros_like(s)))

    # Keep the physical linked path, changing its time parametrization only.
    u = s.copy()
    q2 = np.hypot(u, 1-u)
    epsilon = np.hypot(1-u, u/q2)
    beta = np.arctan2(u/q2, 1-u)
    beta_u = ((1-u)**2 / q2**3 + u/q2) / epsilon**2
    local_t2 = cumulative_simpson(beta_u / epsilon, x=u, initial=0) / (2*delta)
    T2 = local_t2[-1]
    Phi = beta / sine
    A, B = np.cos(varphi), np.sin(varphi)
    m = np.column_stack((
        A*(sine**2 + cosine**2*np.cos(Phi)) - cosine*B*np.sin(Phi),
        B*np.cos(Phi) + cosine*A*np.sin(Phi),
        sine*cosine*A*(1-np.cos(Phi)) + sine*B*np.sin(Phi),
    ))
    # Undo the internal energy frame: r = R_x(-beta) m.
    r2 = np.column_stack((m[:, 0],
                          np.cos(beta)*m[:, 1] + np.sin(beta)*m[:, 2],
                          -np.sin(beta)*m[:, 1] + np.cos(beta)*m[:, 2]))
    zeta = 2*T3*s
    r3 = np.column_stack((
        r2[-1, 0]*np.cos(zeta) + r2[-1, 2]*np.sin(zeta),
        np.full_like(s, r2[-1, 1]),
        -r2[-1, 0]*np.sin(zeta) + r2[-1, 2]*np.cos(zeta),
    ))

    # Independently evaluate the displayed spinor product to check rotation
    # signs, multiplication order, and continuity of the common coordinates.
    initial = np.ones(2, dtype=complex) / np.sqrt(2)
    d1 = spin_rotation(2*phi1, [0, 0, 1])
    d2 = spin_rotation(-beta, [1, 0, 0]) @ spin_rotation(Phi, axis)
    d3 = spin_rotation(zeta, [0, 1, 0])
    U = (d1, d2 @ d1[-1], d3 @ d2[-1] @ d1[-1])
    paths = (r1, r2, r3)
    errors = []
    for matrix, points in zip(U, paths):
        error = np.max(np.abs(bloch(matrix @ initial) - points))
        errors.append(float(error))
        np.testing.assert_allclose(bloch(matrix @ initial), points, atol=2e-13)
        np.testing.assert_allclose(np.linalg.norm(points, axis=1), 1, atol=2e-13)
    np.testing.assert_allclose(r1[-1], r2[0], atol=1e-13)
    np.testing.assert_allclose(r2[-1], r3[0], atol=1e-13)
    np.testing.assert_allclose(phi1[-1], -np.pi/8, atol=2e-11)
    np.testing.assert_allclose(m @ axis, sine*np.cos(varphi), atol=1e-13)
    exact_ends = np.array([
        [1/np.sqrt(2), -1/np.sqrt(2), 0],
        [-1/(2*np.sqrt(2)), np.sqrt(3)/(2*np.sqrt(2)), -1/np.sqrt(2)],
        [-1/np.sqrt(2), np.sqrt(3)/(2*np.sqrt(2)), 1/(2*np.sqrt(2))],
    ])
    np.testing.assert_allclose([p[-1] for p in paths], exact_ends, atol=2e-11)
    print(f"Scaled durations E1*T_j/hbar: {T1:.9f}, {T2:.9f}, {T3:.9f}")
    print(f"Spinor/Bloch agreement: maximum error {max(errors):.3g}")
    print("Unit norms, interface continuity, endpoint phases and vectors: passed")
    return {
        "paths": paths, "times": (T1*s, T1+local_t2, T1+T2+T3*s),
        "phases": (2*phi1, Phi, zeta), "turn": np.argmin(phi1),
        "edges": np.array([0, T1, T1+T2, T1+T2+T3]),
    }


def plot_sphere(ax, data):
    angles = np.linspace(0, 2*np.pi, 180)
    for z in (-.75, -.5, 0, .5, .75):
        rho = np.sqrt(1-z*z)
        ax.plot(rho*np.cos(angles), rho*np.sin(angles), np.full_like(angles, z),
                color=GRID, lw=.65, alpha=.7)
    for longitude in np.linspace(0, np.pi, 8, endpoint=False):
        ax.plot(np.cos(longitude)*np.sin(angles),
                np.sin(longitude)*np.sin(angles), np.cos(angles),
                color=GRID, lw=.65, alpha=.7)
    for direction, label in zip(np.eye(3), (r"$X$", r"$Y$", r"$Z$")):
        ax.plot(*np.array([-1.1*direction, 1.12*direction]).T,
                color=MUTED, lw=.8, alpha=.75)
        ax.text(*(1.22*direction), label, fontsize=15)
    for points, color in zip(data["paths"], COLORS):
        ax.plot(*points.T, color=color, lw=3.2)
        index = int(.76*len(points))
        tangent = points[index+1]-points[index-1]
        tangent *= .13 / np.linalg.norm(tangent)
        ax.quiver(*points[index], *tangent, color=color, linewidth=2.1,
                  arrow_length_ratio=.55)
    positions = [data["paths"][0][0]] + [p[-1] for p in data["paths"]]
    for index, point in enumerate(positions):
        color = INK if index == 0 else COLORS[index-1]
        ax.scatter(*point, color=color, s=43, depthshade=False, zorder=10)
        label_point = 1.15*point
        if index == 0:
            label_point = label_point + [0, 0, .23]
        ax.text(*label_point, str(index), color=color, fontsize=14, weight="bold")
    turning = data["paths"][0][data["turn"]]
    ax.scatter(*turning, marker="D", color=COLORS[0], s=30, depthshade=False)
    ax.text(*(1.15*turning), "转向", fontsize=11, color=COLORS[0])
    ax.set(xlim=(-1.25, 1.25), ylim=(-1.25, 1.25), zlim=(-1.25, 1.25))
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=25, azim=35)
    ax.set_axis_off()


def timeline_style(ax, data):
    edges = data["edges"]
    for index, color in enumerate(COLORS):
        ax.axvspan(edges[index], edges[index+1], color=color, alpha=.055, zorder=0)
        if index:
            ax.axvline(edges[index], color=GRID, lw=1)
    ax.set_xlim(0, edges[-1])
    ax.set_xticks(edges, [r"$0$", r"$T_1$", r"$T_1+T_2$", r"$T$"])
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GRID)
    ax.tick_params(color=GRID)
    ax.grid(axis="y", color=GRID, lw=.6, alpha=.6)


def main():
    configure_style()
    OUT.mkdir(parents=True, exist_ok=True)
    data = make_trajectory()
    fig = plt.figure(figsize=(18, 10), facecolor="white")
    fig.text(.045, .955, "三段连续动力学：相位怎样进入后续的态混合",
             fontsize=24, weight="bold", va="top")
    fig.text(.045, .885,
             r"初态 $|+X\rangle=(|+Z\rangle+|-Z\rangle)/\sqrt{2}$；"
             r"$E_1=\eta>0$，$\phi_{1f}=-\pi/8$，"
             r"$\delta_0=1/\sqrt{3}$，$\Phi_f=\pi$，$\alpha_{3f}=\pi/4$",
             fontsize=14)

    fig.text(.045, .81, "同一个连续参考标架中的轨迹", fontsize=17, weight="bold")
    sphere = fig.add_axes([.015, .255, .45, .55], projection="3d")
    plot_sphere(sphere, data)
    fig.legend([Line2D([0], [0], color=c, lw=3) for c in COLORS],
               ["第一段", "第二段", "第三段"],
               loc="center", bbox_to_anchor=(.235, .265), frameon=False, ncol=3)
    fig.text(.055, .22, r"$\boldsymbol{r}=c^\dagger(X,Y,Z)c$；数字标出起点和各段终点。",
             fontsize=12)
    fig.text(.055, .18, r"同一套矩阵坐标；多体参考基底 $\mathcal{Q}(t)$ 仍随控制移动。",
             fontsize=11, color=MUTED)

    fig.text(.51, .81, "三个配对关联怎样连续变化", fontsize=17, weight="bold")
    component_ax = fig.add_axes([.54, .535, .42, .235])
    timeline_style(component_ax, data)
    styles = ("-", "--", ":")
    for times, path, color in zip(data["times"], data["paths"], COLORS):
        for axis, style in enumerate(styles):
            component_ax.plot(times, path[:, axis], style, color=color, lw=2.2)
    component_ax.set_ylim(-1.08, 1.08)
    component_ax.set_yticks([-1, 0, 1])
    component_ax.set_ylabel("关联期望值", fontsize=12)
    fig.legend([Line2D([0], [0], ls=style, color=INK, lw=2) for style in styles],
               [r"$r_x$", r"$r_y$", r"$r_z$"], frameon=False, ncol=3,
               loc="center", bbox_to_anchor=(.86, .815), fontsize=11)
    component_ax.text(.01, 1.03, "曲线在两个衔接点连续；颜色表示阶段", fontsize=10,
                      color=MUTED, transform=component_ax.transAxes)

    fig.text(.51, .455, "各段相对相位：沿不同轴累计", fontsize=17, weight="bold")
    phase_ax = fig.add_axes([.54, .22, .42, .19])
    timeline_style(phase_ax, data)
    for times, phase, color in zip(data["times"], data["phases"], COLORS):
        phase_ax.plot(times, phase/np.pi, color=color, lw=2.6)
    phase_ax.set_ylim(-.84, 1.25)
    phase_ax.set_yticks([-.5, 0, .5, 1])
    phase_ax.set_ylabel(r"局部相位 / $\pi$", fontsize=12)
    phase_ax.set_xlabel(r"物理时间（横轴按 $E_1t/\hbar$ 比例绘制）", fontsize=11)
    edges = data["edges"]
    labels = (r"$2\phi_1$: $Z$ 轴", r"$\Phi$: $N$ 轴", r"$2\alpha_3$: $Y$ 轴")
    for k, (label, color) in enumerate(zip(labels, COLORS)):
        phase_ax.text((edges[k]+edges[k+1])/2, 1.08, label, color=color,
                      ha="center", fontsize=12)
    index = data["turn"]
    phase_ax.scatter(data["times"][0][index], data["phases"][0][index]/np.pi,
                     marker="D", s=25, color=COLORS[0], zorder=5)

    fig.add_artist(Line2D([.045, .96], [.14, .14],
                         transform=fig.transFigure, color=GRID, lw=1))
    fig.text(.045, .095,
             "第一段：相位先减后增 → 第二段：先前相位参与两支干涉 → 第三段：固定 "
             r"$r_y$，继续转动 $r_x,r_z$。", fontsize=14)
    fig.text(.045, .045,
             "下图各段相位从本段起点计数，不代表态发生跳变，三个角不能直接相加。"
             "全图为受约束低能模型的解析轨迹，尚未施加闭环几何返回 B。",
             fontsize=11, color=MUTED)
    for extension in ("png", "pdf", "svg"):
        output = OUT / f"fastquad_cycle.{extension}"
        fig.savefig(output, dpi=180, facecolor="white")
        print(output)
    plt.close(fig)


if __name__ == "__main__":
    main()
