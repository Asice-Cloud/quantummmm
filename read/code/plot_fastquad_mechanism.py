"""Plot analytic fast-QUAD precession and interference in the low-energy model.

No ODE simulation or fit is used.  The example respects beta_f = pi/2:
delta = 1/sqrt(15), sin(theta) = 1/4, Phi_f = 2*pi.
All three panels describe the same initial state |+Z> in the instantaneous
energy frame chi.  Population transfer here is internal, not auxiliary leakage.
"""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_fastquad_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import numpy as np

from plot_parallel_transport_frame import configure_style


OUT = Path(__file__).resolve().parents[2] / "dynamic" / "figures"
INK = "#19334A"
MUTED = "#66788A"
BLUE = "#2374BC"
TEAL = "#009B89"
PURPLE = "#8B5CBB"
GOLD = "#C08A18"
ORANGE = "#DC6846"
GRID = "#CBD7DF"


def bloch(phi, sine, cosine):
    return np.stack(
        (sine * cosine * (1 - np.cos(phi)),
         -sine * np.sin(phi),
         cosine**2 + sine**2 * np.cos(phi)),
        axis=-1,
    )


def arrow(ax, start, end, color, width=2, scale=14):
    ax.add_patch(FancyArrowPatch(
        start, end, arrowstyle="-|>", mutation_scale=scale,
        color=color, linewidth=width, shrinkA=0, shrinkB=0,
    ))


def main():
    configure_style()
    OUT.mkdir(parents=True, exist_ok=True)
    sine = 0.25
    cosine = np.sqrt(1 - sine**2)
    delta = sine / cosine
    phi = np.linspace(0, 2 * np.pi, 801)
    points = bloch(phi, sine, cosine)
    axis = np.array([sine, 0, cosine])
    population = sine**2 * np.sin(phi / 2)**2

    # Check the plotted closed expressions and the actual path endpoint.
    np.testing.assert_allclose(np.linalg.norm(points, axis=1), 1, atol=1e-14)
    np.testing.assert_allclose(points @ axis, cosine, atol=1e-14)
    np.testing.assert_allclose((1 - points[:, 2]) / 2, population, atol=1e-14)
    np.testing.assert_allclose(sine * phi[-1], np.pi / 2, atol=1e-14)
    assert np.isclose(delta, 1 / np.sqrt(15))

    fig = plt.figure(figsize=(18, 9), facecolor="white")
    fig.text(.045, .95, "第二段动力学：进动与相位干涉是同一个过程",
             fontsize=24, weight="bold", va="top")
    fig.text(.045, .885,
             r"瞬时能量本征标架 $\chi$，初态 $|+Z\rangle$；"
             r"约束 $\delta=\hbar\dot\beta/(2\epsilon)=\mathrm{const}$",
             fontsize=14, color=MUTED)
    fig.text(.045, .84,
             r"示例 $\delta_0=1/\sqrt{15}$  $\Longrightarrow$  "
             r"$\sin\vartheta=1/4$，$\beta:0\to\pi/2$，$\Phi:0\to2\pi$",
             fontsize=14)

    # A: a Bloch sphere and a magnified view of the small precession circle.
    fig.text(.045, .775, "① 进动：绕一根固定轴转动", fontsize=16, weight="bold")
    ax = fig.add_axes([.025, .275, .32, .475], projection="3d")
    az = np.linspace(0, 2 * np.pi, 160)
    for z in (-.75, -.5, 0, .5, .75):
        radius = np.sqrt(1 - z*z)
        ax.plot(radius*np.cos(az), radius*np.sin(az), np.full_like(az, z),
                color=GRID, lw=.6, alpha=.6)
    polar = np.linspace(0, 2 * np.pi, 160)
    for angle in np.linspace(0, np.pi, 7, endpoint=False):
        ax.plot(np.sin(polar)*np.cos(angle), np.sin(polar)*np.sin(angle),
                np.cos(polar), color=GRID, lw=.6, alpha=.6)
    ax.plot(*points.T, color=BLUE, lw=3.1, zorder=10)
    ax.quiver(0, 0, 0, *(1.16 * axis), color=GOLD, linewidth=2.4,
              arrow_length_ratio=.12)
    for phase, color in ((0, TEAL), (np.pi, ORANGE)):
        m = bloch(phase, sine, cosine)
        ax.quiver(0, 0, 0, *m, color=color, linewidth=1.7,
                  arrow_length_ratio=.09)
        ax.scatter(*m, color=color, s=38, depthshade=False, zorder=20)
    ax.text(*(1.23 * axis), r"$\boldsymbol{n}_0$", color=GOLD, fontsize=15)
    ax.text(-.1, 0, 1.12, r"$Z$", fontsize=13)
    ax.plot([0, 0], [0, 0], [-1, 1], color=MUTED, lw=.75, ls="--")
    ax.text(.02, .02, -.14, "O", color=MUTED, fontsize=10)
    ax.set(xlim=(-1.03, 1.03), ylim=(-1.03, 1.03), zlim=(-1.03, 1.25))
    ax.set_box_aspect((1, 1, 1.08))
    ax.view_init(elev=23, azim=-71)
    ax.set_axis_off()

    # True XY projection of the trajectory, at larger scale, with direction.
    zoom = fig.add_axes([.225, .555, .112, .153])
    zoom.plot(points[:, 0], points[:, 1], color=BLUE, lw=2)
    zoom.scatter([0, 2*sine*cosine], [0, 0], color=[TEAL, ORANGE], s=24, zorder=5)
    mid = 180
    arrow(zoom, points[mid, :2], points[mid+45, :2], BLUE, 1.2, 10)
    zoom.text(0, .055, r"$0,\,2\pi$", ha="center", fontsize=10)
    zoom.text(2*sine*cosine, .055, r"$\pi$", ha="center", fontsize=10)
    zoom.set(xlim=(-.1, .59), ylim=(-.32, .32))
    zoom.set_aspect("equal")
    zoom.set_xticks([])
    zoom.set_yticks([])
    for spine in zoom.spines.values():
        spine.set_color(GRID)
    zoom.set_title(r"圆轨迹的 $xy$ 投影（放大）", fontsize=9, pad=5)
    fig.text(.055, .27,
             r"$\boldsymbol{n}_0=(\sin\vartheta,0,\cos\vartheta)$", fontsize=17)
    fig.text(.055, .225,
             r"守恒：$\boldsymbol{n}_0\!\cdot\!\boldsymbol{m}=\cos\vartheta$",
             fontsize=14)

    # B: complex amplitudes contributing to the same |-Z> output.
    fig.text(.365, .775, "② 干涉：两条分支相干合成", fontsize=16, weight="bold")
    amp = fig.add_axes([.36, .255, .285, .46])
    amp.set(xlim=(0, 1), ylim=(0, 1))
    amp.axis("off")
    amp.text(.02, .96, "固定轴两支的权重不变，相位相反", fontsize=12, color=MUTED)
    amp.text(.02, .825,
             r"$V=e^{-i\Phi/2}\Pi_++e^{i\Phi/2}\Pi_-$", fontsize=19)
    amp.text(.02, .705, r"投到 $|-Z\rangle$ 后，两项为：", fontsize=12)
    amp.text(.02, .595,
             r"$a_- = \frac{\sin\vartheta}{2}"
             r"\left(e^{-i\Phi/2}-e^{i\Phi/2}\right)$", fontsize=20)
    cols = [.37, .63, .89]
    phases = [0, np.pi, 2*np.pi]
    for x, label in zip(cols, (r"$\Phi=0$", r"$\Phi=\pi$", r"$\Phi=2\pi$")):
        amp.text(x, .465, label, ha="center", fontsize=13)
    amp.text(.02, .35, r"$e^{-i\Phi/2}$", color=TEAL, fontsize=15, va="center")
    amp.text(.02, .21, r"$-e^{i\Phi/2}$", color=PURPLE, fontsize=15, va="center")
    for x, phase in zip(cols, phases):
        for y, val, color in ((.35, np.exp(-1j*phase/2), TEAL),
                              (.21, -np.exp(1j*phase/2), PURPLE)):
            direction = np.array([val.real*.075, val.imag*.095])
            start = np.array([x, y]) - direction/2
            arrow(amp, start, start+direction, color, 2, 15)
    amp.plot([.02, .99], [.12, .12], color=GRID, lw=1)
    amp.text(.02, .025, "相加", fontsize=12, va="center")
    for x, label in zip(cols, (r"$0$", r"$-2i$", r"$0$")):
        amp.text(x, .025, label, ha="center", va="center", fontsize=18)
    fig.text(.369, .225, "相消 → 相长 → 相消", fontsize=14)

    # C: the same analytic trajectory, seen through instantaneous populations.
    fig.text(.69, .775, "③ 占据：同一相位产生往返", fontsize=16, weight="bold")
    pop = fig.add_axes([.72, .36, .245, .315])
    pop.plot(phi, 100*population, color=BLUE, lw=3)
    pop.fill_between(phi, 0, 100*population, color=BLUE, alpha=.07)
    pop.scatter([0, np.pi, 2*np.pi], [0, 6.25, 0],
                color=[TEAL, ORANGE, TEAL], s=50, zorder=5)
    pop.annotate("两项相长", (np.pi, 6.25), xytext=(0, 14),
                 textcoords="offset points", ha="center", fontsize=11, color=ORANGE)
    pop.set(xlim=(-.12, 2*np.pi+.12), ylim=(-.3, 7.6))
    pop.set_xticks([0, np.pi, 2*np.pi], [r"$0$", r"$\pi$", r"$2\pi$"])
    pop.set_yticks([0, 3.125, 6.25], ["0", "3.125", "6.25"])
    pop.set_xlabel(r"累计相对相位 $\Phi$（不是物理时间）", fontsize=11, labelpad=9)
    pop.set_ylabel(r"瞬时负能量态占据 $p_-^{\mathrm{inst}}$ (%)", fontsize=11)
    pop.grid(axis="y", color=GRID, alpha=.55, lw=.8)
    pop.spines[["top", "right"]].set_visible(False)
    pop.spines[["left", "bottom"]].set_color(GRID)
    pop.tick_params(color=GRID, labelsize=11)
    fig.text(.715, .27,
             r"$p_-^{\mathrm{inst}}=|a_-|^2"
             r"=\sin^2\vartheta\,\sin^2(\Phi/2)$", fontsize=18)
    fig.text(.715, .225, "两个低能态之间的转移，不是辅助高能激发", fontsize=11)

    # Frame distinction: a closed Bloch orbit is not the full physical gate.
    fig.add_artist(Line2D([.045, .965], [.18, .18],
                         transform=fig.transFigure, color=GRID, lw=1))
    fig.text(.045, .125,
             r"转完一圈：$\chi(T_2)=-\chi(0)$；但 $c=F\chi$，"
             r"$D_2(T_2)=-e^{i\pi X/4}$，原低能基底中的 Bloch 方向为 $+Y$。",
             fontsize=14)
    fig.text(.045, .065,
             "本图：满足常 δ 约束的解析示例；不是原余弦脉冲的复现。"
             "Bloch 球表示量子态，不表示 Majorana 的空间位置。",
             fontsize=11, color=MUTED)
    for extension in ("png", "pdf", "svg"):
        target = OUT / f"fastquad_mechanism.{extension}"
        fig.savefig(target, dpi=190, facecolor="white")
        print(target)
    plt.close(fig)


if __name__ == "__main__":
    main()
