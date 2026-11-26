"""Three consecutive logical rotations on two Bloch-sphere input directions."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from analyze_fixed_E_ratio import axes
from plot_calibrated_bloch_spheres import AXES, N0, camera, sphere
from plot_ellipse_dynamics_overview import CASES, INK, MUTED, pulse_and_phases, stage_two
from scan_calibrated_ratio_dynamics import PLUS_X, configure_style, save
from validate_endpoint_protocol import F, SIGMA, X, Y, Z, rotation


def bloch(matrix, entry):
    spinor = matrix @ entry
    return np.einsum("bi,kij,bj->bk", spinor.conj(), SIGMA, spinor).real


def paths(p, clock, s, phi0, tunnel_phase):
    first = rotation(Z, (phi0 + (p-1)*tunnel_phase)[:, None, None])
    middle = stage_two(p)(s).T.reshape(-1, 2, 2) @ first[-1]
    beta = axes(s, p)[0]
    energy_frame = rotation(X, beta[:, None, None]/2) @ middle
    third = rotation(Y, clock[:, None, None]) @ middle[-1]
    np.testing.assert_allclose(energy_frame[0], first[-1], atol=2e-12)
    np.testing.assert_allclose(F @ energy_frame[-1], third[0], atol=2e-12)
    rows = np.array([[bloch(d, entry) for d in (first, energy_frame, third)]
                     for entry in (PLUS_X, np.array([1., 0.]))])
    np.testing.assert_allclose(np.linalg.norm(rows, axis=-1), 1., atol=2e-11)
    np.testing.assert_allclose((rows[0]*rows[1]).sum(axis=-1), 0., atol=2e-11)
    if p == 1.:
        for orbit in rows[:, 1]:
            np.testing.assert_allclose(orbit @ N0, orbit[0] @ N0, atol=2e-11)
            np.testing.assert_allclose(orbit[0], orbit[-1], atol=2e-11)
    return rows


def draw_orbit(ax, path, view, p, color, ls):
    points = path @ view.T
    width = {0.8: 3.5, 1.: 1.9, 1.25: 2.4}[p]
    nominal = int(p == 1.)
    for front in (False, True):
        xy = points[:, :2].copy()
        xy[(points[:, 2] >= 0) != front] = np.nan
        ax.plot(*xy.T, color=color, ls=ls, lw=width, alpha=1. if front else .42,
                zorder=3 + 2*int(front) + nominal*.5, solid_capstyle="round")
    ax.plot(*points[0, :2], "o", ms=8, mfc="white", mec=color, mew=1.65, zorder=7)
    ax.plot(*points[-1, :2], "s", ms=5.5, mfc=color, mec="white", mew=.65, zorder=8)


def label_at(ax, point, view, label, offset, color=MUTED):
    ax.annotate(label, (point @ view.T)[:2], offset, textcoords="offset points",
                fontsize=9.5, va="center", color=color, zorder=9,
                arrowprops=dict(arrowstyle="-", lw=.8, color=color, shrinkB=4))


def drive_inset(fig):
    ax = fig.add_axes([.768, .837, .158, .117])
    s = np.linspace(0, np.pi/2, 121)
    for p, color, ls in CASES:
        ax.plot(p*np.cos(s), np.sin(s), color=color, ls=ls, lw=1.9)
    ax.set(aspect="equal", xlim=(-.04, 1.32), ylim=(-.04, 1.07),
           xticks=[], yticks=[])
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#acbbc3")
    ax.text(1.03, 0, "$Z$", transform=ax.transAxes, va="center")
    ax.text(-.08, 1., "$Y$", transform=ax.transAxes, ha="right")
    ax.set_title("第二段驱动场", fontsize=11, pad=1)


def main():
    configure_style()
    clock, s, phi0, tunnel_phase = [v[::8] for v in pulse_and_phases()]
    runs = {p: paths(p, clock, s, phi0, tunnel_phase) for p, _, _ in CASES}
    fig = plt.figure(figsize=(12.7, 8.4))
    fig.text(.055, .935, "同一条脉冲上，两个初态怎样走过三段？", fontsize=22, weight="bold")
    fig.text(.055, .885, r"$r_0=1$，$\delta_0=1/\sqrt{15}$　固定 $E_1$、波形和段长，"
             r"只改变弱隧穿峰值 $p=\eta/\eta_0$。", fontsize=11.5, color=MUTED)
    handles = [Line2D([], [], color=c, ls=ls, lw=2.4, label=fr"$p={p:.2f}$")
               for p, c, ls in CASES]
    handles += [Line2D([], [], ls="none", marker=m, mfc=fill, mec=INK, label=label)
                for m, fill, label in (("o", "white", "段首"), ("s", INK, "段末"))]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.045, .83),
               ncol=5, frameon=False, fontsize=10.5, columnspacing=1.2, handlelength=2.1)
    drive_inset(fig)

    grid = fig.add_gridspec(2, 3, left=.123, right=.976, top=.712, bottom=.092,
                            hspace=.13, wspace=.24)
    titles = ["第一段　绕 Z 折返", "第二段　校准轨迹闭合", "第三段　共同绕 Y 旋转"]
    frames = ["平行输运标架", "随实际能量轴转动的标架", "平行输运标架"]
    views = [camera((.7, 1.1, 1.05)), camera((-.5, 1., 1.65)), camera((.55, 1.6, .85))]
    for row, name in enumerate(("$|+X\\rangle$", "$|+Z\\rangle$")):
        for col, view in enumerate(views):
            ax = fig.add_subplot(grid[row, col])
            sphere(ax, view)
            if row == 0:
                box = grid[row, col].get_position(fig)
                center = (box.xmin+box.xmax)/2
                fig.text(center, .766, titles[col], ha="center", weight="bold", fontsize=15)
                fig.text(center, .735, frames[col], ha="center", color=MUTED, fontsize=10)
            if col == 0:
                center = grid[row, col].get_position(fig).y0 + grid[row, col].get_position(fig).height/2
                fig.text(.055, center+.025, "初态", color=MUTED, fontsize=12)
                fig.text(.052, center-.018, name, fontsize=20)
            for p, color, ls in CASES:
                draw_orbit(ax, runs[p][row, col], view, p, color, ls)
            if (row, col) == (0, 0):
                turning = runs[1.][row, col, phi0.argmin()]
                ax.plot(*(turning @ view.T)[:2], "D", ms=5, mfc="white", mec=INK, zorder=9)
                label_at(ax, turning, view, "校准反向点", (-67, 3))
            if col == 1:
                if row == 0:
                    tip = (N0 @ view.T)[:2]
                    ax.annotate("", tip, (0, 0), zorder=6,
                                arrowprops=dict(arrowstyle="-|>", lw=1.6, color=INK))
                    ax.annotate(r"$\mathbf{n}_0$", tip, (-19, 9), textcoords="offset points",
                                color=INK, fontsize=13)
                else:
                    # Crop the sphere without stretching the physical trajectories.
                    for axis_label in list(ax.texts):
                        axis_label.remove()
                    ax.set(xlim=(-.7, .30), ylim=(.08, 1.04))
                    ax.text(.035, .95, "北极附近放大", transform=ax.transAxes, va="top",
                            color=MUTED, fontsize=9,
                            bbox=dict(facecolor="white", edgecolor="none", alpha=.8, pad=2))
                    for (p, color, _), offset in zip(CASES, [(6, -9), (10, 5), (-30, 8)]):
                        end = runs[p][row, col, -1]
                        error = np.degrees(np.arctan2(np.linalg.norm(end[:2]), end[2]))
                        label_at(ax, end, view, f"{error:.1f}°", offset, color)
            if (row, col) == (1, 0):
                ax.plot(*(AXES[2] @ view.T)[:2], "o", ms=7, mec=INK, mfc="white", zorder=9)
                ax.plot(*(AXES[2] @ view.T)[:2], "s", ms=3, color=INK, zorder=10)
                label_at(ax, AXES[2], view, "三个比值都停在北极", (-54, -30))
            if (row, col) == (1, 2):
                label_at(ax, AXES[1], view, r"校准态停在 $+Y$", (-76, 31))
    # A common final rotation preserves the angle between runs, for either input.
    for p, _, _ in CASES:
        dot = (runs[1.][:, 2]*runs[p][:, 2]).sum(axis=-1)
        np.testing.assert_allclose(np.ptp(dot, axis=-1), 0., atol=2e-11)
    fig.text(.055, .044, r"同一颜色的段末态接入下一段。中列末端的 $+Z$ 在右列标架中是 $+Y$。"
             "浅色线位于球背。", fontsize=11, color=MUTED)
    save(fig, "ellipse_dynamics_bloch_3d")


if __name__ == "__main__":
    main()
