"""The three calibrated rotations, using the energy frame only for stage II."""
import numpy as np
from matplotlib import pyplot as plt
from scipy.interpolate import PchipInterpolator
from scipy.spatial.transform import Rotation

from plot_calibrated_bloch_spheres import AXES, N0, INK, MUTED, camera, sphere, stages
from scan_calibrated_ratio_dynamics import configure_style, pulse, save

BLUE, ORANGE, GREEN = "#23658c", "#bd542b", "#087668"


def circle_axes(ax, vertical, orientation):
    t = np.linspace(0, 2*np.pi, 361)
    ax.plot(np.cos(t), np.sin(t), color="#d1dbe0", lw=1.4)
    ax.plot([-1.08, 1.08], [0, 0], color="#d1dbe0", lw=1)
    ax.plot([0, 0], [-1.08, 1.08], color="#d1dbe0", lw=1)
    ax.text(1.07, .07, "+X", fontsize=10, ha="center")
    ax.text(.06, 1.025, vertical, fontsize=10)
    ax.text(0, .2, orientation, color=MUTED, fontsize=10, ha="center")
    ax.set(xlim=(-1.24, 1.24), ylim=(-1.16, 1.16), aspect="equal")
    ax.axis("off")


def directed_arc(ax, angles, color, arrow_angle, width=2.8):
    coords = np.column_stack((np.cos(angles), np.sin(angles)))
    ax.plot(*coords.T, color=color, lw=width, solid_capstyle="round")
    tip = arrow_angle + np.sign(angles[-1]-angles[0])*.15
    ax.annotate("", xy=(np.cos(tip), np.sin(tip)), xytext=(np.cos(arrow_angle), np.sin(arrow_angle)),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.5,
                                mutation_scale=18, shrinkA=0, shrinkB=0))


def mark(ax, coords, marker, color):
    ax.plot(*coords, marker=marker, ms=7, mec=color, mew=1.6,
            mfc="white" if marker == "o" else color, zorder=8)


def main():
    configure_style()
    u, clock, phase = pulse(1)
    x = clock/clock[-1]
    turn_u = 2/(1+np.sqrt(5))
    turn_x = float(PchipInterpolator(u, x)(turn_u))
    k = np.argmin(np.abs(u-turn_u))
    a = 2*phase
    beta = np.arctan2(u, (1-u)*np.hypot(1-u, u))
    c = a[-1]+2*clock
    entry = np.array([np.cos(a[-1]), np.sin(a[-1]), 0])
    moving = Rotation.from_rotvec(4*beta[:, None]*N0).apply(entry)
    # Check all three plotted trajectories against the common-frame formulas.
    paths = stages(1, x, u, clock, phase)
    np.testing.assert_allclose(paths[0, :, :2], np.array([np.cos(a), np.sin(a)]).T, atol=2e-12)
    np.testing.assert_allclose(Rotation.from_rotvec(-beta[:, None]*AXES[0]).apply(moving),
                               paths[1], atol=2e-12)
    np.testing.assert_allclose(paths[2], np.array([np.cos(c), np.zeros_like(c), -np.sin(c)]).T,
                               atol=2e-12)
    np.testing.assert_allclose(paths[:-1, -1], paths[1:, 0], atol=2e-12)
    np.testing.assert_allclose(moving @ N0, entry @ N0, atol=2e-12)

    fig = plt.figure(figsize=(12.4, 7.7))
    grid = fig.add_gridspec(2, 3, left=.077, right=.982, bottom=.135, top=.808,
                            height_ratios=[1.62, 1], hspace=.37, wspace=.30)
    fig.text(.065,.95,"固定轴校准下，一次三段演化", color=INK, fontsize=22, weight="bold")
    fig.text(.065,.90,r"$E_1=\eta_0=0.01C$，$r_0=1$，$\delta_0=1/\sqrt{15}$"
             r"　｜　$|+X\rangle$ 入射，各段末态连续传入下一段", fontsize=12, color=MUTED)
    top = [fig.add_subplot(grid[0, j]) for j in range(3)]
    bottom = [fig.add_subplot(grid[1, j]) for j in range(3)]
    for ax, title in zip(top, ["I　绕 Z 先退后进", "II　绕倾斜的固定轴一圈", "III　绕 Y 匀速进动"]):
        ax.set_title(title, fontsize=15, color=INK, pad=10, weight="bold")

    circle_axes(top[0], "+Y", "沿 +Z 轴俯视")
    directed_arc(top[0], a[:k+1], BLUE, -1.4)
    directed_arc(top[0], a[k:], ORANGE, -3.22)
    mark(top[0], (1, 0), "o", BLUE)
    mark(top[0], (np.cos(a[k]), np.sin(a[k])), "s", ORANGE)
    mark(top[0], (np.cos(a[-1]), np.sin(a[-1])), "D", ORANGE)
    top[0].text(-.81,.52,"反向", fontsize=10, color=ORANGE)

    view = camera([.30, -1.55, 1.05])
    sphere(top[1], view)
    points = moving @ view.T
    for front in (False, True):
        xy = points[:, :2].copy()
        xy[(points[:, 2] >= 0) != front] = np.nan
        top[1].plot(*xy.T, color=BLUE, alpha=1 if front else .50,
                    ls="-" if front else "--", lw=2.9, zorder=4)
    i, j = np.searchsorted(beta, [.34, .39])
    top[1].annotate("", points[j, :2], points[i, :2],
                    arrowprops=dict(arrowstyle="-|>", mutation_scale=19, color=BLUE, lw=1.7))
    direction = (N0 @ view.T)[:2]
    top[1].annotate("", direction, (0, 0),
                    arrowprops=dict(arrowstyle="-|>", lw=2.0, color=ORANGE))
    top[1].annotate(r"$N_0$", direction, (8, 0), textcoords="offset points",
                    color=ORANGE, fontsize=15)
    mark(top[1], points[0, :2], "o", BLUE)
    top[1].annotate("起点＝终点", points[0, :2], (6, -15), textcoords="offset points",
                    color=BLUE, fontsize=9, zorder=10)

    circle_axes(top[2], "−Z", "沿 +Y 轴俯视")
    directed_arc(top[2], c, GREEN, .70)
    mark(top[2], (np.cos(c[0]), np.sin(c[0])), "o", GREEN)
    mark(top[2], (np.cos(c[-1]), np.sin(c[-1])), "D", GREEN)
    top[2].text(0, -.23, r"$F_f:\ +Z\mapsto+Y$", ha="center", fontsize=13, color=INK)

    end_one, end_three = np.degrees([a[-1], c[-1]])
    bottom[0].plot(x, np.degrees(a), color=BLUE, lw=2.7)
    bottom[0].plot(x[k:], np.degrees(a[k:]), color=ORANGE, lw=2.7)
    bottom[0].axvline(turn_x, color="#a5afb3", lw=1, ls=":")
    bottom[0].annotate(f"反向  {turn_x:.3f} T", (turn_x, np.degrees(a[k])), (-38, 18),
                       textcoords="offset points", fontsize=10, color=ORANGE)
    bottom[0].set(ylim=(-236,30), yticks=[-180,-90,0], title=r"有符号转角  $2\phi_1$")
    bottom[1].plot(x, np.degrees(4*beta), lw=2.6, color=BLUE)
    bottom[1].plot(x, np.degrees(beta), lw=2.3, ls="--", color=ORANGE)
    bottom[1].text(.10, .78, r"态绕 $N_0$ 转 $4\beta$", transform=bottom[1].transAxes,
                   color=BLUE, fontsize=11)
    bottom[1].text(.65, .07, r"标架转 $\beta$", transform=bottom[1].transAxes, color=ORANGE, fontsize=11)
    bottom[1].set(ylim=(-22,385), yticks=[0,90,180,270,360], title="能量标架中的进动与标架转角")
    bottom[2].plot(x, np.degrees(c), color=GREEN, lw=2.7)
    bottom[2].axhline(0, color="#a5afb3", lw=.8)
    bottom[2].set(ylim=(-195,275), yticks=[-180,-90,0,90,180], title=r"接续相位  $2\phi_1(T)+2E_1\tau/\hbar$")
    for ax, value, color, label, offset in (
        (bottom[0], end_one, ORANGE, f"{end_one:.0f}°", (-35,4)),
        (bottom[2], end_three, GREEN, rf"$2\Gamma={end_three:.0f}^\circ$", (-70,1))):
        ax.annotate(label,(1,value),offset,textcoords="offset points",color=color,fontsize=11)
    for ax in bottom:
        ax.set(xlim=(0,1), xticks=[0,.5,1], xlabel=r"段内时间 $\tau/T$")
        ax.tick_params(axis="both",labelsize=10)
        ax.grid(axis="y", lw=.6, color="#d5dfe4")
        ax.spines[["top","right"]].set_visible(False)
        ax.title.set_fontsize(12)
    bottom[0].set_ylabel("角度（°）")
    fig.text(.077,.03,"○ 段首　 ◆ 段末　 ■ 反向点　　 左、右图为平行输运标架中的轨道平面，中图为随能量轴转动的标架。",
             fontsize=11, color=MUTED)
    save(fig, "fixed_axis_three_stage_geometry")


if __name__ == "__main__":
    main()
