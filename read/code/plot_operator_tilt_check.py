"""Axis motion on SU(2)/U(1) and a direct elliptical-drive comparison at one turn."""

from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation

from plot_transverse_drift import ALONG, ACROSS, INK, PAULI, configure_style, propagate
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

OUTPUT = Path(__file__).resolve().parents[2] / "dynamic/figures/operator_tilt_check.png"
H = 4.
END = np.pi / 2
N0 = np.array([1., 0., np.sqrt(15)]) / H
Y = np.array([0., 1., 0.])
L = np.cross(Y, N0)
TANGENTS = np.stack((L, Y))
CHI = np.sqrt(15) / 4


def operator_path(p, progress):
    # The relative propagator W turns the operator axis about the perturbation
    # in the calibrated interaction frame, per unit calibration angle s.
    def rhs(s, axis):
        z_in_f = np.array([0., -np.sin(s), np.cos(s)])
        z_in_cal = Rotation.from_rotvec(-H * s * N0).apply(z_in_f)
        return (p - 1) * np.sqrt(15) * np.cos(s) * np.cross(z_in_cal, axis)

    sol = solve_ivp(rhs, (0., END), N0, t_eval=progress, method="DOP853",
                    rtol=1.e-12, atol=2.e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    axes = sol.y.T
    np.testing.assert_allclose(np.linalg.norm(axes, axis=1), 1., atol=2e-13, rtol=0)
    return axes


def direct_axis_path(calibration, p, progress):
    """Extract the same operator direction from a laboratory-frame SU(2) solve."""
    w = calibration.conj().swapaxes(-1, -2) @ propagate(H, p, progress)
    n0_operator = np.einsum("k,kij->ij", N0, PAULI)
    rotated = w @ n0_operator @ w.conj().swapaxes(-1, -2)
    return np.einsum("kij,tji->tk", PAULI, rotated).real / 2


def log_coordinates(axes):
    # Spherical log at n0; radius equals the great-circle angle in degrees.
    xy = axes @ TANGENTS.T
    sine = np.linalg.norm(xy, axis=-1)
    angle = np.arctan2(sine, axes @ N0)
    return np.degrees(xy / np.sinc(angle[..., None] / np.pi))


def main():
    configure_style()
    progress = np.linspace(0., END, 401)
    calibration = propagate(H, 1., progress)
    percent = np.arange(1, 11)
    fig = plt.figure(figsize=(15.8, 6.2))
    grid = fig.add_gridspec(1, 3, width_ratios=[.91, 1.19, 1.08],
                            left=.052, right=.976, bottom=.17, top=.78, wspace=.30)
    drive = fig.add_subplot(grid[0])
    a = fig.add_subplot(grid[1])
    right = grid[2].subgridspec(2, 1, height_ratios=[2.45, 1], hspace=.30)
    b = fig.add_subplot(right[0])
    residual = fig.add_subplot(right[1], sharex=b)
    fig.text(.052, .92, "第二段算符轴偏转与单圈校准的二阶响应",
             color=INK, fontsize=18, weight="bold")
    fig.text(.052, .84, "单圈校准，同一条波形  ·  红色为比值升高，蓝色为比值降低  ·  每侧 1% 至 10%，步长 1%",
             color=INK, fontsize=11.5)
    drive.set(aspect="equal", xlabel=r"$Z$ 驱动分量   $p\cos s$",
              ylabel=r"$Y$ 驱动分量   $\sin s$", xlim=(-.03, 1.14), ylim=(-.04, 1.08))
    drive.set_title("原始哈密顿量的驱动弧", loc="left", fontsize=13)
    drive.plot(np.cos(progress), np.sin(progress), "--", lw=1.5, color=INK, zorder=4,
               label=r"校准圆弧  $p=1$")
    drive.legend(loc="lower left", frameon=False, fontsize=9)
    worst = 0.
    a.set(aspect="equal", xlabel=r"沿 $\boldsymbol{L}=\hat{\boldsymbol{y}}\times\boldsymbol{n}_0$ 的偏移（度）",
          ylabel=r"沿 $\hat{\boldsymbol{y}}$ 的偏移（度）", xlim=(-7.7, 6.6), ylim=(-5.1, 5.45))
    a.set_title("同一算符轴的段内轨迹", loc="left", fontsize=13)
    a.axhline(0, color="#a9b9bd", lw=.8)
    a.axvline(0, color="#a9b9bd", lw=.8)
    b.set(xlim=(0., 10.45), ylim=(0., 6.65), yticks=[0, 2, 4, 6],
          ylabel=r"段末轴偏角 $\Theta_\perp$（度）")
    b.tick_params(labelbottom=False)
    residual.set(xlabel=r"漂移幅度 $|p-1|$（%）", xticks=[0, 2, 4, 6, 8, 10],
                 ylabel="角差（度）", ylim=(-.001, .0205), yticks=[0, .01, .02])
    residual.set_title("二阶预测减直接积分", loc="left", fontsize=10, pad=3)
    b.set_title("同一漂移幅度下的段末偏角", loc="left", fontsize=13)
    first_order, = b.plot([0, 10], np.degrees(CHI * np.array([0., .1])),
                          color=INK, ls="--", lw=1.6, label="一阶")

    for sign, color, label in ((1, ACROSS, "比值升高"), (-1, ALONG, "比值降低")):
        direct_angles = []
        relative_angles = []
        for magnitude in percent:
            p = 1 + sign*magnitude / 100
            path = operator_path(p, progress)
            direct = direct_axis_path(calibration, p, progress)
            discrepancy = np.linalg.norm(path - direct, axis=1).max()
            np.testing.assert_allclose(path, direct, atol=5e-13, rtol=0)
            worst = max(worst, discrepancy)
            xy = log_coordinates(path)
            direct_xy = log_coordinates(direct)
            direct_angles.append(np.linalg.norm(direct_xy[-1]))
            relative_angles.append(np.linalg.norm(xy[-1]))
            alpha = .4 + .06 * magnitude
            drive.plot(p*np.cos(progress), np.sin(progress), color=color, lw=1., alpha=alpha)
            a.plot(*xy.T, color=color, lw=1.35, alpha=alpha)
            # Show matched progress samples; all grid points are used in the check.
            a.plot(*direct_xy[100::100].T, ls="none", marker="o", mfc="white",
                   mec=color, mew=.8, ms=3.6, alpha=alpha)
            if magnitude == percent[-1]:
                a.annotate("", xy[162], xytext=xy[149],
                           arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.5})
                a.annotate(f"{sign*magnitude:+d}%", xy[-1], xytext=(0, 9),
                           textcoords="offset points", ha="center", color=color, fontsize=10)
        b.plot(percent, relative_angles, color=color, lw=1.6)
        b.plot(percent, direct_angles, ls="none", marker="o", color=color,
               mfc="white", ms=6)
        epsilon = sign * percent / 100
        second_order = np.degrees(CHI * np.abs(epsilon) * (1 - 5*epsilon/4))
        b.plot(percent, second_order, ls="none", marker="x", ms=4, color=color)
        difference = second_order - direct_angles
        residual.plot(percent, difference, color=color, lw=1.5, marker=".", ms=4)
        print(f"{label} 10%: second order {second_order[-1]:.6f}°, "
              f"direct {direct_angles[-1]:.6f}°, difference {difference[-1]:+.6f}°")
    a.plot(0, 0, "o", color=INK, ms=4, zorder=5)
    b.legend(handles=[
        Line2D([], [], color=INK, lw=1.5, label="相对传播"),
        Line2D([], [], marker="o", mfc="white", color=INK, ls="none", label="直接积分"),
        first_order,
        Line2D([], [], color=INK, marker="x", ls="none", label="二阶"),
    ], loc="upper left", ncol=2, frameon=False, fontsize=9, handlelength=1.7, columnspacing=.8)
    fig.text(.052, .044, "中图空心点来自椭圆驱动直接积分，各轨迹标出 4 个相同进度点。",
             color=INK, fontsize=10)
    fig.text(.976, .044, f"20 × 401 个比较点，单位轴向量最大差 {worst:.2e}", ha="right",
             color=INK, fontsize=10)
    print(f"Max Euclidean axis-vector difference over {len(percent)*2} × {len(progress)} samples: {worst:.4g}")
    for ax in (drive, a, b, residual):
        ax.grid(color="#dde5e8", lw=.65, zorder=-1)
        ax.set_axisbelow(True)
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(labelsize=10)
    fig.savefig(OUTPUT, dpi=185, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
