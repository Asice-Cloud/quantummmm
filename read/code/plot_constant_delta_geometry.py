"""Geometric view of the exact projected propagator at delta_n; no ODE fit."""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_constant_delta_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_parallel_transport_frame import configure_style


OUT = Path(__file__).resolve().parents[2] / "dynamic" / "figures"
BLUE, ORANGE, GREEN, GRAY = "#2374BC", "#D26341", "#008F81", "#B9C7D1"


def sphere(ax):
    a = np.linspace(0, 2 * np.pi, 180)
    for z in (-0.5, 0, 0.5):
        r = np.sqrt(1 - z * z)
        ax.plot(r * np.cos(a), r * np.sin(a), np.full_like(a, z),
                color=GRAY, lw=0.6, alpha=0.7)
    for az in np.linspace(0, np.pi, 6, endpoint=False):
        ax.plot(np.sin(a) * np.cos(az), np.sin(a) * np.sin(az), np.cos(a),
                color=GRAY, lw=0.6, alpha=0.7)
    for j, label in enumerate(("X", "Y", "Z")):
        e = np.eye(3)[j]
        ax.plot(*np.array([-e, 1.1 * e]).T, color=GRAY, lw=0.8)
        ax.text(*(1.18 * e), label, fontsize=11)
    ax.set(xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), zlim=(-1.1, 1.2))
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=23, azim=40)
    ax.set_axis_off()


def direction(ax, point, tangent, color):
    tangent = tangent / np.linalg.norm(tangent) * 0.14
    ax.quiver(*point, *tangent, color=color, linewidth=1.8,
              arrow_length_ratio=0.55)


def main():
    configure_style()
    n = 1
    beta = np.linspace(0, np.pi / 2, 801)
    phase = 4 * n * beta
    sine = 1 / (4 * n)
    cosine = np.sqrt(1 - sine**2)
    axis = np.array([sine, 0, cosine])
    moving = np.column_stack((sine * cosine * (1 - np.cos(phase)),
                              -sine * np.sin(phase),
                              cosine**2 + sine**2 * np.cos(phase)))
    # Active Rx(-beta): the co-moving state expressed in the Q basis.
    original = np.column_stack((moving[:, 0],
                                np.cos(beta) * moving[:, 1] + np.sin(beta) * moving[:, 2],
                                -np.sin(beta) * moving[:, 1] + np.cos(beta) * moving[:, 2]))
    energy_axis = np.column_stack((np.zeros_like(beta), np.sin(beta), np.cos(beta)))

    # Check the SU(2)-to-SO(3) sign and factor of two used in the plot.
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]], complex)
    Z = np.diag([1, -1]).astype(complex)
    identity = np.eye(2)
    N = sine * X + cosine * Z
    F = np.cos(beta / 2)[:, None, None] * identity + 1j * np.sin(beta / 2)[:, None, None] * X
    D = F @ (np.cos(phase / 2)[:, None, None] * identity
             - 1j * np.sin(phase / 2)[:, None, None] * N)
    psi = D[:, :, 0]
    spinor_bloch = np.column_stack([
        np.einsum("bi,ij,bj->b", psi.conj(), pauli, psi).real for pauli in (X, Y, Z)
    ])
    np.testing.assert_allclose(original, spinor_bloch, atol=2e-14)
    np.testing.assert_allclose(moving @ axis, cosine, atol=2e-14)
    np.testing.assert_allclose(D[-1], (-1)**n * F[-1], atol=2e-14)
    np.testing.assert_allclose(original[-1], [0, 1, 0], atol=2e-14)

    fig = plt.figure(figsize=(15, 6.4), facecolor="white")
    fig.text(0.04, 0.95, "常 δ 约束：固定轴进动 = 两支相对相位积累", fontsize=21, weight="bold")
    fig.text(0.04, 0.89,
             r"示例 $n=1$，$\delta_1=1/\sqrt{15}$，初态 $|+Z\rangle$；横向参数为路径角 $\beta$，不是物理时间",
             fontsize=12, color="#536A7C")

    a = fig.add_axes([0.005, 0.20, 0.335, 0.61], projection="3d")
    b = fig.add_axes([0.335, 0.20, 0.335, 0.61], projection="3d")
    for ax in (a, b):
        sphere(ax)
    a.set_title("① 活动标架 χ：绕固定轴走一圈", fontsize=13, pad=0)
    a.plot(*moving.T, color=BLUE, lw=3)
    a.quiver(0, 0, 0, *(1.12 * axis), color=ORANGE,
             linewidth=2, arrow_length_ratio=0.12)
    a.text(*(1.23 * axis), r"$\mathbf{n}_1$", color=ORANGE, fontsize=13)
    a.scatter(*moving[0], color=GREEN, s=36, depthshade=False)
    a.text(-0.20, -0.15, 1.13, "起点 = 终点", color=GREEN, fontsize=11)
    direction(a, moving[250], moving[251] - moving[249], BLUE)

    b.set_title("② 连续低能基底 c：标架也在旋转", fontsize=13, pad=0)
    b.plot(*energy_axis.T, color=ORANGE, lw=2, ls="--", label="能量轴方向")
    b.plot(*original.T, color=BLUE, lw=3, label="量子态方向")
    b.scatter(*original[0], color=GREEN, s=36, depthshade=False)
    b.scatter(*original[-1], color=ORANGE, s=36, depthshade=False)
    b.text(-0.16, -0.12, 1.12, "起点 +Z", color=GREEN, fontsize=11)
    b.text(-0.08, 1.05, -0.13, "终点 +Y", color=ORANGE, fontsize=11)
    direction(b, original[480], original[481] - original[479], BLUE)
    b.legend(loc="lower center", bbox_to_anchor=(0.52, -0.07), fontsize=10,
             frameon=False, ncol=2)

    c = fig.add_axes([0.735, 0.34, 0.235, 0.39])
    c.set_title("③ 固定轴两支：等量反向积相位", fontsize=13, pad=15)
    c.plot(beta, -phase / (2 * np.pi), color=BLUE, lw=2.7,
           label=r"$+\mathbf{n}_1$ 分支：$-2\beta$")
    c.plot(beta, phase / (2 * np.pi), color=ORANGE, lw=2.7,
           label=r"$-\mathbf{n}_1$ 分支：$+2\beta$")
    c.axhline(0, color=GRAY, lw=0.7)
    c.set_xticks([0, np.pi / 4, np.pi / 2], ["0", r"$\pi/4$", r"$\pi/2$"])
    c.set_yticks([-1, 0, 1])
    c.set(xlim=(0, np.pi / 2), ylim=(-1.15, 1.15),
          xlabel=r"路径角 $\beta$", ylabel=r"连续累计相位 / $\pi$")
    c.spines[["top", "right"]].set_visible(False)
    c.grid(alpha=0.15)
    c.legend(loc="lower center", bbox_to_anchor=(0.5, -0.47), fontsize=10, frameon=False)

    fig.text(0.045, 0.10,
             r"第二段终点：$u=1\ \Rightarrow\ h_Z=0,\ h_Y=E_1>0\ \Rightarrow\ \beta(T_2)=\pi/2$",
             fontsize=13)
    fig.text(0.045, 0.04,
             r"$F_f=e^{i\pi X/4}$ 将 $+Z$ 转到 $+Y$：$F_f|+Z\rangle=|+Y\rangle$。左图回到 $+Z$，换回原坐标后中图到达 $+Y$。",
             fontsize=12, color="#536A7C")
    OUT.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        target = OUT / f"constant_delta_geometry.{suffix}"
        fig.savefig(target, dpi=180, facecolor="white")
        print(target)
    plt.close(fig)
    print("SU(2)/Bloch frame signs and endpoints agree.")


if __name__ == "__main__":
    main()
