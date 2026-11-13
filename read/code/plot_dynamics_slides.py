"""Presentation versions of the report's existing static figures.

The model and data match plot_constant_delta_geometry.py and
plot_report_series_equivalence.py. Only layout, labels, and font sizes change.
"""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_precession_schematic_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import math

from plot_parallel_transport_frame import configure_style
from plot_constant_delta_geometry import sphere, direction
from plot_report_series_equivalence import exact_matrix, series_matrix


OUT = Path(__file__).resolve().parents[2] / "dynamic/slides/assets"
BLUE, ORANGE, GREEN, INK = "#2374BC", "#D26341", "#008F81", "#19334A"


def save(fig, name):
    for suffix in ("pdf", "png"):
        fig.savefig(OUT/f"{name}.{suffix}", dpi=180, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def bloch_frames(beta, phi):
    sine, cosine = .25, np.sqrt(15)/4
    axis = np.array([sine, 0, cosine])
    moving = np.column_stack((sine*cosine*(1-np.cos(phi)),
                               -sine*np.sin(phi), cosine**2+sine**2*np.cos(phi)))
    original = np.column_stack((moving[:, 0],
                                np.cos(beta)*moving[:, 1]+np.sin(beta)*moving[:, 2],
                                -np.sin(beta)*moving[:, 1]+np.cos(beta)*moving[:, 2]))
    energy_axis = np.column_stack((np.zeros_like(beta), np.sin(beta), np.cos(beta)))
    fig = plt.figure(figsize=(9.4, 4.5))
    a = fig.add_axes([0, .03, .5, .9], projection="3d")
    b = fig.add_axes([.5, .03, .5, .9], projection="3d")
    for ax in (a, b):
        sphere(ax)
        ax.set_box_aspect((1, 1, 1), zoom=1.08)
        for text in ax.texts:
            text.set_fontsize(15)
    a.set_title(r"活动标架 $\chi$：固定轴进动", fontsize=17, pad=4)
    a.plot(*moving.T, color=BLUE, lw=3.5)
    a.quiver(0, 0, 0, *(1.14*axis), color=ORANGE, linewidth=2.7, arrow_length_ratio=.12)
    a.text(*(1.25*axis), r"$\boldsymbol{n}_0$", color=ORANGE, fontsize=18)
    a.scatter(*moving[0], color=GREEN, s=40, depthshade=False)
    a.text2D(.42, .91, "起点 = 终点", transform=a.transAxes,
             color=GREEN, fontsize=14)
    direction(a, moving[1250], moving[1251]-moving[1249], BLUE)
    b.set_title(r"原低能坐标 $c=F\chi$：从 +Z 到 +Y", fontsize=17, pad=4)
    b.plot(*energy_axis.T, color=ORANGE, lw=2.5, ls="--")
    b.plot(*original.T, color=BLUE, lw=3.5)
    b.scatter(*original[0], color=GREEN, s=40, depthshade=False)
    b.scatter(*original[-1], color=ORANGE, s=40, depthshade=False)
    b.text2D(.44, .91, "起点 +Z", transform=b.transAxes,
             color=GREEN, fontsize=14)
    b.text2D(.79, .30, "终点 +Y", transform=b.transAxes,
             color=ORANGE, fontsize=14)
    b.text2D(.64, .19, r"$u=1,\ \beta=\pi/2$", transform=b.transAxes,
             color=ORANGE, fontsize=13)
    direction(b, original[2400], original[2401]-original[2399], BLUE)
    save(fig, "bloch_frames")


def phases(beta, phi):
    fig, ax = plt.subplots(figsize=(4.4, 3.1), constrained_layout=True)
    ax.plot(beta/(np.pi/2), -phi/(2*np.pi), color=BLUE, lw=2.6,
            label=r"$+\boldsymbol{n}_0$ 分支")
    ax.plot(beta/(np.pi/2), phi/(2*np.pi), color=ORANGE, lw=2.6,
            label=r"$-\boldsymbol{n}_0$ 分支")
    ax.set(xlabel=r"路径进度 $\beta/(\pi/2)$", ylabel=r"累计相位 / $\pi$",
           xlim=(0, 1), ylim=(-1.1, 1.1), xticks=[0, .5, 1], yticks=[-1, 0, 1])
    ax.tick_params(labelsize=13)
    ax.xaxis.label.set_size(14)
    ax.yaxis.label.set_size(14)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=.17)
    ax.legend(fontsize=11, loc="upper left", frameon=False)
    save(fig, "branch_phases")


def series_comparison(beta):
    delta = 1/np.sqrt(15)
    exact, frame = exact_matrix(beta, delta)
    orders = list(range(1, 18, 2))
    approximations = {order: series_matrix(beta, delta, order) for order in orders}
    errors = [float(np.max(np.linalg.norm(approximations[m]-exact, ord=2, axis=(1, 2))))
              for m in orders]
    bound = [np.exp(1/(2*delta))*(1/(2*delta))**(m+1)/math.factorial(m+1) for m in orders]

    fig, ax = plt.subplots(figsize=(6.3, 4.1), constrained_layout=True)
    ax.plot(beta/(np.pi/2), np.sin(2*beta)**2/16, color=INK, lw=3, label="固定轴闭式")
    for order, color in ((1, ORANGE), (3, "#BE931E"), (7, BLUE), (13, GREEN)):
        mixed = np.abs((frame.conj().transpose(0, 2, 1)@approximations[order])[:, 1, 0])**2
        ax.plot(beta/(np.pi/2), mixed, color=color, lw=2, label=fr"级数 $M={order}$")
    ax.set(xlabel=r"路径进度 $\beta/(\pi/2)$", ylabel=r"$P_- = |[F^\dagger D_2]_{21}|^2$",
           xlim=(0, 1), ylim=(-.015, .59))
    ax.legend(fontsize=13, loc="upper left", frameon=False)
    ax.tick_params(labelsize=14)
    ax.xaxis.label.set_size(16)
    ax.yaxis.label.set_size(16)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=.17)
    save(fig, "series_mixing")

    fig, ax = plt.subplots(figsize=(6.3, 4.1), constrained_layout=True)
    ax.semilogy(orders, errors, "o-", color=BLUE, lw=2.5, ms=6, label="最大矩阵差")
    ax.semilogy(orders, bound, "--", color=ORANGE, lw=2.3, label="保守余项上界")
    ax.set(xlabel=r"截断阶数 $M$", ylabel="全过程最大矩阵差", xticks=[1, 5, 9, 13, 17])
    ax.legend(fontsize=13, loc="upper right", frameon=False)
    ax.tick_params(labelsize=14)
    ax.xaxis.label.set_size(16)
    ax.yaxis.label.set_size(16)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=.17)
    save(fig, "series_error")
    print(f"Existing comparison reproduced: max matrix error at M=17 is {errors[-1]:.3e}")


def main():
    configure_style()
    OUT.mkdir(parents=True, exist_ok=True)
    beta = np.linspace(0, np.pi/2, 4001)
    bloch_frames(beta, 4*beta)
    phases(beta, 4*beta)
    series_comparison(beta)
    print(OUT)


if __name__ == "__main__":
    main()
