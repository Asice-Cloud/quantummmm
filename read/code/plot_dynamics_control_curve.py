"""Draw the cumulative drive curve z(s)=J_1(s;nu), not a state trajectory.

Only quadratures of the specified pulse are evaluated. No propagation matrix
or fidelity is simulated. The shaded area uses the straight closing chord.
"""

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_control_curve_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from scipy.integrate import cumulative_simpson

from plot_parallel_transport_frame import configure_style


OUT = Path(__file__).resolve().parents[1] / "figures" / "dynamics_geometry"
BLUE = "#2374BC"
ORANGE = "#D58A35"
INK = "#19334A"


def control_curve(s, nu):
    a = (1 - np.cos(np.pi * s)) / 2
    b = 1 - a
    g = a / np.hypot(a, b)
    phase = nu * (s + np.sin(np.pi * s) / np.pi)
    derivative = g * np.exp(1j * phase)
    return (cumulative_simpson(derivative.real, x=s, initial=0)
            + 1j * cumulative_simpson(derivative.imag, x=s, initial=0))


def main():
    configure_style()
    OUT.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 5.3))
    fig.subplots_adjust(left=.065, right=.985, bottom=.21, top=.78, wspace=.3)
    fig.suptitle("第二段的累计驱动曲线", fontsize=20, y=.97, weight="bold")
    fig.text(.5, .89,
             r"$z(s)=J_1(s;\nu)=\int_0^s g(u)e^{2i\nu P(u)}\,du$"
             "  ·  曲线弧长相同，端点与有向面积不同",
             ha="center", fontsize=13)
    s = np.linspace(0, 1, 4001)
    cases = [(0., r"$\nu=0$", (-.07, .66), (-.30, .43)),
             (np.pi / 2, r"$\nu=\pi/2$", (-.29, .44), (-.07, .66)),
             (np.pi, r"$\nu=\pi$", (-.60, .13), (-.25, .48))]
    for ax, (nu, title, xlim, ylim) in zip(axes, cases):
        z = control_curve(s, nu)
        ax.axhline(0, color="#D8E0E6", lw=.8, zorder=0)
        ax.axvline(0, color="#D8E0E6", lw=.8, zorder=0)
        ax.fill(np.r_[z.real, 0], np.r_[z.imag, 0], color=ORANGE,
                alpha=.2, zorder=1)
        ax.plot([z[-1].real, 0], [z[-1].imag, 0], color=ORANGE,
                lw=1.7, ls="--", zorder=2)
        ax.plot(z.real, z.imag, color=BLUE, lw=2.7, zorder=3)
        distance = np.r_[0, np.cumsum(np.abs(np.diff(z)))]
        for fraction in (.36, .76):
            j = np.searchsorted(distance, fraction * distance[-1])
            k = np.searchsorted(distance, (fraction + .065) * distance[-1])
            ax.annotate("", (z[k].real, z[k].imag),
                        (z[j].real, z[j].imag),
                        arrowprops={"arrowstyle": "-|>", "color": BLUE,
                                    "lw": 2, "mutation_scale": 15})
        ax.scatter([0], [0], s=40, facecolor="white", edgecolor=INK, zorder=5)
        ax.scatter([z[-1].real], [z[-1].imag], s=35, color=INK, zorder=5)
        ax.annotate("起点", (0, 0), xytext=(8, -19),
                    textcoords="offset points", fontsize=10)
        ax.annotate(r"$z(1)$", (z[-1].real, z[-1].imag), xytext=(3, 10),
                    textcoords="offset points", fontsize=12)
        if nu == 0:
            ax.text(.30, .11, r"$\mathcal{A}=0$", ha="center", color=ORANGE)
        elif nu < np.pi:
            ax.annotate(r"$\mathcal{A}>0$", (.035, .24), xytext=(-.22, .31),
                        color=ORANGE, fontsize=13,
                        arrowprops={"arrowstyle": "->", "color": ORANGE})
        else:
            ax.annotate(r"$\mathcal{A}>0$", (-.26, .12), xytext=(-.42, .32),
                        color=ORANGE, fontsize=13,
                        arrowprops={"arrowstyle": "->", "color": ORANGE})
        ax.set(title=title, xlim=xlim, ylim=ylim,
               xlabel=r"$\operatorname{Re}J_1$",
               ylabel=r"$\operatorname{Im}J_1$")
        ax.set_aspect("equal", adjustable="box")
        ax.tick_params(labelsize=10, colors="#607487")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#BCCBD4")
    fig.legend(handles=[Line2D([], [], color=BLUE, lw=2.7, label="累计驱动曲线"),
                        Line2D([], [], color=ORANGE, ls="--", label="用于定义面积的闭合弦"),
                        Patch(facecolor=ORANGE, alpha=.2, label="有向面积")],
               loc="lower center", bbox_to_anchor=(.5, .055), ncol=3,
               frameon=False, fontsize=11)
    fig.text(.5, .025, "坐标表示累计驱动分量；不表示量子态或 Majorana 的空间位置。",
             ha="center", fontsize=10, color="#607487")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT / f"control_curve.{ext}", dpi=190, facecolor="white")
    plt.close(fig)
    print(OUT / "control_curve.png")


if __name__ == "__main__":
    main()
