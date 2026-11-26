"""Field ellipse and instantaneous energy-frame precession axis in stage II."""
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Arc

from analyze_fixed_E_ratio import axes
from scan_calibrated_ratio_dynamics import configure_style, save


def main():
    configure_style()
    fig, (field, tilt) = plt.subplots(1, 2, figsize=(10.4, 4.85))
    fig.subplots_adjust(left=.08, right=.98, bottom=.17, top=.78, wspace=.30)
    progress = np.linspace(0, np.pi / 2, 501)
    degrees = np.degrees(progress)
    example = 1.25
    marked = np.pi / 4
    ink, muted, orange = "#193749", "#65757e", "#b95227"
    cases = [(0.80, "#226d99", "-", "0.80"),
             (1., muted, "--", "1（校准）"),
             (example, orange, "-", "1.25")]
    for ratio, color, style, label in cases:
        z, y = ratio * np.cos(progress), np.sin(progress)
        field.plot(z, y, style, color=color, lw=2.4, label=f"p = {label}")
        tilt.plot(degrees, np.degrees(axes(progress, ratio)[1]),
                  style, color=color, lw=2.4)
        field.plot(ratio, 0, "o", color=color, ms=4, clip_on=False)

    # At the selected progress the radius is the field and its polar angle is beta.
    tip = (example * np.cos(marked), np.sin(marked))
    beta, theta, _, _ = axes(marked, example)
    field.annotate("", xy=tip, xytext=(0, 0), arrowprops=dict(
        arrowstyle="-|>", lw=1.7, color=orange, mutation_scale=12, shrinkA=0))
    field.add_patch(Arc((0, 0), .46, .46, theta1=0, theta2=np.degrees(beta),
                        lw=1.2, color=orange))
    field.text(.25, .054, r"$\beta$", color=orange, fontsize=13)
    field.text(.40, .40, r"$g$", color=orange, fontsize=15)
    field.plot(*tip, marker="D", mec=orange, mfc="white", mew=1.6, ms=6, zorder=5)
    field.annotate(r"$s=45^\circ$", xy=tip, xytext=(10, 3),
                   textcoords="offset points", color=orange)
    field.plot(0, 1, "o", color=ink, ms=5)
    field.annotate("段末", (0, 1), xytext=(5, 7), textcoords="offset points", color=ink)
    # Direction of travel along the stretched ellipse.
    a, b = np.radians([63, 66])
    field.annotate("", xy=(example*np.cos(b), np.sin(b)),
                   xytext=(example*np.cos(a), np.sin(a)),
                   arrowprops=dict(arrowstyle="-|>", mutation_scale=15, color=orange))
    field.set(aspect="equal", xlim=(-.03, 1.37), ylim=(-.02, 1.14),
              xticks=[0, .25, .5, .75, 1, 1.25], yticks=[0, .25, .5, .75, 1],
              xlabel=r"场的 $Z$ 分量  $h_Z$", ylabel=r"场的 $Y$ 分量  $h_Y$")
    field.set_title("有效场的端点从右向左上方走", loc="left")

    tilt.axvline(45, ls=":", lw=1, color="#b1bfc5", zorder=0)
    tilt.plot(45, np.degrees(theta), marker="D", mec=orange, mfc="white",
              mew=1.6, ms=6, zorder=5)
    tilt.annotate(rf"$\mathdefault{{{np.degrees(theta):.2f}}}^\circ$", (45, np.degrees(theta)),
                  xytext=(8, -17), textcoords="offset points", color=orange)
    tilt.set(xlim=(0, 90), ylim=(7.8, 23.1), xticks=[0, 15, 30, 45, 60, 75, 90],
             yticks=[8, 11, 14, 17, 20, 23], xlabel=r"校准角进度 $s$（°）",
             ylabel=r"进动轴相对 $+Z$ 的倾角 $\vartheta_p$（°）")
    tilt.set_title("跟随能量方向观察，进动轴怎样倾斜", loc="left")
    for ax in (field, tilt):
        ax.set_axisbelow(True)
        ax.grid(color="#e1e7e9", lw=.65)
        ax.spines[["right", "top"]].set_visible(False)
    handles, labels = field.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.53, .985),
               frameon=False, ncol=3, handlelength=2.3, columnspacing=2.5)
    save(fig, "drive_ellipse_and_tilt")


if __name__ == "__main__":
    main()
