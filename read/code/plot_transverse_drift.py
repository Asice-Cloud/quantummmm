"""Stage-II Lie-algebra tangent parallel and perpendicular to the calibration axis."""

from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from plot_parallel_transport_frame import configure_style
from matplotlib import pyplot as plt

OUTPUT = Path(__file__).resolve().parents[2] / "dynamic/figures/transverse_drift.png"
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
INK, ALONG, ACROSS = "#233a4b", "#336d95", "#ae4829"


def endpoint_slope(h):
    """Components of k in the orthonormal frame (n0, L, y) at s=π/2."""
    h = np.asarray(h)
    phase = np.pi * h / 4
    inverse_delta = np.sqrt((h - 1) * (h + 1))
    # This sinc also gives the continuous value at h=2.
    imaginary = -3 * np.pi / (4 * (h + 2)) * np.sinc((h - 2) / 4)
    z = inverse_delta * np.exp(-1j * phase) * (-np.sin(phase) / h**2 + 1j * imaginary)
    parallel = np.pi * (h - 1) * (h + 1) / (4 * h)
    return np.stack((parallel, z.real, z.imag), axis=0)


def propagate(h, p, progress=None):
    """Integrate the original Pauli generator, at the endpoint or on a supplied grid."""
    inverse_delta = np.sqrt((h - 1) * (h + 1))

    def rhs(s, matrix):
        hermitian = (np.sin(s) * PAULI[1] + p * np.cos(s) * PAULI[2]) * inverse_delta / 2
        return (-1j * hermitian @ matrix.reshape(2, 2)).ravel()

    solution = solve_ivp(rhs, (0., np.pi/2), np.eye(2, dtype=complex).ravel(),
                         rtol=1.2e-13, atol=1e-15, method="DOP853", t_eval=progress)
    if not solution.success:
        raise RuntimeError(solution.message)
    matrices = solution.y.T.reshape(-1, 2, 2)
    return matrices[-1] if progress is None else matrices


def check_slope():
    eps = 1e-5
    for h in (1.1, 2., 2.000001, 4., 6., 8., 12., 16.):
        n0 = np.array([1., 0., np.sqrt(h*h-1)]) / h
        y = np.array([0., 1., 0.])
        frame = np.array([n0, np.cross(y, n0), y])
        derivative = (propagate(h, 1 + eps) - propagate(h, 1 - eps)) / (2 * eps)
        tangent = propagate(h, 1.).conj().T @ derivative
        vector = (1j * np.einsum("kij,ji->k", PAULI, tangent)).real
        np.testing.assert_allclose(frame @ vector, endpoint_slope(h), atol=2e-8, rtol=1e-8)

    h = 4.
    n0 = np.array([1., 0., np.sqrt(15)]) / h
    n0_matrix = np.einsum("k,kij->ij", n0, PAULI)
    relative = propagate(h, 1.).conj().T @ propagate(h, 1.01)
    conjugated = relative @ n0_matrix @ relative.conj().T
    rotated_axis = np.einsum("kij,ji->k", PAULI, conjugated).real / 2
    tilt = np.arctan2(np.linalg.norm(np.cross(n0, rotated_axis)), n0 @ rotated_axis)
    print(f"One turn, 1% drift: axis tilt {np.degrees(tilt):.6f} degrees; "
          f"first order {np.degrees(.01 * np.linalg.norm(endpoint_slope(h)[1:])):.6f} degrees.")


def plot_decomposition(ax):
    along, _, across = np.degrees(.01 * endpoint_slope(4.))
    ax.axhline(0, color="#9caeb8", lw=1)
    for start, end, color in [((0, 0), (along, 0), ALONG),
                              ((along, 0), (along, across), ACROSS),
                              ((0, 0), (along, across), INK)]:
        ax.annotate("", xy=end, xytext=start, arrowprops={
            "arrowstyle": "-|>", "lw": 2.5, "color": color, "mutation_scale": 14,
            "shrinkA": 0, "shrinkB": 0})
    ax.text(along / 2, -.12, f"沿校准轴  {along:.2f}°", ha="center", va="top", color=ALONG)
    ax.text(along + .09, across / 2, f"垂直分量\n{across:.2f}°", va="center",
            color=ACROSS, weight="bold")
    ax.text(.72, .41, "段末旋转向量", rotation=np.degrees(np.arctan2(across, along)),
            color=INK, ha="center")
    ax.scatter(0, 0, s=19, color=INK)
    ax.set(xlim=(-.08, 2.29), ylim=(-.32, .94), aspect="equal")
    ax.axis("off")
    ax.set_title("单圈校准，比值升高 1% 的一阶偏移", loc="left", color=INK, pad=8)


def plot_transverse(ax):
    h = np.linspace(1.0002, 17, 1500)
    transverse = np.linalg.norm(endpoint_slope(h)[1:], axis=0)
    ax.plot(h, transverse, color=ACROSS, lw=2.75)
    turns = np.arange(1., 5.)
    turn_h = 4 * turns
    values = np.linalg.norm(endpoint_slope(turn_h)[1:], axis=0)
    ax.scatter(turn_h, values, s=38, c=INK, zorder=5, label=r"整圈校准 $h=4m$")
    ax.scatter([1.], [0.], color="white", edgecolors=ACROSS, zorder=6, s=34)
    ax.annotate("单圈", (turn_h[0], values[0]), xytext=(6, 7), textcoords="offset points",
                color=INK, fontsize=10)
    ax.set(xlim=(.65, 17), ylim=(-.045, 1.31), xticks=[1, 4, 8, 12, 16],
           yticks=[0., .3, .6, .9, 1.2],
           xlabel=r"校准参数 $h=\sqrt{1+\delta_0^{-2}}$",
           ylabel=r"横向响应 $|\boldsymbol{k}_{\perp}|$（弧度 / 单位 $p$）")
    ax.set_title("不同校准下的段末横向响应", loc="left", color=INK, pad=8)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#d7e2e5", lw=.75)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper right", frameon=False, fontsize=10)


def main():
    check_slope()
    configure_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.7),
                                      gridspec_kw={"width_ratios": (1., 1.18)})
    fig.subplots_adjust(left=.04, right=.97, top=.77, bottom=.17, wspace=.22)
    fig.text(.04, .91, "固定轴相位子群与段末横向漂移", color=INK, weight="bold", size=18)
    plot_decomposition(left)
    plot_transverse(right)
    fig.savefig(OUTPUT, dpi=185, bbox_inches="tight", pad_inches=.22, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
