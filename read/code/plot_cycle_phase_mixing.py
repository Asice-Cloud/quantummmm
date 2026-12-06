"""Response of one calibrated three-stage exchange, using the entry logical Z basis."""

from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from plot_transverse_drift import PAULI, ALONG, ACROSS, configure_style, propagate
from matplotlib import pyplot as plt

OUT = Path(__file__).resolve().parents[2] / "dynamic/figures/cycle_phase_mixing.png"
X, Y, Z = PAULI


def replay_integrals(r0):
    """Return 2δ times (A1, φ1c, E1 T/ℏ) for replay of the calibrated pulse."""
    def integrand(u):
        b = 1 - u
        q = np.hypot(u, b)
        radius = np.hypot(r0 * b * q, u)
        clock = r0 * (b*b + u*q*q) / radius**3
        return clock * np.array([r0*u*u/q, (r0*u*u-b)/q, 1.])

    return quad_vec(integrand, 0., 1., epsabs=2e-13, epsrel=2e-13)[0]


def rotation(axis, angle):
    return np.cos(angle)*np.eye(2) - 1j*np.sin(angle)*axis


def cycle_response(m, replay):
    h = 4 * np.asarray(m)
    inverse_delta = np.sqrt(h*h - 1.)
    parallel = np.pi*(h-1/h)/4
    across = 3*inverse_delta/(h*h-4)
    x = parallel/h
    z = parallel*inverse_delta/h
    return parallel, across, np.hypot(x, across), z + inverse_delta*replay[0]


def check(r0, m):
    h = 4*m
    inv_delta = np.sqrt(h*h-1)
    replay = replay_integrals(r0)
    a1, phi, alpha3 = replay*inv_delta/2
    common = rotation(X, -np.pi/4) @ rotation(Y, alpha3)

    def full(p):
        return common @ propagate(h, p) @ rotation(Z, phi + (p-1)*a1)

    calibrated = full(1)
    np.testing.assert_allclose(calibrated, (-1)**m*1j*X@rotation(Z, phi+alpha3),
                               atol=1e-11, rtol=0)
    parallel, across, mixing, phase = cycle_response(m, replay)
    xy = np.exp(-2j*phi)*(parallel/h+1j*across)
    eps = 1e-5
    tangent = calibrated.conj().T @ (full(1+eps)-full(1-eps))/(2*eps)
    components = (1j*np.einsum('kij,ji->k', PAULI, tangent)).real
    np.testing.assert_allclose(components, [xy.real, xy.imag, phase], atol=3e-7, rtol=3e-8)
    if (r0, m) == (1, 1):
        exact = calibrated.conj().T @ full(1.01)
        print(f"A1={a1:.8f}, phi1c={phi:.8f}, Kz={phase:.8f}, Kxy={mixing:.8f}")
        print(f"1% phase in degrees (linear, integrated): {np.degrees(.01*phase):.7f}, "
              f"{np.degrees(np.angle(exact[1,1]/exact[0,0])):.7f}")
        print(f"1% mixing amplitude (linear, integrated): {.01*mixing/2:.9f}, "
              f"{abs(exact[1,0]):.9f}")


def main():
    for r0, m in ((1, 1), (.5, 2), (2, 4)):
        check(r0, m)
    configure_style()
    turns = np.arange(1, 13)
    parallel, across, mixing, phase = cycle_response(turns, replay_integrals(1))
    fig, axes = plt.subplots(2, 2, sharex=True, figsize=(11.8, 7.7))
    fig.subplots_adjust(left=.09, right=.97, bottom=.12, top=.75, hspace=.68, wspace=.23)
    fig.text(.09, .935, "校准圈数怎样改变第二段与整次编织的响应？",
             fontsize=19, weight="bold")
    fig.text(.09, .871, r"纵坐标为 $p=1$ 处的一阶系数（弧度 / 单位相对漂移）    $\varepsilon=p-1$"
             r"     校准比值 $r_0=1$", fontsize=11)

    panels = [
        (axes[0, 0], parallel, ALONG, "o", r"第二段 · 绕校准轴 $\boldsymbol{n}_0$ 多转了多少？",
         r"沿轴转角 $\simeq\varepsilon\,k_\parallel$", r"$k_\parallel$"),
        (axes[0, 1], across, ALONG, "o", r"第二段 · 校准轴的方向偏了多少？",
         r"轴偏角 $\Theta_\perp\simeq|\varepsilon|\,b_m$", r"$b_m$"),
        (axes[1, 0], phase, ACROSS, "s", r"整次编织 · 逻辑 $Z$ 基底的相位差改变多少？",
         r"相对相位偏差 $\simeq\varepsilon\,K_z$", r"$K_z$"),
        (axes[1, 1], mixing, ACROSS, "s", r"整次编织 · 逻辑混合振幅有多大？",
         r"混合振幅大小 $\simeq|\varepsilon|\,K_{xy}/2$", r"$K_{xy}$"),
    ]
    for ax, values, color, marker, title, response, symbol in panels:
        ax.plot(turns, values, marker=marker, lw=1.9, ms=4.4, color=color)
        ax.set_title(title, fontsize=14, loc="left", pad=28, weight="bold", color=color)
        ax.text(0, 1.035, response, transform=ax.transAxes, va="bottom", fontsize=11)
        ax.set(xticks=[1, 2, 4, 6, 8, 10, 12], xlim=(.7, 12.3))
        ax.set_ylabel(symbol, fontsize=14, rotation=0, labelpad=15)
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=.7, color="#dae4e6")
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[:, 0]:
        ax.set(ylim=(0, 70), yticks=[0, 15, 30, 45, 60])
    for ax in axes[:, 1]:
        ax.set(ylim=(0, 1.3), yticks=[0, .3, .6, .9, 1.2])
    logical = axes[1, 1]
    logical.axhline(np.pi/4, ls=":", lw=1.5, color="#53656c", zorder=1)
    logical.annotate(r"$K_{xy}\to\pi/4$", xy=(11, np.pi/4), xytext=(0, -10),
                     textcoords="offset points", ha="right", va="top", color="#53656c")
    fig.text(.53, .042, r"$m$   一次编织中第二段的校准进动圈数", ha="center", fontsize=12)
    fig.savefig(OUT, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
