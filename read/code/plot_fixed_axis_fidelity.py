"""Fig. 1(d)-style fidelity landscape for a family of fixed-axis pulses.

At each r a normalized pulse is designed once and played at different speeds
with constant delta within each run. lambda=E1*T/hbar is the displayed time coordinate, while delta is
chosen as J(r)/(2*lambda). The two-swap readout is the same low-energy
overlap used in the PRB 111 comparison, f=|[(B D)^2]_{12}|^2.
"""
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_fixed_axis_fidelity_mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad, solve_ivp

from plot_parallel_transport_frame import configure_style
from validate_endpoint_protocol import F as B, I2, X, Y, Z, rotation

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "dynamic" / "figures"
DATA = ROOT / "dynamic" / "data"


def clock_integrals(ratios, order=512):
    """Gauss-Legendre evaluation of J and K for all ratios."""
    nodes, weights = roots_legendre(order)
    v = (nodes + 1.)/2.
    weights = weights/2.
    q = np.hypot(v, 1-v)
    H = (1-v)**2 + v*q**2
    P = ratios[:, None]**2*(1-v[None, :])**2*q[None, :]**2 + v[None, :]**2
    w = ratios[:, None]*H[None, :]/P**1.5
    J = np.sum(w*weights[None, :], axis=1)
    K = np.sum(w*((ratios[:, None]*v[None, :]**2 + v[None, :] - 1)
                  / q[None, :])*weights[None, :], axis=1)
    return J, K


def fidelity_grid(ratios, lambdas):
    """Evaluate the fixed-axis two-swap overlap on a rectangular grid."""
    J, K = clock_integrals(ratios)
    inverse_delta = 2*lambdas[None, :]/J[:, None]
    length = np.hypot(1., inverse_delta)
    mixing = (np.sin(np.pi*length/4)/length)**2
    phase_diff = (K/J-1)[:, None]*lambdas
    f = 4*mixing*(1-mixing)*np.cos(phase_diff)**2
    one_turn = J*np.sqrt(15.)/2.
    return f, J, K, one_turn


def direct_readout(r, lam):
    # Obtain dt/dv from the angle and the energy in the original logical frame.
    def clock(v):
        q = np.hypot(1-v, v)
        z, y = r*(1-v), v/q
        return (z*(1-v)/q**3+r*y)/np.hypot(z,y)**3

    duration_weight = quad(clock, 0, 1, epsabs=1e-12)[0]
    scale = lam/duration_weight
    phi1 = scale*quad(lambda v: clock(v)*(r*v**2+v-1)/np.hypot(v,1-v),0,1)[0]

    def rhs(v, state):
        h = r*(1-v)*Z+v/np.hypot(v,1-v)*Y
        return (-1j*scale*clock(v)*h @ state.reshape(2,2)).ravel()

    sol = solve_ivp(rhs, (0.,1.), I2.ravel(), method="DOP853", rtol=2e-12, atol=2e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    swap = B @ rotation(Y,lam) @ sol.y[:,-1].reshape(2,2) @ rotation(Z,phi1)
    return abs((swap @ swap)[0,1])**2


def main():
    configure_style()
    FIG.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    ratios = np.geomspace(.1, 10., 241)
    lambdas = np.linspace(0., 12., 601)
    f, J, K, one_turn = fidelity_grid(ratios, lambdas)
    assert np.all(np.isfinite(f)) and np.min(f) >= -1e-12 and np.max(f) <= 1+1e-10
    assert abs(one_turn[np.argmin(abs(ratios-1.))] - 3.4470668398) < 2e-8
    worst = 0.
    for i in (0,60,120,180,240):
        for n in (20,103,217,600):
            worst = max(worst, abs(f[i,n]-direct_readout(ratios[i], lambdas[n])))
        assert direct_readout(ratios[i], one_turn[i]) < 1e-18
    assert worst < 1e-9

    ink, muted = "#17334a", "#5f7180"
    cmap = plt.get_cmap("viridis")
    fig = plt.figure(figsize=(12.5, 6.7))
    fig.subplots_adjust(left=.08, right=.955, top=.82, bottom=.15, wspace=.36)
    grid = fig.add_gridspec(1, 2, width_ratios=(1.45, 1))
    fig.text(.08, .945, "每个比值都满足固定轴条件时的两次交换读出",
             fontsize=19, weight="bold", color=ink)
    fig.text(.08, .895,
             r"每行按自身比值设计包络，横向改变公共段长 $T$　·　每次播放的 $\delta$ 在第二段内恒定",
             fontsize=11, color=muted)
    ax = fig.add_subplot(grid[0, 0])
    im = ax.pcolormesh(lambdas, np.log10(ratios), f, shading="auto", cmap=cmap,
                       vmin=0, vmax=1, rasterized=True)
    ax.plot(one_turn, np.log10(ratios), color="white", lw=1.45, ls="--",
            label=r"$\delta=1/\sqrt{15}$，一圈返回")
    ax.set(xlim=(0, 12), ylim=(-1, 1), xlabel=r"$\lambda=E_1T/\hbar$",
           ylabel=r"$\log_{10}(r)$", yticks=np.arange(-1, 1.1, .5),
           xticks=np.arange(0, 13, 2))
    ax.grid(color="white", alpha=.15, lw=.5)
    ax.legend(loc="upper left", frameon=True, facecolor="#5b2736", edgecolor="none",
              labelcolor="white", fontsize=9)
    cb = fig.colorbar(im, ax=ax, pad=.018, fraction=.045)
    cb.set_label(r"双交换目标态重叠模 $f$", fontsize=10)
    cb.outline.set_visible(False)

    ax2 = fig.add_subplot(grid[0, 1])
    i = np.argmin(abs(ratios-1.))
    ax2.set_title(r"$r=1$ 的水平截面", fontsize=12, pad=8)
    ax2.plot(lambdas, f[i], color="#24687a", lw=2.3)
    ax2.axvline(one_turn[i], color="#ac4c29", ls="--", lw=1)
    ax2.plot(one_turn[i], 0, "o", color="#ac4c29", ms=5)
    ax2.text(one_turn[i]+.20, .73, "一圈返回\n"+r"$\lambda=3.447$"+"\n"+r"$f=0$", color="#944321", fontsize=10)
    ax2.set(xlim=(0, 12), ylim=(-.03, 1.02), xlabel=r"$\lambda=E_1T/\hbar$",
            ylabel=r"$f$", xticks=np.arange(0, 13, 2), yticks=np.linspace(0, 1, 6))
    ax2.grid(axis="y", color="#dbe2e6", lw=.65)
    ax2.spines[["top", "right"]].set_visible(False)
    for a in (ax, ax2):
        a.tick_params(labelsize=9, length=2.5, color="#9eafb8")
        a.spines[["top", "right"]].set_visible(False)
        for side in ("bottom", "left"):
            a.spines[side].set_color("#afbdc5")
    fig.text(.08, .055,
             r"颜色沿用 Fig. 1(d) 的重叠模定义。白色虚线标出第二段恰好进动一圈的段长；$T=0$ 边界取低能公式的短时极限。",
             fontsize=9.5, color=muted)
    for ext in ("png", "pdf"):
        fig.savefig(FIG/f"fixed_axis_fidelity_fig1d.{ext}", dpi=190,
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)
    np.savez_compressed(DATA/"fixed_axis_fidelity_fig1d.npz",
                        ratios=ratios, lambdas=lambdas, f=f, J=J, K=K, one_turn=one_turn)
    report = {
        "protocol": "one normalized fixed-axis envelope per ratio, rescaled to a common stage time T for each run",
        "max_error_vs_direct_2d_at_20_samples": float(worst),
        "r_range": [0.1, 10.0], "lambda_range": [0.0, 12.0],
        "definition": "f=abs(((B D)^2)[0,1])**2",
        "delta": "J(r)/(2 lambda)",
        "one_turn_delta": 1/np.sqrt(15),
        "one_turn_lambda_at_r1": float(one_turn[np.argmin(abs(ratios-1.))]),
        "quadrature": "512 point Gauss-Legendre for J and K",
        "grid": [len(ratios), len(lambdas)],
    }
    (DATA/"fixed_axis_fidelity_fig1d.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"figure": str(FIG/"fixed_axis_fidelity_fig1d.pdf"),
                      "one_turn_lambda_r1": report["one_turn_lambda_at_r1"],
                      "f_min": float(f.min()), "f_max": float(f.max())}, indent=2))


if __name__ == "__main__":
    main()
