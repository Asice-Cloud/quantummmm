"""Plot the four dynamical quantities for the second-stage low-energy model."""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, cumulative_trapezoid

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "dynamic" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

DELTA0 = 1 / np.sqrt(15)
L = np.pi / 2
N = 4001
s_grid = np.linspace(0.0, L, N)
progress = s_grid / L


def solve_branch(r: float):
    def rhs(s, y):
        c = y[0] + 1j * y[1]
        q = y[2] + 1j * y[3]
        j = y[4]
        g = np.sqrt(r * r * np.cos(s) ** 2 + np.sin(s) ** 2)
        a = g / (2 * DELTA0)
        b = r / (2 * g * g)
        k = b * np.exp(2j * j)
        dc = -k * np.conj(q)
        dq = k * np.conj(c)
        return [dc.real, dc.imag, dq.real, dq.imag, a]

    sol = solve_ivp(
        rhs,
        (0.0, L),
        [1.0, 0.0, 0.0, 0.0, 0.0],
        t_eval=s_grid,
        rtol=2e-11,
        atol=2e-13,
        method="DOP853",
    )
    c = sol.y[0] + 1j * sol.y[1]
    q = sol.y[2] + 1j * sol.y[3]
    j = sol.y[4]

    g = np.sqrt(r * r * np.cos(s_grid) ** 2 + np.sin(s_grid) ** 2)
    a = g / (2 * DELTA0)
    b = r / (2 * g * g)
    omega = np.sqrt(a * a + b * b)
    phi = cumulative_trapezoid(omega, s_grid, initial=0.0)
    theta = np.arctan2(b, a)

    # Phase mismatch is defined modulo 2*pi. It is undefined at exact zeros of S.
    raw = np.angle(b * np.exp(2j * j) * np.conj(c) * np.conj(q))
    # The phase is undefined exactly when the transfer amplitude vanishes.
    valid = np.abs(q) >= 1e-9
    mismatch = np.full_like(raw, np.nan)
    if np.any(valid):
        first = np.flatnonzero(valid)[0]
        unwrapped = np.unwrap(raw[valid])
        mismatch[first:][valid[first:]] = unwrapped

    return theta, phi, mismatch, np.abs(q) ** 2, c, q


rs = [0.5, 1.0, 2.0]
results = {r: solve_branch(r) for r in rs}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix",
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
})

fig, axes = plt.subplots(4, 3, figsize=(13.2, 10.2), sharex="col", constrained_layout=True)
colors = {0.5: "#2563eb", 1.0: "#111827", 2.0: "#dc2626"}
labels = {0.5: r"$r=0.5$", 1.0: r"$r=1$", 2.0: r"$r=2$"}
row_labels = [r"instantaneous axis angle $\vartheta_r$ (deg)",
              r"accumulated phase $\Phi_r$ (rad)",
              r"phase mismatch $\varphi_r$ (wrapped, rad)",
              r"interaction-picture transfer weight $P_W=|\mathcal{S}_r|^2$"]

for col, r in enumerate(rs):
    theta, phi, mismatch, prob, c, q = results[r]
    axes[0, col].plot(progress, np.degrees(theta), color=colors[r], lw=2.0)
    axes[1, col].plot(progress, phi, color=colors[r], lw=2.0)
    axes[2, col].plot(progress, mismatch, color=colors[r], lw=1.8)
    axes[3, col].plot(progress, prob, color=colors[r], lw=2.0)
    axes[0, col].set_title(labels[r])
    for row in range(4):
        axes[row, col].grid(True, alpha=0.22, lw=0.7)
        axes[row, col].set_xlim(0, 1)
    axes[3, col].set_ylim(0, max(0.05, 1.05 * prob.max()))
    axes[2, col].set_ylim(-np.pi, np.pi)
    axes[2, col].set_yticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
    axes[2, col].set_yticklabels([r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])

for row, label in enumerate(row_labels):
    axes[row, 0].set_ylabel(label)

for col in range(3):
    axes[3, col].set_xlabel(r"normalized second-stage progress $s/(\pi/2)$")

fig.suptitle(
    r"Second-stage dynamics around the fixed-axis reference $r=1$",
    fontsize=15,
    y=1.015,
)
fig.text(
    0.5,
    -0.012,
    r"The wrapped phase mismatch is undefined at exact zeros of $\mathcal{S}_r$ and is left blank there.",
    ha="center",
    fontsize=9,
    color="#4b5563",
)

png = OUT / "four_dynamics_curves.png"
pdf = OUT / "four_dynamics_curves.pdf"
fig.savefig(png, dpi=220, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
print(png)
print(pdf)
for r in rs:
    theta, phi, mismatch, prob, c, q = results[r]
    theta_i = int(np.argmax(theta))
    prob_i = int(np.argmax(prob))
    print(f"r={r:g}: theta_max_deg={np.degrees(theta).max():.6f} "
          f"at progress={progress[theta_i]:.4f}, Phi_end={phi[-1]:.6f}, "
          f"P_W_max={prob.max():.6f} at progress={progress[prob_i]:.4f}, "
          f"P_W_end={prob[-1]:.6e}")
