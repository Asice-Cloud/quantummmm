"""One calibrated fixed-axis turn at each r, equal times in all three stages."""
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from plot_gate_waveform_001 import DELTA
from plot_parallel_transport_frame import configure_style
from validate_endpoint_protocol import F, I2, X, Y, Z, rotation
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[2] / "dynamic"
FIG = ROOT / "figures"
NAVY, TEAL, RUST = "#163b57", "#008474", "#c05a30"
R_TICKS = [.1, .2, .5, 1, 2, 5, 10]
PLUS_X = np.array([1, 1]) / np.sqrt(2)
SAMPLES = 8193


def pulse(r, samples=SAMPLES):
    """Return progress, E1*t/hbar, and stage-I phase at the same progress."""
    v = np.linspace(0, 1, samples)
    q = np.hypot(v, 1-v)
    density = r*((1-v)**2 + v*q**2)/(2*DELTA*np.hypot(r*(1-v)*q, v)**3)
    time = cumulative_simpson(density, x=v, initial=0)
    phase = cumulative_simpson(density*(r*v*v+v-1)/q, x=v, initial=0)
    return v, time, phase


def endpoint(r):
    _, time, phase = pulse(r)
    return phase[-1], time[-1]


def trace(r, x, v, time, phase):
    """Bloch X for +X input, in the continuous parallel-transport frame."""
    scaled_time = x*time[-1]
    u = PchipInterpolator(time, v)(scaled_time)
    phi = PchipInterpolator(time, phase)(scaled_time)
    beta = np.arctan2(u, r*(1-u)*np.hypot(u, 1-u))
    # Rotation around N_AXIS through 4 beta, followed by a rotation about X.
    cosine, sine = np.cos(2*phase[-1]), np.sin(2*phase[-1])
    middle = (1+15*np.cos(4*beta))/16*cosine - np.sqrt(15)/4*np.sin(4*beta)*sine
    third = np.cos(2*(phase[-1]+scaled_time))
    return np.concatenate([np.cos(2*phi), middle[1:], third[1:]])


def verify(ratios):
    """Independently propagate h_j in physical time using dt/du from beta'/gap."""
    worst_matrix = worst_trace = worst_delta = worst_two_swaps = 0.
    local_x = np.linspace(0, 1, 121)
    for r in ratios:
        v, time, phase = pulse(r)
        duration = time[-1]
        inverse = PchipInterpolator(time, v)
        u = inverse(local_x*duration)
        q = np.hypot(u, 1-u)
        hz, hy = r*(1-u), u/q
        energy = np.hypot(hz, hy)
        beta_prime = (hz*(1-u)/q**3+r*hy)/energy**2
        measured = beta_prime*inverse.derivative()(local_x*duration)/(2*energy)
        worst_delta = max(worst_delta, np.max(np.abs(measured/DELTA-1)))
        previous = I2
        segments = []
        for stage in range(1, 4):
            def rhs(progress, state):
                length = np.hypot(progress, 1-progress)
                z, y = r*(1-progress), progress/length
                eps = np.hypot(z, y)
                angle_rate = (z*(1-progress)/length**3+r*y)/eps**2
                dt_du = angle_rate/(2*DELTA*eps)
                if stage == 1:
                    h = (r*progress**2+progress-1)/length*Z
                elif stage == 2:
                    h = z*Z + y*Y
                else:
                    h = Y
                return (-1j*dt_du*h @ state.reshape(2, 2)).ravel()

            sol = solve_ivp(rhs, [0., 1.], previous.ravel(), t_eval=u.clip(0, 1),
                            method="DOP853", rtol=3e-12, atol=3e-14)
            if not sol.success:
                raise RuntimeError(sol.message)
            matrices = sol.y.T.reshape(-1, 2, 2)
            states = matrices @ PLUS_X
            mx = 2*np.real(states[:, 0].conj()*states[:, 1])
            segments.append(mx if stage == 1 else mx[1:])
            previous = matrices[-1]
            if stage == 2:
                middle = previous @ first.conj().T
                worst_matrix = max(worst_matrix, np.linalg.norm(middle+F, 2))
            if stage == 1:
                first = previous
        target = -F @ rotation(Z, phase[-1]+duration)
        worst_matrix = max(worst_matrix, np.linalg.norm(previous-target, 2))
        physical_swap = F @ previous  # Geometric return in the initial basis.
        worst_two_swaps = max(worst_two_swaps, np.linalg.norm(physical_swap @ physical_swap+I2, 2))
        worst_trace = max(worst_trace, np.max(np.abs(np.concatenate(segments)
                                                     - trace(r, local_x, v, time, phase))))
    return worst_matrix, worst_trace, worst_delta, worst_two_swaps


def ratio_axis(ax, which="x"):
    ticks = [str(t) for t in R_TICKS]
    if which == "x":
        ax.set(xscale="log", xlim=(.1, 10), xlabel=r"校准比值  $r=\eta/E_1$")
        ax.set_xticks(R_TICKS, ticks)
    else:
        ax.set(yscale="log", ylim=(.1, 10), ylabel=r"校准比值  $r$")
        ax.set_yticks(R_TICKS, ticks)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIG/f"{name}.{ext}", dpi=175, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)


def draw_phases(ratios, first, third, zero, returns):
    fig, axes = plt.subplots(1, 2, figsize=(10.3, 4.35), layout="constrained")
    left, right = axes
    for ax in axes:
        ratio_axis(ax)
        ax.grid(axis="y", color="#dde4e8", lw=.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
    left.set_title("第一段与第三段的相位贡献", loc="left")
    left.set_ylabel("指数中的相位参数（rad）")
    left.axhline(0, color="#84949c", lw=.9)
    left.plot(ratios, first, color=RUST, lw=2.5, label=r"第一段  $\phi_1$")
    left.plot(ratios, third, color=TEAL, lw=2.5, label=r"第三段  $\alpha_3=E_1T/\hbar$")
    left.scatter(zero, 0, color=RUST, s=35, zorder=3)
    left.annotate(rf"$r={zero:.3f}$", (zero, 0), xytext=(4, -22),
                  textcoords="offset points", color=RUST, fontsize=10)
    left.legend(loc="lower right", frameon=False, fontsize=10)
    right.set_title("三段末端的相对相位", loc="left")
    right.set_ylabel(r"相对相位 / $2\pi$（圈）")
    right.set(ylim=(0, 6.55), yticks=range(7))
    right.plot(ratios, (first+third)/np.pi, color=NAVY, lw=2.7)
    right.scatter(returns, np.arange(1, len(returns)+1), color=TEAL, zorder=3, s=34,
                  label=r"相对相位为 $2\pi$ 的整数倍")
    right.legend(loc="upper left", frameon=False, fontsize=10)
    save(fig, "calibrated_ratio_phases")


def draw_traces(ratios, total_time, traces):
    fig, (heat, lines) = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True,
                                     height_ratios=[1.55, 1], layout="constrained")
    image = heat.pcolormesh(total_time, ratios, traces, shading="nearest",
                            cmap="RdBu_r", vmin=-1, vmax=1, rasterized=True)
    ratio_axis(heat, "y")
    heat.set_title(r"初态 $|+X\rangle$ 在平行输运标架中的 $\langle X\rangle$", loc="left")
    colorbar = fig.colorbar(image, ax=heat, pad=.02, ticks=[-1, 0, 1], aspect=21)
    colorbar.set_label(r"$\langle X\rangle$")
    for ax in (heat, lines):
        for boundary in (1, 2):
            ax.axvline(boundary, color="#444e55", lw=1, ls="--", alpha=.8)
        ax.set_xlim(0, 3)
        ax.spines[["top", "right"]].set_visible(False)
    for target, color in [(0.1, RUST), (1, TEAL), (10, NAVY)]:
        index = np.abs(ratios-target).argmin()
        lines.plot(total_time, traces[index], color=color, lw=1.55,
                   label=rf"$r={target:g}$")
    lines.set(ylabel=r"$\langle X\rangle$", ylim=(-1.14, 1.14), yticks=[-1, 0, 1],
              xticks=np.arange(0, 3.1, .5), xlabel=r"总过程进度  $t/T(r)$（每段长度为 1）")
    lines.grid(axis="y", alpha=.2)
    lines.legend(loc="upper center", bbox_to_anchor=(.5, -.32), ncol=3, frameon=False)
    for xpos, header in zip((.5, 1.5, 2.5), ("第一段", "第二段", "第三段")):
        heat.text(xpos, 1.008, header, transform=heat.get_xaxis_transform(),
                  ha="center", va="bottom", fontsize=10)
    heat.set_title(heat.get_title(loc="left"), loc="left", pad=24)
    save(fig, "calibrated_ratio_evolution")


def main():
    configure_style()
    ratios = np.geomspace(.1, 10, 401)
    x = np.linspace(0, 1, 401)
    total_time = np.linspace(0, 3, 3*(len(x)-1)+1)
    records, traces = [], []
    for r in ratios:
        v, time, phase = pulse(r)
        duration, first = time[-1], phase[-1]
        relative = 2*(first+duration)
        records.append((r, np.log10(r), duration, first, relative, relative/(2*np.pi)))
        traces.append(trace(r, x, v, time, phase))
    values = np.array(records)
    zero = brentq(lambda r: endpoint(r)[0], .1, 10)
    turns = values[:, -1]
    assert np.all(np.diff(turns) > 0)
    returns = [brentq(lambda r: sum(endpoint(r))-n*np.pi, .1, 10)
               for n in range(1, int(turns[-1])+1)]
    matrix_error, trace_error, delta_error, two_swaps_error = verify(np.geomspace(.1, 10, 21))
    assert matrix_error < 1e-8 and trace_error < 1e-7 and delta_error < 1e-4 and two_swaps_error < 1e-8
    print(f"Stage-I zero at {zero:.10f}; full phase turns:", np.round(returns, 8))
    print(f"Max errors: matrices {matrix_error:.3g}, X {trace_error:.3g}, "
          f"interpolated relative delta {delta_error:.3g}, two swaps {two_swaps_error:.3g}")
    print("r, log10 r, E1*T/hbar=alpha3, phi1, relative phase, turns")
    for row in values[::100]:
        print(" ".join(f"{num:.8f}" for num in row))
    np.savetxt(ROOT/"data/calibrated_ratio_phases.csv", values, delimiter=",",
               header="r,log10_r,E1_T_over_hbar_eq_alpha3_rad,phi1_rad,relative_phase_rad,relative_phase_turns",
               comments="", fmt="%.14g")
    draw_phases(ratios, values[:, 3], values[:, 2], zero, returns)
    draw_traces(ratios, total_time, np.array(traces))


if __name__ == "__main__":
    main()
