"""Scan t1_peak/E1 in [0.1, 10] using the same calibrated pulse in all stages.

E1=0.01 and hbar=1 in the chosen energy units. Stage II is fixed-axis at r=1.
The ordered series calculates the full SU(2) matrix for every ratio. Direct
two-state propagation verifies the series and supplies representative traces.
"""

import json
import math
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_ratio_mpl")

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_simpson, quad, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.signal import find_peaks

from plot_gate_waveform_001 import ETA, DELTA, clock_rate
from plot_parallel_transport_frame import configure_style
from validate_endpoint_protocol import F, I2, X, Y, Z, SIGMA, rotation

ROOT = Path(__file__).resolve().parents[2]
FIGURES = ROOT/"dynamic/figures"
DATA = ROOT/"dynamic/data"


def ordered_series(ratios, samples=8193, order=12):
    s = np.linspace(0, np.pi/2, samples)
    r = np.asarray(ratios)[:, None]
    squared = r*r*np.cos(s)**2 + np.sin(s)**2
    action = cumulative_simpson(np.sqrt(squared)/(2*DELTA), x=s, axis=1, initial=0)
    kernel = r/(2*squared)*np.exp(2j*action)
    coefficient = np.ones_like(kernel)
    even = np.ones(len(ratios), dtype=complex)
    odd = np.zeros(len(ratios), dtype=complex)
    for n in range(1, order+1):
        coefficient = cumulative_simpson(
            kernel*coefficient.conj(), x=s, axis=1, initial=0)
        if n % 2:
            odd += (-1)**((n-1)//2)*coefficient[:, -1]
        else:
            even += (-1)**(n//2)*coefficient[:, -1]
    phase = np.exp(-1j*action[:, -1])
    matrices = np.empty((len(ratios), 2, 2), dtype=complex)
    matrices[:, 0, 0] = phase*even
    matrices[:, 0, 1] = -1j*phase*odd
    matrices[:, 1, 0] = -1j*phase.conj()*odd.conj()
    matrices[:, 1, 1] = phase.conj()*even.conj()
    return matrices, action[:, -1], even, odd


def direct_second(ratio, grid):
    def rhs(s, flat):
        h = (ratio*np.cos(s)*Z + np.sin(s)*Y)/(2*DELTA)
        return (-1j*h @ flat.reshape(2, 2)).ravel()
    solution = solve_ivp(rhs, (0, np.pi/2), I2.ravel(), t_eval=grid,
                         method="DOP853", rtol=1e-12, atol=1e-14)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.y.T.reshape(-1, 2, 2)


def phases():
    integral = lambda fn: quad(fn, 0, 1, epsabs=2e-12, epsrel=2e-12)[0]
    a = integral(lambda u: ETA*clock_rate(u)*u*u/np.hypot(u, 1-u))
    b = integral(lambda u: ETA*clock_rate(u)*(1-u)/np.hypot(u, 1-u))
    third = ETA*integral(clock_rate)
    return a, b, third


def complete_dynamics(second_frame, ratios, a, b, third):
    first = np.array([rotation(Z, a*r-b) for r in ratios])
    # F^dagger D3 D2 D1 = exp(-i phi3 Z) (F^dagger D2) exp(-i phi1 Z).
    return rotation(Z, third) @ second_frame @ first


def relative_phase(matrices, reference_index):
    angle = -np.unwrap(np.angle(matrices[:, 0, 0]*matrices[:, 1, 1].conj()))
    return angle-angle[reference_index]


def stage_traces(ratios, a, b, third):
    u = np.linspace(0, 1, 16385)
    clock = cumulative_simpson(clock_rate(u), x=u, initial=0)
    alpha = cumulative_simpson(ETA*clock_rate(u)*u*u/np.hypot(u, 1-u), x=u, initial=0)
    beta = cumulative_simpson(ETA*clock_rate(u)*(1-u)/np.hypot(u, 1-u), x=u, initial=0)
    duration = third/ETA
    np.testing.assert_allclose([alpha[-1], beta[-1], clock[-1]],
                               [a, b, duration], atol=3e-10, rtol=0)
    fraction = np.linspace(0, 1, 601)
    progress = PchipInterpolator(clock/duration, u)(fraction)
    progress[0], progress[-1] = 0, 1
    s = np.arctan2(progress/np.hypot(progress, 1-progress), 1-progress)
    alpha = PchipInterpolator(u, alpha)(progress)
    beta = PchipInterpolator(u, beta)(progress)
    first_phases = np.array([r*alpha-beta for r in ratios])
    initial = np.array([1, 1], dtype=complex)/np.sqrt(2)
    all_traces = []
    for r, first_phase in zip(ratios, first_phases):
        first_matrices = np.array([rotation(Z, p) for p in first_phase])
        second_matrices = direct_second(r, s)
        third_matrices = np.array([rotation(Y, third*t) for t in fraction])
        first_states = first_matrices @ initial
        second_states = second_matrices @ first_states[-1]
        third_states = third_matrices @ second_states[-1]
        states = np.concatenate((first_states, second_states[1:], third_states[1:]))
        bloch = np.real(np.einsum("ti,aij,tj->ta", states.conj(), SIGMA, states))
        np.testing.assert_allclose(np.sum(bloch*bloch, axis=1), 1, atol=2e-11, rtol=0)
        np.testing.assert_allclose(bloch[:601, 2], 0, atol=2e-13, rtol=0)
        np.testing.assert_allclose(bloch[1200:, 1], bloch[1200, 1], atol=2e-11, rtol=0)
        expected = F @ complete_dynamics(
            (F.conj().T @ second_matrices[-1])[None], [r], a, b, third)[0] @ initial
        np.testing.assert_allclose(states[-1], expected, atol=3e-11, rtol=0)
        all_traces.append(bloch)
    return np.linspace(0, 3, 1801), np.array(all_traces)


def plot_results(ratios, probability, phase_second, phase_total, time, traces):
    configure_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.8, 4.25), layout="constrained")
    left.plot(ratios, probability, lw=2.4, color="#2374BC")
    local = np.linspace(.84, 1.18, 51)
    coefficient = (15*np.pi/128)**2 + 15/64
    left.plot(local, coefficient*(local-1)**2, color="#B45A33", ls="--", lw=1.8,
              label="校准点附近的二阶式")
    left.set(title="完整矩阵的低能态转移权重", ylabel=r"$p=|(F_f^\dagger D)_{21}|^2$",
             ylim=(-.015, .44))
    right.plot(ratios, phase_total, lw=2.4, color="#2374BC", label="三段合起来")
    right.plot(ratios, phase_second, lw=2.1, color="#B45A33", label="第二段")
    right.set(title="对角通道相对相位变化", ylabel="相对校准点的相位变化（弧度）")
    for ax in (left, right):
        ax.set(xscale="log", xlim=(.1, 10), xlabel=r"比值 $r=|t_1|_{\max}/E_1$")
        ax.set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.axvline(1, color="0.55", lw=1, ls=":")
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(alpha=.16)
        ax.legend(frameon=False, fontsize=10)
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES/f"fixed_E_ratio_scan.{suffix}", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12, 4.1), layout="constrained", sharey=True)
    for ax, r, trajectory in zip(axes, (.1, 1, 10), traces):
        for i, (label, color) in enumerate(zip(
                (r"$\langle X\rangle$", r"$\langle Y\rangle$", r"$\langle Z\rangle$"),
                ("#2374BC", "#B45A33", "#19836D"))):
            ax.plot(time, trajectory[:, i], lw=1.7, color=color, label=label)
        for boundary in (1, 2):
            ax.axvline(boundary, color="0.65", ls=":", lw=1)
        ax.set(title=fr"$r={r:g}$", xlim=(0, 3), ylim=(-1.1, 1.26),
               xlabel=r"时间 $t/T_2$")
        for midpoint, stage in ((.5, "第一段"), (1.5, "第二段"), (2.5, "第三段")):
            ax.text(midpoint, 1.1, stage, ha="center", fontsize=9)
        ax.set_yticks([-1, -.5, 0, .5, 1])
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(alpha=.13)
    axes[0].set_ylabel("平行输运坐标中的 Bloch 分量")
    axes[1].legend(loc="lower left", ncol=3, fontsize=9, frameon=False,
                   bbox_to_anchor=(-.1, 1.07))
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES/f"fixed_E_three_stage_traces.{suffix}", dpi=180)
    plt.close(fig)


def main():
    selected = np.array([.1, .3, .5, .99, 1, 1.01, 2, 3, 5, 10])
    ratios = np.unique(np.r_[np.geomspace(.1, 10, 301), selected])
    reference = np.flatnonzero(ratios == 1)[0]
    a, b, third = phases()
    second, action, even, odd = ordered_series(ratios)
    matrices = complete_dynamics(second, ratios, a, b, third)
    residual = np.max(abs(np.swapaxes(matrices.conj(), -1, -2) @ matrices-I2))
    assert residual < 3e-8
    probability = abs(matrices[:, 1, 0])**2
    phase_second = relative_phase(second, reference)
    phase_total = relative_phase(matrices, reference)
    np.testing.assert_allclose(phase_total-phase_second, 2*a*(ratios-1), atol=3e-13, rtol=0)
    assert max(abs(np.diff(phase_total))) < np.pi/2
    report = {
        "E1": ETA, "ratio_range": [.1, 10], "ratio_count": len(ratios),
        "delta0": DELTA, "equal_stage_duration_hbar_over_E1": third,
        "first_phase_A": a, "first_phase_B": b,
        "phase3": third, "common_initial_state_for_traces": "+X",
        "series_order": 12, "quadrature_points": 8193,
        "series_tail_operator_norm_bound": sum(
            (np.pi/4)**n/math.factorial(n) for n in range(13, 50)),
        "unitarity_max_error": float(residual), "checks": [],
    }
    refined, _, _, _ = ordered_series(selected, samples=16385, order=16)
    for j, r in enumerate(selected):
        i = np.flatnonzero(ratios == r)[0]
        direct = F.conj().T @ direct_second(r, [np.pi/2])[0]
        matrix_error = float(np.max(abs(second[i]-direct)))
        refinement_error = float(np.max(abs(second[i]-refined[j])))
        assert matrix_error < 2e-8 and refinement_error < 2e-8
        report["checks"].append({
            "ratio": float(r), "second_matrix_error": matrix_error,
            "refinement_error": refinement_error,
            "transition_weight": float(probability[i]),
            "relative_diagonal_phase_second": float(phase_second[i]),
            "relative_diagonal_phase_three_stages": float(phase_total[i]),
        })
    np.testing.assert_allclose(second[reference], -I2, atol=2e-9, rtol=0)
    maxima, _ = find_peaks(probability)
    minima, _ = find_peaks(-probability)
    report["sampled_extrema"] = {
        "maxima": [[float(ratios[i]), float(probability[i])] for i in maxima],
        "minima": [[float(ratios[i]), float(probability[i])] for i in minima],
    }
    time, traces = stage_traces([.1, 1, 10], a, b, third)
    plot_results(ratios, probability, phase_second, phase_total, time, traces)
    np.savez_compressed(DATA/"fixed_E_ratio_scan.npz", ratio=ratios,
                        second_frame=second, dynamic_frame=matrices,
                        action=action, even=even, odd=odd,
                        transition_weight=probability,
                        relative_phase_second=phase_second, relative_phase_total=phase_total,
                        trace_time=time, trace_ratios=[.1, 1, 10], bloch_traces=traces)
    (DATA/"fixed_E_ratio_scan.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
