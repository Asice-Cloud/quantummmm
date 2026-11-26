"""Fixed E1, variable t1 peak, on the r=1 fixed-axis reference pulse.

All evolution is in the projected two-state model. The independent equations
use the original parallel-transport frame and the instantaneous precession
basis. The latter isolates the phase and axis-motion coupling exactly.
"""

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_ratio_mpl")

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

from plot_gate_waveform_001 import DELTA
from plot_parallel_transport_frame import configure_style
from validate_endpoint_protocol import I2, X, Y, Z, rotation

ROOT = Path(__file__).resolve().parents[2]
S = np.linspace(0, np.pi/2, 1201)


def axes(s, ratio):
    squared = ratio**2*np.cos(s)**2 + np.sin(s)**2
    size = np.sqrt(squared)
    beta = np.arctan2(np.sin(s), ratio*np.cos(s))
    delta = DELTA*ratio/size**3
    theta = np.arctan(delta)
    theta_prime = (1.5*DELTA*ratio*(ratio**2-1)*np.sin(2*s)*size
                   / (squared**3 + DELTA**2*ratio**2))
    omega = .5*np.hypot(size/DELTA, ratio/squared)
    return beta, theta, theta_prime, omega


def propagate(ratio, branch_basis):
    def rhs(s, state):
        _, _, theta_prime, omega = axes(s, ratio)
        if branch_basis:
            generator = omega*Z - theta_prime/2*Y
        else:
            generator = (ratio*np.cos(s)*Z + np.sin(s)*Y)/(2*DELTA)
        return np.r_[(-1j*generator @ state[:4].reshape(2, 2)).ravel(), omega]

    result = solve_ivp(rhs, (0, S[-1]), np.r_[I2.ravel(), 0j], t_eval=S,
                       method="DOP853", rtol=2e-12, atol=2e-14)
    if not result.success:
        raise RuntimeError(result.message)
    matrices = result.y[:4].T.reshape(-1, 2, 2)
    phase = result.y[4].real
    if not branch_basis:
        initial = rotation(Y, axes(0, ratio)[1]/2)
        matrices = np.array([
            rotation(Y, -theta/2) @ rotation(X, beta/2) @ matrix @ initial
            for matrix, (beta, theta) in zip(matrices, zip(*axes(S, ratio)[:2]))
        ])
    np.testing.assert_allclose(
        np.swapaxes(matrices.conj(), -1, -2) @ matrices,
        np.broadcast_to(I2, matrices.shape), atol=3e-11, rtol=0)
    return matrices, phase


def local_probability(s):
    return 15/1024*np.sin(s)**4*(9-8*np.sin(s)**2)


def phase_slope(s):
    return 15*s/16 + 13*np.sin(2*s)/32


def main():
    report = {
        "model": "projected two-state, second segment",
        "E1": 0.01,
        "t1_peak": "0.01 * ratio",
        "delta0": float(DELTA),
        "initial_state": "positive instantaneous precession branch for each ratio",
        "readout": "negative instantaneous precession branch",
        "checks": [],
    }
    traces = {"beta0": S}
    for ratio in (.1, .9, .95, .99, 1., 1.01, 1.05, 1.1, 10.):
        direct, phase = propagate(ratio, False)
        transformed, _ = propagate(ratio, True)
        error = float(np.max(abs(direct-transformed)))
        assert error < 2e-10
        probability = abs(direct[:, 1, 0])**2
        traces[f"probability_{ratio:g}"] = probability
        traces[f"phase_{ratio:g}"] = phase
        report["checks"].append({
            "ratio": ratio,
            "independent_equations_max_matrix_error": error,
            "branch_transition_end": float(probability[-1]),
            "branch_transition_peak": float(np.max(probability)),
            "relative_phase_change_end": float(2*(phase[-1]-np.pi)),
        })
    offsets = (-.0001, -.00005, .00005, .0001)
    report["local_expansion_checks"] = []
    for offset in offsets:
        matrix, phase = propagate(1+offset, False)
        error = float(np.max(abs(abs(matrix[:, 1, 0])**2/offset**2
                                - local_probability(S))))
        phase_error = float(np.max(abs((phase-2*S)/offset-phase_slope(S))))
        assert error < 2e-5 and phase_error < 3e-4
        report["local_expansion_checks"].append({
            "ratio_offset": offset,
            "normalized_probability_max_error": error,
            "phase_derivative_max_error": phase_error,
        })
    # Central difference checks the signed first-order transition amplitude.
    plus, _ = propagate(1+.00001, False)
    minus, _ = propagate(1-.00001, False)
    derivative = (plus[-1, 1, 0]-minus[-1, 1, 0])/.00002
    np.testing.assert_allclose(derivative, -np.sqrt(15)/32, atol=2e-8, rtol=0)
    reference, _ = propagate(1, False)
    np.testing.assert_allclose(reference[-1], -I2, atol=3e-11, rtol=0)

    configure_style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    coordinate = S/(np.pi/2)
    for ratio, color in ((.95, "#2374BC"), (1.05, "#C65B30")):
        change = 2*(traces[f"phase_{ratio:g}"]-2*S)
        a.plot(coordinate, change, color=color, lw=2.3, label=fr"$r={ratio:g}$")
        a.plot(coordinate, 2*(ratio-1)*phase_slope(S), color=color, lw=1.2, ls=":")
        b.plot(coordinate, traces[f"probability_{ratio:g}"]/(ratio-1)**2,
               color=color, lw=2.3, label=fr"$r={ratio:g}$")
    b.plot(coordinate, local_probability(S), color="#19334A", lw=2, ls="--",
           label="小偏差解析极限")
    b.axvline(2/3, color="0.6", lw=1, ls=":")
    a.set(title="进动造成的相对相位积累", ylabel=r"$2(\Phi_r-\Phi_1)$（弧度）")
    b.set(title="轴的转动引起分支混合与相干相消",
          ylabel=r"$P_{\rm branch}/(r-1)^2$")
    a.text(.03, .04, "点线表示一阶解析式", transform=a.transAxes, fontsize=10, color="0.4")
    for ax in (a, b):
        ax.set(xlim=(0, 1), xlabel=r"参考角度进度 $\beta_0/(\pi/2)$")
        ax.legend(frameon=False, fontsize=10)
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(alpha=.16)
    for suffix in ("pdf", "png"):
        fig.savefig(ROOT/f"dynamic/figures/fixed_E_ratio_mechanism.{suffix}", dpi=180)
    plt.close(fig)
    np.savez_compressed(ROOT/"dynamic/data/fixed_E_ratio_mechanism.npz", **traces)
    (ROOT/"dynamic/data/fixed_E_ratio_mechanism.json").write_text(
        json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
