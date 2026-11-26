"""Stage II with one fixed reference pulse. Energies in C, times in hbar/C."""

import csv
import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_ratio_mpl")

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from plot_gate_waveform_001 import DELTA, ETA, clock_rate
from plot_parallel_transport_frame import configure_style
from validate_endpoint_protocol import (
    DATA, FIGURES, F, I2, I4, X, Y, Z, controls, effective, frame, hamiltonian, rotation,
)


def propagate(rhs, end, initial, tolerance):
    sol = solve_ivp(rhs, (0, end), initial.ravel(), method="DOP853",
                    rtol=tolerance, atol=tolerance/100)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1].reshape(initial.shape)


def low_endpoint(energy_factor, tunnel_factor=1):
    def rhs(s, flat):
        generator = (tunnel_factor*np.cos(s)*Z + energy_factor*np.sin(s)*Y)/(2*DELTA)
        return (-1j*generator @ flat.reshape(2, 2)).ravel()

    return F.conj().T @ propagate(rhs, np.pi/2, I2, 2e-13)


def full_endpoint(energy_factor, tunnel_factor=1, tolerance=2e-11):
    # Independently evolve both input columns in the original Majorana model.
    q0, qf = frame(2, 0), frame(2, 1)
    eta, energy = tunnel_factor*ETA, energy_factor*ETA
    h0 = hamiltonian(controls(2, 0, 1, eta), actual_E=energy)
    dh = hamiltonian(controls(2, 1, 1, eta), actual_E=energy) - h0
    for u in (0, .29, .73, 1):
        q = frame(2, u)
        projected = q.conj().T @ (h0 + u*dh) @ q + np.hypot(u, 1-u)*I2
        np.testing.assert_allclose(projected, effective(2, u, eta, actual_E=energy),
                                   atol=3e-14, rtol=0)

    def rhs(u, flat):
        return (-1j*clock_rate(u)*(h0 + u*dh) @ flat.reshape(4, 2)).ravel()

    states = propagate(rhs, 1, q0, tolerance)
    np.testing.assert_allclose(states.conj().T @ states, I2, atol=2e-9, rtol=0)
    high = (I4 - qf @ qf.conj().T) @ states
    leakage = np.linalg.norm(high[:, 0])**2
    block = F.conj().T @ qf.conj().T @ states
    np.testing.assert_allclose(np.sum(abs(block[:, 0])**2) + leakage, 1,
                               atol=2e-9, rtol=0)
    return block, leakage


def observables(k, block):
    # Instantaneous precession basis in energy-frame coordinates at each end.
    gi = rotation(Y, np.arctan(DELTA*k)/2)
    gf = rotation(Y, np.arctan(DELTA/k**2)/2)
    branch = gf.conj().T @ block @ gi
    phase_product = block[0, 0]*block[1, 1].conj()
    return abs(block[1, 0])**2, abs(branch[1, 0])**2, phase_product


def phase_curve(products, reference):
    phase = -np.unwrap(np.angle(products))/2
    return phase - phase[reference]


def plot(k, mix, branch, phase, product_phase, samples, full_mix, full_phase, full_product_phase):
    configure_style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.15), layout="constrained")
    blue, orange = "#216699", "#BA542C"
    a.plot(k, 100*mix, color=blue, lw=2.4, label="固定输入与读出")
    a.plot(k, 100*branch, color=orange, ls="--", lw=2.2, label="瞬时进动轴两支")
    a.scatter(samples, 100*full_mix, facecolor="white", edgecolor=blue, s=23,
              zorder=4, label="四维模型 · 固定读出")
    a.set(title="固定弱耦合峰值时的末端转移", ylabel="转移概率（%）")
    b.plot(k, 2*phase, color=blue, lw=2.4, label=r"固定 $\eta$")
    b.plot(k, 2*product_phase, color="#087F70", lw=2.4, label=r"固定 $E_1\eta$")
    b.scatter(samples, 2*full_phase, facecolor="white", edgecolor=blue, s=23,
              zorder=4, label="四维传播")
    b.scatter(samples, 2*full_product_phase, facecolor="white", edgecolor="#087F70",
              s=23, zorder=4)
    near = np.linspace(.65, 1.35, 30)
    b.plot(near, 2*(15*np.sqrt(15)*np.pi/128)*(near-1), color=orange,
           ls="--", lw=2, label="校准点的一阶斜率")
    b.set(title="沿两种参数路径改变同一个比值", ylabel=r"对角通道相对相位变化 $\Delta\Phi$（弧度）")
    for ax in (a, b):
        ax.axvline(1, color="0.6", ls=":", lw=1)
        ax.grid(alpha=.16)
        ax.spines[["right", "top"]].set_visible(False)
        ax.set(xlabel=r"杂化能与弱耦合峰值之比 $k=E_1/\eta$", xlim=(.2, 4.05))
        ax.legend(frameon=False, fontsize=10, loc="upper right" if ax is a else "upper left")
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES/f"ratio_phase_mixing.{ext}", dpi=170)
    plt.close(fig)


def main():
    samples = np.array([.25, .5, .75, .85, .99, 1, 1.01, 1.15, 1.25, 1.5, 2, 2.5, 3, 3.5, 4])
    k = np.union1d(np.round(np.linspace(.25, 4, 301), 8), samples)
    low = np.array([low_endpoint(value) for value in k])
    np.testing.assert_allclose(low[k == 1][0], -I2, atol=2e-12, rtol=0)
    mix, branch, products = zip(*(observables(v, m) for v, m in zip(k, low)))
    mix, branch = np.array(mix), np.array(branch)
    center = np.flatnonzero(k == 1)[0]
    phase = phase_curve(products, center)
    assert np.max(abs(np.diff(2*phase))) < np.pi/2

    # Analytic tangent of the complete matrix, including the mixing amplitude.
    wx, wy, wz = 15*np.pi/128, -np.sqrt(15)/8, 15*np.sqrt(15)*np.pi/128
    step = 1e-5
    derivative = (low_endpoint(1+step) - low_endpoint(1-step))/(2*step)
    np.testing.assert_allclose(derivative, 1j*(wx*X + wy*Y + wz*Z), atol=6e-9, rtol=0)
    product_low = np.array([low_endpoint(np.sqrt(v), 1/np.sqrt(v)) for v in k])
    product_mix = abs(product_low[:, 1, 0])**2
    product_x = 2*(product_low[:, 0, 0].conj()*product_low[:, 1, 0]).real
    product_phase = phase_curve(product_low[:, 0, 0]*product_low[:, 1, 1].conj(), center)
    for a, b in ((.8, 1.7), (1.1, .9), (2, .5)):
        np.testing.assert_allclose(low_endpoint(a, b).T, low_endpoint(b, a),
                                   atol=2e-12, rtol=0)
    tangent = (low_endpoint(np.exp(step/2), np.exp(-step/2)) -
               low_endpoint(np.exp(-step/2), np.exp(step/2)))/(2*step)
    np.testing.assert_allclose(tangent, 1j*wy*Y, atol=6e-9, rtol=0)
    for sign in (-1, 1):
        offset = sign*step
        pm, pb, _ = observables(1+offset, low_endpoint(1+offset))
        np.testing.assert_allclose([pm/offset**2, pb/offset**2],
                                   [wx**2 + wy**2, 15/1024], rtol=6e-5)

    checked = [full_endpoint(v) for v in samples]
    full_mix, full_branch, fp = zip(*(observables(v, m) for v, (m, _) in zip(samples, checked)))
    selected = np.searchsorted(k, samples)
    full_center = np.flatnonzero(samples == 1)[0]
    full_phase = phase_curve(fp, full_center)
    product_checked = [full_endpoint(np.sqrt(v), 1/np.sqrt(v)) for v in samples]
    product_blocks = np.array([m for m, _ in product_checked])
    full_product_mix = abs(product_blocks[:, 1, 0])**2
    full_product_x = 2*(product_blocks[:, 0, 0].conj()*product_blocks[:, 1, 0]).real
    full_product_phase = phase_curve(product_blocks[:, 0, 0]*product_blocks[:, 1, 1].conj(),
                                     full_center)
    for dense, sparse in ((phase, full_phase), (product_phase, full_product_phase)):
        assert max(abs(np.diff(2*dense[selected]))) < .8*np.pi
        assert max(abs(2*(dense[selected]-sparse))) < .02
    leakage = [leak for _, leak in checked]
    for v in (1, 1.01, 4):
        matrix, leak = checked[np.flatnonzero(samples == v)[0]]
        fine, fine_leak = full_endpoint(v, tolerance=9e-13)
        np.testing.assert_allclose(matrix, fine, atol=1.5e-9, rtol=0)
        np.testing.assert_allclose(leak, fine_leak, atol=5e-12, rtol=0)
    with (DATA/"ratio_phase_mixing.csv").open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["k", "P_fixed_low", "P_branch_low", "half_phase_low_rad",
                      "P_fixed_full", "P_branch_full", "half_phase_full_rad", "P_aux_full_plusZ",
                      "product_P_fixed_low", "product_half_phase_low_rad",
                      "product_X_low", "product_P_fixed_full", "product_half_phase_full_rad",
                      "product_P_aux_full_plusZ", "product_X_full_raw"])
        full_rows = dict(zip(samples, zip(full_mix, full_branch, full_phase, leakage)))
        product_rows = dict(zip(samples, zip(full_product_mix, full_product_phase,
                                             [leak for _, leak in product_checked], full_product_x)))
        for i, v in enumerate(k):
            out.writerow([v, mix[i], branch[i], phase[i], *full_rows.get(v, ("",)*4),
                          product_mix[i], product_phase[i], product_x[i],
                          *product_rows.get(v, ("",)*4)])
    plot(k, mix, branch, phase, product_phase, samples, np.array(full_mix), full_phase,
         full_product_phase)
    print("T2, local coefficients (half-phase, P_fixed):",
          quad(clock_rate, 0, 1)[0], wz, wx**2 + wy**2)
    def threshold(v):
        return abs(low_endpoint(v)[1, 0])**2 - .01
    print("1% crossings adjacent to calibration:", brentq(threshold, .5, 1),
          brentq(threshold, 1, 1.5))
    print("max sampled |P_fixed diff|, |relative phase diff|:",
          max(abs(np.asarray(full_mix)-mix[selected])), max(2*abs(full_phase-phase[selected])))
    print("k, P_fixed_low, P_fixed_full, P_branch_low, relative_phase_low, P_aux_full")
    print(np.column_stack([samples, mix[selected], full_mix, branch[selected], 2*phase[selected], leakage]))


if __name__ == "__main__":
    main()
