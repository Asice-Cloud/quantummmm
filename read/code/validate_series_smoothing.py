"""Validate ordered series and waveform response for smooth fast-QUAD endpoints.

Units: E1=hbar=1. No endpoint matching or compensation gates are added.
Series use nested cumulative quadrature, independently checked against a
direct Schrodinger ODE. Full-model checks evolve four many-body states in a
fixed parity sector, without intermediate projection.
"""

import argparse
import json
import math
import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_series_smoothing_mpl")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_simpson, quad, solve_ivp

from validate_endpoint_protocol import (
    DATA, FIGURES, I2, I4, X, Y, Z, SIGMA, J, K, QSTART,
    controls, frame, hamiltonian, norm2, path_scalars,
    phase_error, rotation,
)
from plot_parallel_transport_frame import configure_style


def integrate(values, s):
    return cumulative_simpson(values.real, x=s, axis=0, initial=0) + (
        1j*cumulative_simpson(values.imag, x=s, axis=0, initial=0)
        if np.iscomplexobj(values) else 0)


def adjoint(a):
    return a.conj().swapaxes(-1, -2)


def coefficients(a):
    return np.einsum("aij,...ji->...a", SIGMA, a).real/2


def axis_exp(axis, angle):
    angle = np.asarray(angle)
    return np.cos(angle)[..., None, None]*I2 - 1j*np.sin(angle)[..., None, None]*axis


class Smoothing:
    def __init__(self, ratio=1., delta=1/np.sqrt(99)):
        self.ratio, self.delta = ratio, delta
        self.action = quad(lambda u: path_scalars(u, ratio)[2]/path_scalars(u, ratio)[1],
                           0, 1, epsabs=2e-13, epsrel=2e-13)[0]
        self.T = self.action/(2*delta)
        self.n = np.array([delta, 0., 1.])/np.sqrt(1+delta**2)
        self.N = np.einsum("a,aij->ij", self.n, SIGMA)
        self.G = rotation(Y, np.arctan(delta)/2)
        self.rho_solution = solve_ivp(
            lambda s, u: [self.velocity(u[0])], (0, 1), [0.],
            method="DOP853", rtol=2e-13, atol=2e-15, dense_output=True)
        assert self.rho_solution.success
        assert abs(self.rho_solution.y[0, -1]-1) < 2e-11

    def velocity(self, u):
        _, eps, beta_u = path_scalars(u, self.ratio)
        return self.action*eps/beta_u

    def rho(self, s):
        return self.rho_solution.sol(s)[0]

    def position(self, s, kappa):
        s = np.asarray(s)
        return self.rho(s+kappa*(3*s*s-2*s**3-s))

    def scalars(self, s, kappa):
        u = self.position(s, kappa)
        q, eps, beta_u = path_scalars(u, self.ratio)
        beta = np.arctan2(u/q, self.ratio*(1-u))
        rate = 1-kappa+6*kappa*np.asarray(s)*(1-np.asarray(s))
        return u, q, eps, beta, beta_u, rate

    def generator(self, s, kappa):
        u = self.position(s, kappa)
        return self.T*(self.ratio*(1-u)[..., None, None]*Z
                       + (u/np.hypot(u, 1-u))[..., None, None]*Y)

    def reference(self, s):
        _, _, _, beta, _, _ = self.scalars(s, 0.)
        phi = np.sqrt(1+self.delta**2)/self.delta*beta
        return axis_exp(X, -beta/2) @ axis_exp(self.N, phi/2)

    def direct(self, kappa, s, tol=2e-12):
        solution = solve_ivp(
            lambda v, d: (-1j*self.generator(v, kappa)@d.reshape(2, 2)).ravel(),
            (0, 1), I2.ravel(), method="DOP853", dense_output=True,
            rtol=tol, atol=tol/100)
        assert solution.success
        return solution.sol(s).T.reshape(-1, 2, 2)

    def response(self, s):
        u = self.rho(s)
        xi = self.velocity(u)*(3*s*s-2*s**3-s)
        derivative = self.T*xi[:, None, None]*(
            -self.ratio*Z + ((1-u)/np.hypot(u, 1-u)**3)[:, None, None]*Y)
        d0 = self.reference(s)
        kernel = adjoint(d0)@derivative@d0
        return integrate(kernel, s), kernel

    def energy_reference(self, s, kappa):
        _, _, eps, beta, _, rate = self.scalars(s, kappa)
        chi = np.sqrt(1+self.delta**2)*self.T*integrate(eps, s)
        inner = axis_exp(self.N, chi)
        base = axis_exp(X, -beta/2)@inner
        delta_difference = self.delta*(rate-1)
        kernel = (self.T*eps*delta_difference)[:, None, None]*(adjoint(inner)@X@inner)
        return base, kernel


def dyson(base, kernel, direct, s, order=16):
    term = np.broadcast_to(I2, kernel.shape).copy()
    total = term.copy()
    mass = float(integrate(norm2(kernel), s)[-1])
    records = []
    for m in range(order+1):
        if m:
            term = integrate(-1j*kernel@term, s)
            total += term
        approximate = base@total
        records.append(dict(order=m, endpoint_error=float(norm2(approximate[-1]-direct[-1])),
                            peak_error=float(np.max(norm2(approximate-direct))),
                            tail_bound=math.exp(mass)*mass**(m+1)/math.factorial(m+1)))
    return dict(mass=mass, convergence=records), approximate


def original_series(model, kappa, direct, s, order=48):
    u = model.position(s, kappa)
    g = u/np.hypot(u, 1-u)
    p = integrate(1-u, s)
    kernel = model.T*g*np.exp(2j*model.T*model.ratio*p)
    term = np.ones(len(s), complex)
    cs = np.ones(len(s), complex)
    sn = np.zeros(len(s), complex)
    mass = float(model.T*integrate(abs(g), s)[-1])
    prefix = axis_exp(Z, model.T*model.ratio*p)
    records = []
    for m in range(1, order+1):
        term = integrate(kernel*term.conj(), s)
        if m%2:
            sn += (-1)**((m-1)//2)*term
        else:
            cs += (-1)**(m//2)*term
        w = np.empty((len(s), 2, 2), complex)
        w[:, 0, 0], w[:, 0, 1] = cs, -sn
        w[:, 1, 0], w[:, 1, 1] = sn.conj(), cs.conj()
        result = prefix@w
        if m%2 == 0:
            records.append(dict(order=m, endpoint_error=float(norm2(result[-1]-direct[-1])),
                                peak_error=float(np.max(norm2(result-direct))),
                                tail_bound=math.exp(mass)*mass**(m+1)/math.factorial(m+1)))
    return dict(mass=mass, convergence=records)


def observations(model, d, reference):
    error = adjoint(reference)@d
    in_branches = model.G.conj().T@error@model.G
    mixing = abs(in_branches[:, 1, 0])**2
    relative_phase = np.unwrap(np.angle(in_branches[:, 1, 1]/in_branches[:, 0, 0]))
    return mixing, relative_phase


def moving_branch_mixing(model, d, s, kappa):
    # Use the actual waveform's instantaneous frame, not the unperturbed
    # waveform at the same clock time. These frames coincide at the endpoints.
    beta = model.scalars(s, kappa)[3]
    branches = model.G.conj().T@adjoint(axis_exp(X, -beta/2))@d@model.G
    return abs(branches[:, 1, 0])**2


def full_cycle(model, kappa, C=100., tol=2e-11):
    # Preserve the existing slow first/third cosine segments. No endpoint loops.
    times = [np.pi/(8*(K-J)), model.T, 5*np.pi/4]
    current = QSTART[0].copy()
    d1 = rotation(Z, (J*model.ratio-K)*times[0])
    d2 = model.direct(kappa, np.array([1.]))[-1]
    d3 = rotation(Y, times[2])
    peak_ref = peak_spec = peak_mu = 0.
    minimum_gap = np.inf
    nfev = 0
    checkpoints = []
    for stage, duration in enumerate(times, 1):
        def position(s):
            return float(model.position(s, kappa)) if stage == 2 else (1-np.cos(np.pi*s))/2
        def full_h(s):
            u = position(s)
            return hamiltonian(controls(stage, u, C, model.ratio))
        def rhs(s, value):
            # Remove only the common reference ground energy, exactly.
            u = position(s)
            h = full_h(s)+C*np.hypot(u, 1-u)*I4
            return (-1j*duration*h@value.reshape(4, 2)).ravel()
        sol = solve_ivp(rhs, (0, 1), current.ravel(), method="DOP853",
                        dense_output=True, rtol=tol, atol=tol/100)
        assert sol.success
        grid = np.unique(np.r_[np.linspace(0, 1, 4001), sol.t])
        evolved = sol.sol(grid).T.reshape(-1, 4, 2)
        u = np.array([position(v) for v in grid])
        q = np.hypot(u, 1-u)
        frames = frame(stage, u)
        projected = adjoint(frames)@evolved
        ref_leak = norm2(evolved-frames@projected)**2
        energies, eigenvectors = np.linalg.eigh(np.array([full_h(v) for v in grid]))
        spectral_q = eigenvectors[:, :, :2]
        spec_leak = norm2(evolved-spectral_q@(adjoint(spectral_q)@evolved))**2
        if stage == 2:
            rate = 1-kappa+6*kappa*grid*(1-grid)
            uprime = model.velocity(u)*rate
        else:
            uprime = np.pi/2*np.sin(np.pi*grid)
        mu = abs(uprime)/(2*C*q**3*duration)
        peak_ref = max(peak_ref, float(max(ref_leak)))
        peak_spec = max(peak_spec, float(max(spec_leak)))
        peak_mu = max(peak_mu, float(max(mu)))
        minimum_gap = min(minimum_gap, float(min(energies[:, 2]-energies[:, 1])))
        current = evolved[-1]
        nfev += sol.nfev
        checkpoints.append(dict(stage=stage, leakage=float(ref_leak[-1])))
    target = d3@d2@d1
    final = frame(3, 1.).conj().T@current
    return dict(kappa=kappa, C_over_E1=C, T1=times[0], T2=times[1], T3=times[2],
                matrix_error=float(phase_error(final, target)),
                final_leakage=checkpoints[-1]["leakage"], peak_reference_occupation=peak_ref,
                peak_spectral_leakage=peak_spec, peak_mu=peak_mu, minimum_gap=minimum_gap,
                orthogonality_error=float(norm2(current.conj().T@current-I2)),
                nfev=nfev, checkpoints=checkpoints)


def plots(model, s, response, scan, convergence, full):
    configure_style()
    vectors = coefficients(response)
    parallel = vectors@model.n
    transverse = np.linalg.norm(vectors-parallel[:, None]*model.n, axis=1)
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.5), constrained_layout=True)
    for k in (0., .25, .5, 1.):
        axes[0, 0].plot(s, model.delta*(1-k+6*k*s*(1-s)), label=fr"$\kappa={k:g}$")
    axes[0, 0].set(title="时间安排：逐渐平滑端点", xlabel="$s=t/T_2$", ylabel=r"$\delta_\kappa(s)$")
    axes[0, 0].legend(fontsize=10)
    axes[0, 1].plot(s, 2*parallel, label=r"$2\ell_\parallel(s)$")
    axes[0, 1].plot(s, transverse, label=r"$|\boldsymbol{\ell}_\perp(s)|$")
    axes[0, 1].set(title="相对参考传播的累计响应", xlabel="$s$", ylabel="一阶响应系数")
    axes[0, 1].legend(fontsize=10)
    k = np.array([v["kappa"] for v in scan])
    phase = np.array([v["relative_phase"] for v in scan])
    probability = np.array([v["mixing"] for v in scan])
    axes[0, 2].plot(k, phase, "o-", ms=3, label="二维直接传播")
    axes[0, 2].plot(k, 2*k*parallel[-1], "--", label="一阶相位")
    axes[0, 2].set(title="末端相对相位改变量", xlabel=r"$\kappa$", ylabel=r"$\Delta\Phi_{\rm rel}$ (rad)")
    axes[0, 2].legend(fontsize=10)
    axes[1, 0].plot(k, probability, "o-", ms=3, label="二维直接传播")
    axes[1, 0].plot(k, k*k*transverse[-1]**2, "--", label=r"$\kappa^2|\ell_\perp|^2$")
    axes[1, 0].set(title="末端参考分支转移（非辅助泄漏）", xlabel=r"$\kappa$", ylabel="转移概率")
    axes[1, 0].legend(fontsize=10)
    for key, label in (("original", "原始级数"), ("fixed", "固定参考的偏离级数"),
                       ("energy", "保留实际能量的偏离级数")):
        rows = convergence[key]["convergence"]
        axes[1, 1].semilogy([v["order"] for v in rows],
                            [max(v["peak_error"], 1e-15) for v in rows], "o-", ms=3, label=label)
    axes[1, 1].set(title=r"完全平滑 $\kappa=1$：逐时矩阵误差", xlabel="截断阶数", ylabel=r"$\max_s\|D^{(M)}-D_{\rm ODE}\|_2$")
    axes[1, 1].legend(fontsize=9)
    axes[1, 2].semilogy([v["kappa"] for v in full], [v["final_leakage"] for v in full],
                        "o-", label="完整三段：末端泄漏")
    axes[1, 2].semilogy([v["kappa"] for v in full], [v["peak_spectral_leakage"] for v in full],
                        "s-", label="完整三段：瞬时谱泄漏峰值")
    axes[1, 2].set(title=r"物理误差单独检查：$C/E_1=100$", xlabel=r"$\kappa$", ylabel="概率")
    axes[1, 2].legend(fontsize=9)
    for ax in axes.flat:
        ax.grid(alpha=.2)
    fig.suptitle(r"级数验证：$E_1=\eta=1,\ \delta_0=1/\sqrt{99}$，固定三段时长", fontsize=17)
    FIGURES.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        fig.savefig(FIGURES/f"series_smoothing_validation.{suffix}", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid", type=int, default=8193)
    parser.add_argument("--plots-only", action="store_true")
    parser.add_argument("--reuse-full", action="store_true",
                        help="Reuse saved full-cycle checks for unchanged physical parameters")
    args = parser.parse_args()
    model = Smoothing()
    if args.plots_only:
        saved = json.loads((DATA/"series_smoothing_validation.json").read_text())
        with np.load(DATA/"series_smoothing_trace.npz") as trace:
            response = np.einsum("ta,aij->tij", trace["response"], SIGMA)
            plots(model, trace["s"], response, saved["scan"],
                  saved["series"]["1.0"], saved["full"])
        print("Regenerated PNG/PDF from saved validation results.")
        return
    s = np.linspace(0, 1, args.grid)
    d0 = model.reference(s)
    response, kernel = model.response(s)
    vectors = coefficients(response)
    parallel = vectors@model.n
    perpendicular = vectors-parallel[:, None]*model.n
    v = vectors[-1]
    size = np.linalg.norm(v)
    response_axis = response[-1]/size
    baseline_error = float(np.max(norm2(model.direct(0., s)-d0)))
    assert baseline_error < 3e-10
    fd_step = 1e-4
    fd = 1j*d0[-1].conj().T@(
        model.direct(fd_step, np.array([1.]))[-1]-model.direct(-fd_step, np.array([1.]))[-1])/(2*fd_step)
    fd_error = float(norm2(fd-response[-1]))
    assert fd_error < 1e-7
    result = dict(units="E1=hbar=1", ratio=model.ratio, delta=model.delta, T2=model.T,
                  grid=args.grid, baseline_error=baseline_error, derivative_check=fd_error,
                  response=dict(vector=v.tolist(), parallel=float(parallel[-1]),
                                transverse_norm=float(np.linalg.norm(perpendicular[-1])),
                                peak_parallel=float(max(abs(parallel))),
                                peak_transverse=float(max(np.linalg.norm(perpendicular, axis=1)))),
                  scan=[], series={}, full=[], full_refinement={})
    selected = {0., .01, .1, .25, .5, 1.}
    traces = dict(s=s, response=vectors)
    kappas = sorted(set(np.linspace(0, 1, 21)) | {1e-4, 1e-3, .003, .01, .03, .1, .25, .5, 1.})
    for kappa in kappas:
        direct = model.direct(kappa, s)
        mixing, phase = observations(model, direct, d0)
        prediction = d0[-1]@rotation(response_axis, kappa*size)
        row = dict(kappa=float(kappa), mixing=float(mixing[-1]), relative_phase=float(phase[-1]),
                   reference_mixing_peak=float(max(mixing)),
                   actual_frame_mixing_peak=float(max(moving_branch_mixing(model, direct, s, kappa))),
                   first_order_error=float(norm2(prediction-direct[-1])),
                   unitarity=float(np.max(norm2(adjoint(direct)@direct-I2))))
        result["scan"].append(row)
        if kappa in selected:
            delta_a = model.generator(s, kappa)-model.generator(s, 0.)
            fixed, _ = dyson(d0, adjoint(d0)@delta_a@d0, direct, s)
            base, energy_kernel = model.energy_reference(s, kappa)
            energy, _ = dyson(base, energy_kernel, direct, s, order=10)
            theta = 2*np.sqrt(1+model.delta**2)*model.T*integrate(model.scalars(s, kappa)[2], s)[-1]
            phi0 = np.pi/2*np.sqrt(1+model.delta**-2)
            residual = model.G.conj().T@base[-1].conj().T@direct[-1]@model.G
            residual_phase = float(np.angle(residual[1, 1]/residual[0, 0]))
            decomposition = dict(energy_phase_change=float(theta-phi0), residual_phase=residual_phase)
            assert abs(theta-phi0+residual_phase-phase[-1]) < 3e-10
            result["series"][str(kappa)] = dict(fixed=fixed, energy=energy, phase_decomposition=decomposition)
            assert energy["convergence"][-1]["peak_error"] < 5e-8
            assert fixed["convergence"][-1]["peak_error"] < 5e-8
            traces[f"mixing_{kappa:g}"] = mixing
            traces[f"actual_frame_mixing_{kappa:g}"] = moving_branch_mixing(model, direct, s, kappa)
            traces[f"phase_{kappa:g}"] = phase
    result["series"]["1.0"]["original"] = original_series(model, 1., model.direct(1., s), s)
    assert result["series"]["1.0"]["original"]["convergence"][-1]["peak_error"] < 5e-8
    scan_by_k = {row["kappa"]: row for row in result["scan"]}
    assert 90 < scan_by_k[.01]["first_order_error"]/scan_by_k[.001]["first_order_error"] < 110
    assert abs(scan_by_k[.001]["mixing"]/.001**2/np.linalg.norm(perpendicular[-1])**2-1) < .0002
    # One mesh refinement checks both the response integral and ordered quadratures.
    fine = np.linspace(0, 1, 2*args.grid-1)
    refined_response, _ = model.response(fine)
    fine_direct = model.direct(1., fine, tol=3e-13)
    fine_base, fine_kernel = model.energy_reference(fine, 1.)
    refined_series, _ = dyson(fine_base, fine_kernel, fine_direct, fine, order=8)
    result["quadrature_refinement"] = dict(
        grid=len(fine), response_change=float(norm2(refined_response[-1]-response[-1])),
        energy_series=refined_series)
    print(json.dumps({k: result[k] for k in ("T2", "baseline_error", "derivative_check", "response")}, indent=2), flush=True)
    if args.reuse_full:
        saved = json.loads((DATA/"series_smoothing_validation.json").read_text())
        for key in ("ratio", "delta", "T2"):
            assert np.isclose(saved[key], result[key], rtol=1e-13, atol=1e-14)
        assert all(v["C_over_E1"] == 100. for v in saved["full"])
        result["full"], result["full_refinement"] = saved["full"], saved["full_refinement"]
    else:
        for kappa in (0., .25, .5, .75, 1.):
            check = full_cycle(model, kappa)
            assert check["orthogonality_error"] < 2e-8
            result["full"].append(check)
            print("Full cycle", json.dumps(check), flush=True)
        refined = full_cycle(model, 1., tol=2e-12)
        result["full_refinement"] = dict(
            tolerance=2e-12, matrix_error_change=abs(refined["matrix_error"]-result["full"][-1]["matrix_error"]),
            final_leakage_change=abs(refined["final_leakage"]-result["full"][-1]["final_leakage"]))
    assert result["full_refinement"]["matrix_error_change"] < 2e-8
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA/"series_smoothing_validation.json").write_text(json.dumps(result, indent=2)+"\n")
    np.savez_compressed(DATA/"series_smoothing_trace.npz", **traces)
    plots(model, s, response, result["scan"], result["series"]["1.0"], result["full"])
    print("Saved series_smoothing_validation.json, trace, and PNG/PDF figure.", flush=True)


if __name__ == "__main__":
    main()
