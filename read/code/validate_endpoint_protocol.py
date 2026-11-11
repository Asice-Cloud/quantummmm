"""Validate finite endpoint loops using independent low/full Schrödinger ODEs.

Energy unit: nominal E1; time unit: hbar/E1. Five active Majoranas plus a
spectator are represented in a fixed even-parity four-dimensional space.
No low-energy projection is made in the full dynamics. Both logical input
columns are propagated, so diagnostics do not depend on a chosen input state.
"""

import argparse
import json
import os
from pathlib import Path
import time

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_endpoint_validation_mpl")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import ellipe, ellipk

from plot_parallel_transport_frame import configure_style

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "dynamic" / "data"
FIGURES = ROOT / "dynamic" / "figures"
I2, I4 = np.eye(2, dtype=complex), np.eye(4, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1., -1.]).astype(complex)
SIGMA = np.array([X, Y, Z])
J, K = ellipe(.5)/np.pi, ellipk(.5)/np.pi
F = (I2 + 1j*X)/np.sqrt(2)
DELTA_H = 1/np.sqrt(3)
T1 = np.pi/(8*(K-J))
T3 = np.pi/4


def rotation(axis, angle):
    return np.cos(angle)*I2 - 1j*np.sin(angle)*axis


def make_representation():
    kron = lambda a, b, c: np.kron(np.kron(a, b), c)
    gamma = {"1": kron(X, I2, I2), "2": kron(Y, I2, I2),
             "3": kron(Z, X, I2), "4": kron(Z, Y, I2),
             "a": kron(Z, Z, X), "b": kron(Z, Z, Y)}
    even = [0, 3, 5, 6]
    pair = {(a, b): (ga @ gb)[np.ix_(even, even)]
            for a, ga in gamma.items() for b, gb in gamma.items()}
    aux = 1j*pair["a", "b"]
    lx, ly, lz = (-1j*pair["2", "3"], -1j*pair["3", "1"], -1j*pair["1", "2"])
    _, eigvec = np.linalg.eigh(aux - .1*lz)
    plus = eigvec[:, 0]
    q0 = np.column_stack((plus, lx @ plus))
    for physical, logical in zip((lx, ly, lz), SIGMA):
        np.testing.assert_allclose(q0.conj().T @ physical @ q0, logical, atol=1e-14)
    np.testing.assert_allclose(aux @ q0, -q0, atol=1e-14)
    generators = (pair["2", "b"], -pair["3", "2"], -pair["b", "3"])
    starts = [q0]
    for generator in generators[:2]:
        starts.append((I4 + generator)/np.sqrt(2) @ starts[-1])
    qfinal = (I4 + generators[2])/np.sqrt(2) @ starts[-1]
    np.testing.assert_allclose(q0.conj().T @ qfinal, F, atol=1e-14)
    return pair, generators, starts


PAIR, GENERATORS, QSTART = make_representation()


def frame(stage, u):
    u = np.asarray(u)
    angle = np.arctan2(u, 1-u)
    operator = (np.cos(angle/2)[..., None, None]*I4
                + np.sin(angle/2)[..., None, None]*GENERATORS[stage-1])
    return operator @ QSTART[stage-1]


def controls(stage, u, C, ratio):
    if stage == 1:
        return np.array([C*(1-u), C*u, 0., ratio*u])
    if stage == 2:
        return np.array([0., C*(1-u), C*u, ratio*(1-u)])
    return np.array([C*u, 0., C*(1-u), 0.])


def hamiltonian(control, actual_E=1., eta_factor=1.):
    d, u2, u3, u1 = control
    return 1j*(d*PAIR["a", "b"] + u2*PAIR["a", "2"]
               - u3*PAIR["a", "3"] + eta_factor*u1*PAIR["1", "b"]
               + actual_E*PAIR["1", "2"])


def effective(stage, u, ratio, actual_E=1., eta_factor=1.):
    q = np.hypot(u, 1-u)
    if stage == 1:
        return (eta_factor*ratio*u*u-actual_E*(1-u))/q*Z
    if stage == 2:
        return eta_factor*ratio*(1-u)*Z + actual_E*u/q*Y
    return actual_E*Y


def path_scalars(u, ratio):
    q = np.hypot(u, 1-u)
    epsilon = np.hypot(ratio*(1-u), u/q)
    beta_u = ratio*((1-u)**2/q**3 + u/q)/epsilon**2
    return q, epsilon, beta_u


def norm2(matrix):
    return np.linalg.svd(matrix, compute_uv=False)[..., 0]


def phase_error(actual, target):
    # Trace phase minimizes Frobenius distance, not necessarily spectral norm.
    # Report the spectral norm after this specified phase alignment.
    overlap = np.einsum("...ij,...ij->...", target.conj(), actual)
    phase = np.angle(overlap)
    return norm2(actual*np.exp(-1j*phase)[..., None, None]-target)


class Protocol:
    def __init__(self, C=30., ratio=1., delta=DELTA_H, tolerance=2e-10,
                 actual_E=1., eta_factor=1., clock_factor=1., density=1,
                 helper_index=0, first_duration=T1, third_duration=T3):
        self.C, self.ratio, self.delta = C, ratio, delta
        if helper_index < 0 or int(helper_index) != helper_index:
            raise ValueError("helper_index must be a nonnegative integer")
        self.helper_index = int(helper_index)
        self.delta_h = 1/np.sqrt(4*(2*self.helper_index+1)**2-1)
        self.theta_h = np.arctan(self.delta_h)
        self.T1, self.T3 = first_duration, third_duration
        self.tolerance = tolerance
        self.actual_E, self.eta_factor, self.clock_factor = actual_E, eta_factor, clock_factor
        self.density = density
        self.theta = np.arctan(delta)
        mixing = np.sin(self.theta/2)/np.sin(2*self.theta_h)
        if mixing > 1+1e-14:
            raise ValueError("Helper tilt is too small for this single-loop target")
        self.ah = np.arccos(min(1., mixing))
        self.bh = np.angle(-np.cos(2*self.theta_h)*np.cos(self.ah)+1j*np.sin(self.ah))/2
        self.action = quad(lambda u: path_scalars(u, ratio)[2]/path_scalars(u, ratio)[1],
                           0, 1, epsabs=2e-12, epsrel=2e-12)[0]
        self.Th = self.action/(2*self.delta_h)
        self.T2 = self.action/(2*delta)
        self.cache = {}

    def definition(self, name):
        if name in ("I", "III"):
            stage = 1 if name == "I" else 3
            duration = self.T1 if stage == 1 else self.T3
            return stage, lambda s: (1-np.cos(np.pi*s))/2, lambda s: duration
        if name.startswith("hold"):
            endpoint = 0 if name[4] == "z" else 1
            angle = self.ah if name[-1] == "a" else self.bh
            duration = angle/(self.ratio if endpoint == 0 else 1.)
            return 2, lambda s: float(endpoint), lambda s: duration
        backwards = name == "back"
        delta = self.delta if name == "main" else self.delta_h
        position = (lambda s: 1-s) if backwards else (lambda s: s)
        def dt(s):
            _, eps, beta_u = path_scalars(position(s), self.ratio)
            return beta_u/(2*delta*eps)
        return 2, position, dt

    def expected(self, name):
        if name == "I":
            return rotation(Z, (J*self.ratio-K)*self.T1)
        if name == "III":
            return rotation(Y, self.T3)
        if name.startswith("hold"):
            return rotation(Z if name[4] == "z" else Y,
                            self.ah if name[-1] == "a" else self.bh)
        delta = self.delta if name == "main" else self.delta_h
        backwards = name == "back"
        axis = ((-delta if backwards else delta)*X + Z)/np.sqrt(1+delta*delta)
        phi = np.pi/2*np.sqrt(1+delta**-2)
        inner = rotation(axis, phi/2)
        return inner @ F.conj().T if backwards else F @ inner

    def primitive(self, name):
        # Main and auxiliary forward paths coincide at this particular delta.
        cache_key = "go" if name == "main" and self.delta == self.delta_h else name
        if cache_key in self.cache:
            return self.cache[cache_key]
        stage, position, dt = self.definition(name)
        def hfull(s):
            return hamiltonian(controls(stage, position(s), self.C, self.ratio),
                               self.actual_E, self.eta_factor)
        def hlow(s):
            return effective(stage, position(s), self.ratio,
                             self.actual_E, self.eta_factor)
        # Check the embedding directly against the original Majorana Hamiltonian.
        projection_residual = 0.
        for s in (0., .271, .681, 1.):
            u = position(s)
            q = frame(stage, u)
            R = self.C*np.hypot(u, 1-u)
            residual = q.conj().T @ hfull(s) @ q + R*I2 - hlow(s)
            projection_residual = max(projection_residual, float(norm2(residual)))
        assert projection_residual < 2e-11
        if name.startswith("hold"):
            duration = dt(0)*self.clock_factor
            eigen, vectors = np.linalg.eigh(hfull(0))
            count = max(161, int(np.ceil(12*self.density*max(abs(eigen))*duration)))
            sgrid = np.linspace(0, 1, count)
            U = (vectors[None, :, :]*np.exp(-1j*sgrid[:, None]*duration*eigen)[..., None, :]) @ vectors.conj().T
            eigen2, vectors2 = np.linalg.eigh(hlow(0))
            D = (vectors2[None, :, :]*np.exp(-1j*sgrid[:, None]*duration*eigen2)[..., None, :]) @ vectors2.conj().T
            times = duration*sgrid
            nfev = 0
        else:
            def rhs(s, state):
                rate = dt(s)*self.clock_factor
                return np.r_[(-1j*rate*hfull(s) @ state[:16].reshape(4, 4)).ravel(), rate]
            initial = np.r_[I4.ravel(), 0j]
            sol = solve_ivp(rhs, (0, 1), initial, method="DOP853", dense_output=True,
                            rtol=self.tolerance, atol=self.tolerance/100)
            if not sol.success:
                raise RuntimeError(sol.message)
            def low_rhs(s, state):
                return (-1j*dt(s)*self.clock_factor*hlow(s) @ state.reshape(2, 2)).ravel()
            low = solve_ivp(low_rhs, (0, 1), I2.ravel(), method="DOP853", dense_output=True,
                            rtol=min(self.tolerance, 2e-12), atol=min(self.tolerance/100, 2e-14))
            if not low.success:
                raise RuntimeError(low.message)
            extras = [sol.t[:-1] + (sol.t[1:]-sol.t[:-1])*k/(2*self.density)
                      for k in range(1, 2*self.density)]
            sgrid = np.unique(np.r_[sol.t, *extras, np.linspace(0, 1, 201)])
            values = sol.sol(sgrid).T
            U, times = values[:, :16].reshape(-1, 4, 4), values[:, 16].real
            D = low.sol(sgrid).T.reshape(-1, 2, 2)
            nfev = sol.nfev
        positions = np.array([position(s) for s in sgrid])
        Q = frame(stage, positions)
        control = np.array([controls(stage, u, self.C, self.ratio) for u in positions])
        H = np.array([hfull(s) for s in sgrid])
        energy, vectors = np.linalg.eigh(H)
        spectral_Q = vectors[:, :, :2]
        gap = energy[:, 2]-energy[:, 1]
        if name.startswith("hold"):
            speed = np.zeros(len(sgrid))
        elif stage == 2:
            qvalues = np.hypot(positions, 1-positions)
            rates = np.array([dt(s)*self.clock_factor for s in sgrid])
            speed = 1/(2*self.C*qvalues**3*rates)
        else:
            uprime = np.pi/2*np.sin(np.pi*sgrid)
            qvalues = np.hypot(positions, 1-positions)
            speed = abs(uprime)/(2*self.C*qvalues**3*dt(0)*self.clock_factor)
        primitive = dict(U=U, D=D, Q=Q, spectral_Q=spectral_Q, t=times,
                         controls=control, speed=speed, gap=gap, nfev=nfev,
                         projection_residual=projection_residual,
                         low_error=float(norm2(D[-1]-self.expected(name))),
                         unitarity=float(norm2(U[-1].conj().T @ U[-1]-I4)))
        self.cache[cache_key] = primitive
        return primitive

    def sequence(self, loops=True):
        if not loops:
            return ["I", "main", "III"]
        return ["I", "holdzb", "go", "holdya", "back", "holdzb", "main",
                "holdyb", "back", "holdza", "go", "holdyb", "III"]

    def target(self, loops=True):
        nominal_phase = ((J*self.ratio-K)*self.T1
                         + np.pi/4*np.sqrt(1+self.delta**-2) + self.T3)
        return F @ rotation(Z, nominal_phase) if loops else (
            self.expected("III") @ self.expected("main") @ self.expected("I"))

    def evaluate(self, loops=True, store_trace=False):
        current_U, current_D = I4.copy(), I2.copy()
        time_offset = 0.
        records = []
        checkpoints = []
        q0 = QSTART[0]
        continuity, linkage = 0., 0.
        previous_control = None
        for name in self.sequence(loops):
            p = self.primitive(name)
            U = p["U"] @ current_U
            D = p["D"] @ current_D
            evolved = U @ q0
            M = p["Q"].conj().transpose(0, 2, 1) @ evolved
            outside = evolved-p["Q"] @ M
            leak_ref = norm2(outside)**2
            spectral_q = p["spectral_Q"]
            spectral_block = spectral_q.conj().transpose(0, 2, 1) @ evolved
            leak_spec = norm2(evolved-spectral_q @ spectral_block)**2
            matrix_error = phase_error(M, D)
            plus = np.ones(2, dtype=complex)/np.sqrt(2)
            cfull, clow = M @ plus, D @ plus
            bfull = np.real(np.einsum("ti,aij,tj->ta", cfull.conj(), SIGMA, cfull))
            blow = np.real(np.einsum("ti,aij,tj->ta", clow.conj(), SIGMA, clow))
            if previous_control is not None:
                continuity = max(continuity, float(np.max(abs(previous_control-p["controls"][0]))))
            previous_control = p["controls"][-1]
            linkage = max(linkage, float(np.max(abs(p["controls"][:, 3]
                                                 -self.ratio/self.C*p["controls"][:, 1]))))
            record = dict(t=p["t"]+time_offset, controls=p["controls"],
                          leak_ref=leak_ref, leak_spec=leak_spec, matrix_error=matrix_error,
                          bloch_full=bfull, bloch_low=blow, speed=p["speed"], gap=p["gap"])
            records.append(record)
            time_offset += p["t"][-1]
            current_U, current_D = U[-1], D[-1]
            checkpoints.append(dict(name=name, end_time=float(time_offset),
                                    matrix_error=float(matrix_error[-1]),
                                    leakage=float(leak_ref[-1])))
        trace = {k: np.concatenate([r[k] for r in records]) for k in records[0]}
        target = self.target(loops)
        final_M = frame(3, 1.).conj().T @ current_U @ q0
        common_phase = np.angle(np.trace(target.conj().T @ final_M))
        embedding_error = norm2(np.exp(-1j*common_phase)*current_U @ q0
                                -frame(3, 1.) @ target)
        result = dict(C_over_E1=self.C, eta_over_E1=self.ratio, delta=self.delta,
                      helper_index=self.helper_index, delta_h=self.delta_h,
                      first_duration=float(self.T1), third_duration=float(self.T3),
                      actual_E_factor=self.actual_E, actual_eta_factor=self.eta_factor,
                      actual_clock_factor=self.clock_factor, loops=loops,
                      duration=float(time_offset), ah=float(self.ah), bh=float(self.bh),
                      Th=float(self.Th), T2=float(self.T2),
                      matrix_error=float(phase_error(final_M, target)),
                      embedding_error=float(embedding_error),
                      projection_matrix_error=float(trace["matrix_error"][-1]),
                      low_target_error=float(phase_error(current_D, target)),
                      final_leakage=float(trace["leak_ref"][-1]),
                      peak_reference_occupation=float(np.max(trace["leak_ref"])),
                      peak_spectral_leakage=float(np.max(trace["leak_spec"])),
                      peak_speed_scale=float(np.max(trace["speed"])),
                      minimum_full_aux_gap=float(np.min(trace["gap"])),
                      control_jump=continuity, linkage_residual=linkage,
                      full_unitarity_error=float(norm2(current_U.conj().T @ current_U-I4)),
                      low_unitarity_error=float(norm2(current_D.conj().T @ current_D-I2)),
                      nfev=sum(p["nfev"] for p in self.cache.values()),
                      diagnostic_samples=len(trace["t"]), checkpoints=checkpoints,
                      full_projected_matrix_real=final_M.real.tolist(),
                      full_projected_matrix_imag=final_M.imag.tolist())
        assert continuity < 1e-12 and linkage < 1e-12
        assert result["full_unitarity_error"] < max(1e-7, 3000*self.tolerance)
        if self.actual_E == self.eta_factor == self.clock_factor == 1.:
            assert result["low_target_error"] < 1e-8
        return result, trace if store_trace else None, current_U


def plot_dynamics(trace, nominal):
    configure_style()
    fig, axes = plt.subplots(3, 1, figsize=(14, 11), sharex=True,
                             gridspec_kw={"height_ratios": [1, 1.1, 1.2]})
    t = trace["t"]
    C, ratio = nominal["C_over_E1"], nominal["eta_over_E1"]
    colors = ("#2374BC", "#009B89", "#DC6846")
    for col, label, color in zip((0, 1, 2), (r"$d/C$", r"$u_2/C=u_1/\eta$", r"$u_3/C$"), colors):
        axes[0].plot(t, trace["controls"][:, col]/C, label=label, color=color, lw=1.8)
    axes[0].set_ylabel("归一化控制")
    axes[0].legend(ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.04), frameon=False)
    for k, color in enumerate(colors):
        axes[1].plot(t, trace["bloch_full"][:, k], color=color, lw=1.5, label=(r"$r_x$", r"$r_y$", r"$r_z$")[k])
        axes[1].plot(t, trace["bloch_low"][:, k], color=color, lw=1.2, ls="--")
    axes[1].set_ylabel("投影后的配对关联")
    axes[1].legend(ncol=3, loc="upper right")
    axes[1].set_title(r"初态 $|+X\rangle$：实线为完整模型，虚线为低能模型；未归一化投影态", fontsize=12, loc="left")
    for key, label, color, style in (
        ("matrix_error", r"矩阵误差 $d_M(t)$", colors[0], "-"),
        ("leak_spec", "谱高能占据（最坏初态）", colors[2], "-"),
        ("leak_ref", "参考辅助占据（最坏初态）", colors[1], "--")):
        axes[2].semilogy(t, np.maximum(trace[key], 1e-12), label=label, color=color, ls=style, lw=1.4)
    axes[2].set_ylim(1e-7, 1)
    axes[2].set_ylabel("无量纲误差 / 概率")
    axes[2].set_xlabel(r"物理时间 $E_1 t/\hbar$")
    axes[2].legend(loc="lower right", fontsize=10)
    edges = [0]+[c["end_time"] for c in nominal["checkpoints"]]
    regions = [(edges[0], edges[1], "第一段"), (edges[1], edges[6], "入口复合操作"),
               (edges[6], edges[7], "主第二段"), (edges[7], edges[12], "出口复合操作"),
               (edges[12], edges[13], "第三段")]
    for start, end, label in regions:
        axes[0].text((start+end)/2, 1.08, label, ha="center", fontsize=10)
        for ax in axes:
            ax.axvline(end, color="#91A6B7", lw=.8, ls=":")
    for ax in axes:
        ax.grid(alpha=.15)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(0, t[-1])
    axes[0].set_ylim(-.05, 1.23)
    fig.suptitle(r"有限往返协议：原哈密顿量验证  ($E_1=\eta$, $C/E_1=30$)", fontsize=19)
    fig.text(.05, .015, "完整固定宇称 4×4 演化保留全部五个活动 Majorana；参考辅助占据含静态投影失配。峰值为时间采样结果。", fontsize=10)
    fig.tight_layout(rect=(0, .035, 1, .96))
    for extension in ("png", "pdf", "svg"):
        fig.savefig(FIGURES/f"endpoint_protocol_dynamics.{extension}", dpi=170)
    plt.close(fig)


def plot_scans(report):
    configure_style()
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    for ax, rows, key, xlabel, title in (
        (axes[0], report["strength_scan"], "C_over_E1", r"$C/E_1$", r"增强尺度分离，保持 $\eta/E_1=1$"),
        (axes[1], report["ratio_scan"], "eta_over_E1", r"$\eta/E_1$", r"改变耦合比例，保持 $C/E_1=30$")):
        values = [r[key] for r in rows]
        for metric, label, color, marker in (
            ("matrix_error", "末端矩阵误差", "#2374BC", "o"),
            ("final_leakage", "末端最坏泄漏概率", "#009B89", "s"),
            ("peak_spectral_leakage", "全程采样最大谱高能占据", "#DC6846", "^")):
            ax.loglog(values, [r[metric] for r in rows], marker=marker, color=color, label=label)
        ax.set(xlabel=xlabel, title=title)
        ax.grid(alpha=.2, which="both")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("矩阵误差 / 概率")
    axes[1].legend(fontsize=10)
    fig.suptitle("协议在完整模型中的适用范围：抽样验证", fontsize=18)
    fig.text(.05, .025, "所有点均用同一构造；未拟合参数或优化波形。连线仅连接采样点，不是全参数域误差保证。", fontsize=10)
    fig.tight_layout(rect=(0, .06, 1, .94))
    for extension in ("png", "pdf", "svg"):
        fig.savefig(FIGURES/f"endpoint_protocol_validation.{extension}", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nominal-only", action="store_true")
    args = parser.parse_args()
    DATA.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    report = {"normalization": "H=i*coupling*gamma_i*gamma_j; {gamma_i,gamma_j}=2 delta_ij; hbar=1",
              "method": "DOP853 full 4x4 and independent projected 2x2 ODE; holds exact diagonalization",
              "units": "E1=1; t in hbar/E1; physical reference E1=.01 meV, C=.3 meV",
              "T1": float(T1), "T3": float(T3), "rtol": 2e-10, "atol": 2e-12,
              "strength_scan": [], "ratio_scan": [], "sensitivity": []}
    def save():
        (DATA/"endpoint_protocol_validation.json").write_text(json.dumps(report, indent=2)+"\n")
    def log(label, result):
        print(f"{label}: dM={result['matrix_error']:.6g}, Lf={result['final_leakage']:.6g}, "
              f"Lmax={result['peak_spectral_leakage']:.6g}, "
              f"T={result['duration']:.6g}; elapsed={time.monotonic()-start:.1f}s", flush=True)
    nominal_protocol = Protocol()
    nominal, trace, nominal_U = nominal_protocol.evaluate(store_trace=True)
    report["nominal"] = nominal
    low = lambda name: nominal_protocol.primitive(name)["D"][-1]
    kin = low("holdzb") @ low("back") @ low("holdya") @ low("go") @ low("holdzb")
    kout = low("holdyb") @ low("go") @ low("holdza") @ low("back") @ low("holdyb")
    report["low_loop_checks"] = {
        "input_operator_error": float(norm2(kin-rotation(Y, nominal_protocol.theta/2))),
        "output_operator_error": float(norm2(kout-rotation(Z, nominal_protocol.theta/2))),
        "largest_primitive_error": max(p["low_error"] for p in nominal_protocol.cache.values())}
    assert max(report["low_loop_checks"].values()) < 1e-8
    standard, _, _ = nominal_protocol.evaluate(loops=False)
    report["standard_reference"] = standard
    log("nominal loops", nominal)
    log("standard, compared with its own low-energy target", standard)
    np.savez_compressed(DATA/"endpoint_protocol_trace.npz", **trace)
    save()
    plot_dynamics(trace, nominal)
    if args.nominal_only:
        return
    for C in (10., 20., 30., 60., 100., 300.):
        row = nominal if C == 30 else Protocol(C=C).evaluate()[0]
        report["strength_scan"].append(row)
        log(f"strength C/E={C:g}", row)
        save()
    for ratio in (.1, .3, 1., 3., 10.):
        case = nominal_protocol if ratio == 1 else Protocol(ratio=ratio)
        row = nominal if ratio == 1 else case.evaluate()[0]
        standard_row = standard if ratio == 1 else case.evaluate(loops=False)[0]
        row["standard_reference"] = {
            key: standard_row[key] for key in ("matrix_error", "final_leakage",
                "peak_spectral_leakage", "duration", "peak_speed_scale")}
        report["ratio_scan"].append(row)
        log(f"ratio eta/E={ratio:g}", row)
        save()
    for label, settings in (("E1 +1%", {"actual_E": 1.01}),
                            ("eta +1%", {"eta_factor": 1.01}),
                            ("all durations +1%", {"clock_factor": 1.01})):
        row = Protocol(**settings).evaluate()[0]
        row["perturbation"] = label
        report["sensitivity"].append(row)
        log(label, row)
        save()
    # Tighten the solver and diagnostic grid at the useful point and both
    # extreme-ratio failure points; the latter include accumulated excursions.
    report["convergence"] = []
    for ratio in (.1, 1., 10.):
        fine, _, fine_U = Protocol(ratio=ratio, tolerance=2e-12, density=2).evaluate()
        coarse = next(r for r in report["ratio_scan"] if r["eta_over_E1"] == ratio)
        comparison = dict(ratio=ratio, fine_rtol=2e-12,
                          endpoint_metric_change=abs(fine["matrix_error"]-coarse["matrix_error"]),
                          leakage_change=abs(fine["final_leakage"]-coarse["final_leakage"]),
                          sampled_peak_change=abs(fine["peak_spectral_leakage"]-coarse["peak_spectral_leakage"]),
                          fine_unitarity_error=fine["full_unitarity_error"])
        if ratio == 1:
            comparison["full_U_difference"] = float(norm2(fine_U-nominal_U))
        report["convergence"].append(comparison)
        log(f"refined ratio={ratio:g}", fine)
        save()
    # Another main fast-QUAD angle checks that the construction is not a half-cycle accident.
    alternate = Protocol(delta=1/np.sqrt(15)).evaluate()[0]
    report["alternate_main_delta"] = alternate
    log("main delta=1/sqrt(15)", alternate)
    report["elapsed_seconds"] = time.monotonic()-start
    save()
    plot_scans(report)
    print(DATA/"endpoint_protocol_validation.json", flush=True)


if __name__ == "__main__":
    main()
