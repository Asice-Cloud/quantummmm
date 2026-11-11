"""Design a calibrated phase protocol with one extra retracing loop.

Allowed controls only: the original linked path, three smooth stage-II
traversals (forward/back/forward), and two positive endpoint holds. Stage III
is a cosine sweep of duration 3*pi/4. The target is the complete dynamical
matrix D=exp(-i Gamma Z), so the physical braid remains B D.

The forward propagator used in the design comes from ordered quadrature.
Independent low-energy/full Majorana ODEs validate the resulting schedule.
"""

import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

from validate_series_smoothing import Smoothing, integrate
from validate_endpoint_protocol import (
    DATA, I2, X, Y, Z, F, QSTART, J, K, Protocol, T1,
    controls, effective, hamiltonian, norm2, phase_error, rotation,
)


def ordered_forward(model, count=8193, order=12):
    s = np.linspace(0, 1, count)
    base, kernel = model.energy_reference(s, 1.)
    term = np.broadcast_to(I2, kernel.shape).copy()
    total = term.copy()
    for _ in range(order):
        term = integrate(-1j*kernel@term, s)
        total += term
    return (base@total)[-1], float(integrate(norm2(kernel), s)[-1])


def design():
    model = Smoothing(delta=7/20)
    forward, mass = ordered_forward(model)
    backward = X@forward.conj().T@X
    d1 = rotation(Z, (J-K)*T1)
    d3 = rotation(Y, 3*np.pi/4)
    def product(v):
        a, b = v
        return d3@forward@rotation(Z, a)@backward@rotation(Y, b)@forward@d1
    def residual(v):
        z = product(v)[1, 0]
        return np.array([z.real, z.imag])
    # Local two-variable synthesis, not a global time-optimal search.
    solution = root(residual, [2.1, 1.45], tol=1e-11)
    assert solution.success and np.linalg.norm(residual(solution.x)) < 1e-11
    assert np.all((solution.x > 0) & (solution.x < np.pi))
    gamma = float(-np.angle(product(solution.x)[0, 0]))
    return model, forward, backward, solution.x, gamma, dict(
        delta=7/20, series_order=12, grid=8193, series_mass=mass,
        root_residual=float(np.linalg.norm(residual(solution.x))),
        a_Z=float(solution.x[0]), b_Y=float(solution.x[1]), gamma0=gamma,
        low_series_target_error=float(norm2(product(solution.x)-rotation(Z, gamma))))


class PhaseProtocol(Protocol):
    def __init__(self, model, forward, backward, angles, gamma, tolerance=2e-10, density=1):
        super().__init__(C=100., ratio=1., delta=7/20,
                         first_duration=T1, third_duration=3*np.pi/4,
                         tolerance=tolerance, density=density)
        self.model, self.forward, self.backward = model, forward, backward
        self.a, self.b = map(float, angles)
        self.gamma = gamma

    def forward_position(self, s):
        # Enforce exact physical endpoint values rather than retaining the
        # tiny dense-output integration residual of rho0(1).
        if s <= 0:
            return 0.
        if s >= 1:
            return 1.
        return float(self.model.position(s, 1.))

    def definition(self, name):
        if name == "go":
            return 2, self.forward_position, lambda s: self.T2
        if name == "back":
            return 2, lambda s: self.forward_position(1-s), lambda s: self.T2
        if name == "hold_yb":
            return 2, lambda s: 1., lambda s: self.b
        if name == "hold_za":
            return 2, lambda s: 0., lambda s: self.a
        return super().definition(name)

    def expected(self, name):
        if name == "go":
            return self.forward
        if name == "back":
            return self.backward
        if name == "hold_yb":
            return rotation(Y, self.b)
        if name == "hold_za":
            return rotation(Z, self.a)
        return super().expected(name)

    def primitive(self, name):
        p = super().primitive(name)
        # The parent's stage-II diagnostic assumes its integration coordinate
        # is u. Here it is normalized clock time, so include |du/ds| explicitly.
        if name in ("go", "back"):
            s = p["t"]/self.T2
            v = s if name == "go" else 1-s
            u = self.model.position(v, 1.)
            uprime = self.model.velocity(u)*6*v*(1-v)
            q = np.hypot(u, 1-u)
            p["speed"] = abs(uprime)/(2*self.C*q**3*self.T2)
        return p

    def sequence(self, loops=True):
        assert loops
        return ["I", "go", "hold_yb", "back", "hold_za", "go", "III"]

    def target(self, loops=True):
        return rotation(Z, self.gamma)


def direct_low(protocol, energy_error=0., eta_error=0., clock_error=0.):
    result = I2.copy()
    cache = {}
    for name in protocol.sequence():
        if name not in cache:
            stage, position, rate = protocol.definition(name)
            def rhs(s, d):
                h = effective(stage, position(s), protocol.ratio,
                              actual_E=1+energy_error, eta_factor=1+eta_error)
                return (-1j*(1+clock_error)*rate(s)*h@d.reshape(2, 2)).ravel()
            sol = solve_ivp(rhs, (0, 1), I2.ravel(), method="DOP853", rtol=2e-12, atol=2e-14)
            assert sol.success
            cache[name] = sol.y[:, -1].reshape(2, 2)
        result = cache[name]@result
    return result


def main():
    model, forward, backward, angles, gamma, synthesis = design()
    direct_forward = model.direct(1., np.array([1.]))[-1]
    # Explicitly solve the reverse sweep instead of assuming it is the inverse.
    reverse = solve_ivp(
        lambda s, d: (-1j*model.generator(1-s, 1.)@d.reshape(2, 2)).ravel(),
        (0, 1), I2.ravel(), method="DOP853", rtol=2e-12, atol=2e-14)
    assert reverse.success
    synthesis["forward_series_vs_ode"] = float(norm2(forward-direct_forward))
    synthesis["backward_identity_vs_ode"] = float(norm2(backward-reverse.y[:, -1].reshape(2, 2)))
    finer, _ = ordered_forward(model, count=16385)
    synthesis["series_mesh_change"] = float(norm2(finer-forward))
    assert max(synthesis[k] for k in ("forward_series_vs_ode", "backward_identity_vs_ode", "series_mesh_change")) < 1e-9
    protocol = PhaseProtocol(model, forward, backward, angles, gamma)
    nominal = direct_low(protocol)
    synthesis["complete_low_ode_error"] = float(norm2(nominal-protocol.target()))
    assert synthesis["complete_low_ode_error"] < 1e-9
    print("Design", json.dumps(synthesis), flush=True)
    full, trace, U = protocol.evaluate(store_trace=True)
    assert full["peak_speed_scale"] < .01
    print("Full model", json.dumps({k: full[k] for k in (
        "duration", "matrix_error", "final_leakage", "peak_spectral_leakage", "peak_speed_scale")}), flush=True)
    refined, _, fine_U = PhaseProtocol(model, forward, backward, angles, gamma,
                                     tolerance=2e-12, density=2).evaluate()
    report = dict(scope="Calibrated nominal phase protocol; no robustness or optimality claim",
                  units="E1=eta=hbar=1, C=100", synthesis=synthesis,
                  sequence=protocol.sequence(), schedule=[], nominal=full,
                  convergence=dict(full_operator_change=float(norm2(fine_U-U)),
                                   matrix_metric_change=abs(refined["matrix_error"]-full["matrix_error"]),
                                   leakage_change=abs(refined["final_leakage"]-full["final_leakage"])),
                  phase_tuning=[], sensitivity=[])
    assert report["convergence"]["full_operator_change"] < 1e-7
    for name in protocol.sequence():
        stage, position, rate = protocol.definition(name)
        report["schedule"].append(dict(name=name, stage=stage, start=float(position(0)),
                                       finish=float(position(1)), duration=float(rate(0))))
    q0 = QSTART[0]
    # The initial idle point has an exactly invariant auxiliary subspace.
    hstart = hamiltonian(controls(1, 0., 100., 1.))
    energies, eigvec = np.linalg.eigh(hstart)
    for target_gamma in (0., np.pi/4, np.pi/2):
        wait = float((gamma-target_gamma)%np.pi)
        actual_gamma = gamma-wait
        zhold = rotation(Z, -wait)
        hold_full = (eigvec*np.exp(-1j*wait*energies))@eigvec.conj().T
        full_low = q0.conj().T@U@hold_full@q0
        target = F@rotation(Z, actual_gamma)
        # Leakage computed in the actual final physical auxiliary projector.
        evolved = U@hold_full@q0
        leakage = float(norm2(evolved-q0@(q0.conj().T@evolved))**2)
        dprojected = F.conj().T@full_low
        row = dict(requested_gamma=target_gamma, realized_gamma_mod_global_phase=actual_gamma,
                   initial_wait=wait, total_duration=full["duration"]+wait,
                   low_target_error=float(norm2(nominal@zhold-rotation(Z, actual_gamma))),
                   full_target_error=float(phase_error(full_low, target)),
                   full_offdiagonal_weight=float(abs(dprojected[1, 0])**2), final_leakage=leakage)
        assert abs(row["full_target_error"]-full["matrix_error"]) < 1e-9
        assert abs(leakage-full["final_leakage"]) < 1e-11
        report["phase_tuning"].append(row)
    for index, parameter in enumerate(("E1", "eta", "clock")):
        for error in (.001, .01):
            deviations = np.zeros(3)
            deviations[index] = error
            d = direct_low(protocol, *deviations)
            relative_phase = -float(np.angle(d[0, 0]/nominal[0, 0]))
            report["sensitivity"].append(dict(parameter=parameter, fractional_error=error,
                                              phase_shift=relative_phase, mixing=float(abs(d[1, 0])**2),
                                              matrix_error=float(norm2(d-protocol.target()))))
    DATA.mkdir(exist_ok=True, parents=True)
    (DATA/"phase_protocol_design.json").write_text(json.dumps(report, indent=2)+"\n")
    np.savez_compressed(DATA/"phase_protocol_trace.npz", **trace)
    print("Phase tuning", json.dumps(report["phase_tuning"]), flush=True)
    print("Saved phase_protocol_design.json and phase_protocol_trace.npz", flush=True)


if __name__ == "__main__":
    main()
