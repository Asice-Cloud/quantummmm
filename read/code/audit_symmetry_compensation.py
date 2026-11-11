"""Independently propagate the compensating protocol in the full Fock space.

This audit reconstructs the eight-dimensional Majorana Hamiltonian, starts
from the two physical logical basis states, and integrates every traversal
afresh.  It does not reuse the four-dimensional propagator cache or project
the state during the protocol.  The prescribed control schedule is shared.
"""

import json

import numpy as np
from scipy.integrate import solve_ivp

from validate_endpoint_protocol import DATA, norm2, phase_error
from validate_symmetry_compensation import SymmetryProtocol


def full_fock_model():
    identity = np.eye(2, dtype=complex)
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    z = np.diag([1., -1.]).astype(complex)
    kron3 = lambda a, b, c: np.kron(np.kron(a, b), c)
    g1, g2 = kron3(x, identity, identity), kron3(y, identity, identity)
    g3 = kron3(z, x, identity)
    ga, gb = kron3(z, z, x), kron3(z, z, y)
    pairs = [1j*ga@gb, 1j*ga@g2, -1j*ga@g3, 1j*g1@gb, 1j*g1@g2]
    q0 = np.eye(8, dtype=complex)[:, [0, 6]]  # |000>, |110>
    braid = (identity+1j*x)/np.sqrt(2)
    return pairs, q0, braid


def audit_fock():
    protocol = SymmetryProtocol()
    pairs, q0, braid = full_fock_model()
    state = q0.copy()
    time = 0.
    evaluations = 0
    for name in protocol.sequence():
        stage, position, rate = protocol.definition(name)
        def hamiltonian(s):
            u = position(s)
            if stage == 1:
                coefficients = [protocol.C*(1-u), protocol.C*u, 0., protocol.ratio*u, 1.]
            elif stage == 2:
                coefficients = [0., protocol.C*(1-u), protocol.C*u, protocol.ratio*(1-u), 1.]
            else:
                coefficients = [protocol.C*u, 0., protocol.C*(1-u), 0., 1.]
            return sum(c*matrix for c, matrix in zip(coefficients, pairs))
        if name.startswith("hold"):
            duration = rate(0.)
            energies, vectors = np.linalg.eigh(hamiltonian(0.))
            unitary = (vectors*np.exp(-1j*duration*energies))@vectors.conj().T
            state = unitary@state
            time += duration
        else:
            def rhs(s, value):
                return np.r_[(-1j*rate(s)*hamiltonian(s)@value[:16].reshape(8, 2)).ravel(), rate(s)]
            initial = np.r_[state.ravel(), 0j]
            sol = solve_ivp(rhs, (0., 1.), initial, method="DOP853",
                            rtol=2e-12, atol=2e-14)
            assert sol.success, sol.message
            state = sol.y[:16, -1].reshape(8, 2)
            time += float(sol.y[16, -1].real)
            evaluations += sol.nfev
    physical_block = q0.conj().T@state
    leakage = float(norm2(state-q0@physical_block)**2)
    old = json.loads((DATA/"symmetry_compensation_validation.json").read_text())["nominal"]
    old_block = (np.array(old["full_projected_matrix_real"])
                 + 1j*np.array(old["full_projected_matrix_imag"]))
    result = dict(
        representation="8D Fock space, input |000> and |110>, fresh integration of each traversal",
        target="-B in the common physical input/output basis",
        matrix_error=float(phase_error(physical_block, -braid)),
        final_leakage=leakage, duration=time,
        norm_preservation_error=float(norm2(state.conj().T@state-np.eye(2))),
        physical_block_difference_from_previous=float(norm2(physical_block-braid@old_block)),
        matrix_metric_difference=abs(float(phase_error(physical_block, -braid))-old["matrix_error"]),
        leakage_difference=abs(leakage-old["final_leakage"]),
        duration_difference=abs(time-old["duration"]),
        odd_parity_population=float(norm2(state[[1, 2, 4, 7]])**2),
        nfev=evaluations,
    )
    assert result["matrix_metric_difference"] < 1e-6
    assert result["leakage_difference"] < 1e-8
    assert result["norm_preservation_error"] < 1e-7
    return result


def main():
    report = dict(independent_fock_check=audit_fock(), calibration_checks=[])
    target = DATA/"symmetry_compensation_audit.json"
    target.write_text(json.dumps(report, indent=2)+"\n")
    print(report["independent_fock_check"], flush=True)
    # These are fixed nominal schedules with one actual parameter shifted.
    # No re-calibration or pulse re-optimization is performed after the shift.
    for attribute in ("actual_E", "eta_factor", "clock_factor"):
        p = SymmetryProtocol()
        setattr(p, attribute, 1.01)
        row, _, _ = p.evaluate()
        report["calibration_checks"].append(dict(
            changed_parameter=attribute, actual_factor=1.01,
            matrix_error=row["matrix_error"], final_leakage=row["final_leakage"],
            peak_spectral_leakage=row["peak_spectral_leakage"],
            low_target_error=row["low_target_error"], duration=row["duration"],
            full_unitarity_error=row["full_unitarity_error"],
        ))
        target.write_text(json.dumps(report, indent=2)+"\n")
        print(report["calibration_checks"][-1], flush=True)
    print(target, flush=True)


if __name__ == "__main__":
    main()
