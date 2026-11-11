"""Check first-order error geometry and limits of a naive echo.

This is a low-energy diagnostic, not a new physical compensation protocol.
No finite switching pulse is omitted from a claimed gate implementation:
the switches below are explicitly hypothetical ideal matrices.
"""

import json

import numpy as np
from scipy.linalg import expm

from analyze_compensation_sensitivity import coefficients, primitives, propagate
from validate_endpoint_protocol import (
    DATA, F, I2, PAIR, SIGMA, X, controls, frame, hamiltonian,
    norm2, phase_error,
)
from validate_symmetry_compensation import SymmetryProtocol


class Traversal(SymmetryProtocol):
    def __init__(self, name):
        super().__init__()
        self.name = name

    def sequence(self, loops=True):
        return [self.name]


def main():
    p = SymmetryProtocol()
    cache = primitives(p)
    d = I2.copy()
    generators = np.zeros((2, 2, 2), dtype=complex)
    for name in p.sequence():
        segment, local = cache[name]
        generators += d.conj().T @ local @ d
        d = segment @ d
    generators = (generators + generators.conj().transpose(0, 2, 1))/2
    vectors = np.array([coefficients(k) for k in generators])
    old = json.loads((DATA/'compensation_sensitivity.json').read_text())
    old_vectors = np.array([old['generators'][s]['vector'] for s in ('E1', 'eta')])
    assert np.max(abs(vectors-old_vectors)) < 1e-9
    normal = np.cross(*vectors)
    normal /= np.linalg.norm(normal)
    reflection = -1j*np.einsum('a,aij->ij', normal, SIGMA)
    report = dict(
        scope='First-order leading-low-energy diagnosis; ideal switches are algebra only',
        generators=vectors.tolist(), reflection_axis=normal.tolist(),
        finite_difference_checks=[], ideal_error_pair_checks=[],
        reversed_path_checks=[], full_operator_symmetry_checks=[],
    )
    # An independent central derivative of the actual low-energy ODE.
    step = 1e-6
    for a, name in enumerate(('E1', 'eta', 'clock')):
        expected = generators[a] if a < 2 else generators.sum(axis=0)
        direction = np.eye(3)[a]
        derivative = (propagate(p, step*direction)-propagate(p, -step*direction))/(2*step)
        residual = float(norm2(1j*d.conj().T@derivative-expected))
        assert residual < 4e-7
        report['finite_difference_checks'].append(dict(parameter=name, step=step,
                                                        derivative_residual=residual))
        # E is the error factor D0^dag D(e), not a physically available gate.
        for error in (1e-4, 1e-3):
            error_factor = d.conj().T@propagate(p, error*direction)
            pair = reflection@error_factor@reflection.conj().T@error_factor
            report['ideal_error_pair_checks'].append(dict(
                parameter=name, fractional_error=error,
                paired_error=float(norm2(pair-I2))))

    # Two identical physical cycles are not two isolated error factors.
    # Choose S B = R so their first-order errors cancel algebraically.
    switch = reflection@F.conj().T
    physical_target = switch.conj().T@F@switch@F
    report['two_cycle_example'] = dict(
        target_distance_from_single_braid=float(phase_error(physical_target, F)),
        error_cancellation_residuals=[float(norm2(k+F.conj().T@switch.conj().T@k@switch@F))
                                      for k in generators],
        target_real=physical_target.real.tolist(), target_imag=physical_target.imag.tolist(),
    )
    assert report['two_cycle_example']['target_distance_from_single_braid'] > .76

    # X reverses the instantaneous low Hamiltonian, but reversing the order
    # is also needed to obtain the inverse for a general time-dependent path.
    for error in ((0., 0., 0.), (.01, -.007, .003)):
        forward = propagate(Traversal('go'), np.array(error))
        backward = propagate(Traversal('back'), np.array(error))
        residual = float(norm2(X@backward@X@forward-I2))
        assert residual < 1e-9
        report['reversed_path_checks'].append(dict(errors=error, echo_residual=residual))

    # The spectator gamma_4 identifies an algebraic symmetry of H0+V.
    # Its coupling is not an extra control in the allowed Hamiltonian.
    spectator_switch = -1j*PAIR['1', '4']
    for stage in (1, 2, 3):
        u = .371
        q = frame(stage, u)
        control = controls(stage, u, 100., 1.)
        strong = hamiltonian(control, actual_E=0., eta_factor=0.)
        weak = hamiltonian(control)-strong
        checks = dict(stage=stage,
                      strong_commutator=float(norm2(spectator_switch@strong-strong@spectator_switch)),
                      weak_anticommutator=float(norm2(spectator_switch@weak+weak@spectator_switch)),
                      low_X_residual=float(norm2(q.conj().T@spectator_switch@q-X)))
        assert max(v for k, v in checks.items() if k != 'stage') < 1e-12
        report['full_operator_symmetry_checks'].append(checks)

    # A finite pulse has its own error generator. Verify the general
    # product rule against exact finite products at a small test error.
    a = expm(-.23j*SIGMA[1])
    b = expm(.41j*SIGMA[2])
    ka = .7*SIGMA[0]-.3*SIGMA[2]
    kb = -.2*SIGMA[1]+.6*SIGMA[2]
    e = 1e-5
    exact = b@expm(-1j*e*kb)@a@expm(-1j*e*ka)
    predicted = b@a@expm(-1j*e*(ka+a.conj().T@kb@a))
    report['finite_segment_composition_residual'] = float(norm2(exact-predicted))
    assert report['finite_segment_composition_residual'] < 1e-10
    path = DATA/'compensation_echo_conditions.json'
    path.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2), flush=True)
    print(path, flush=True)


if __name__ == '__main__':
    main()
