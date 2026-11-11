"""First-order coherent errors of the preserved finite compensation protocol.

Differentiate the low-energy Schrödinger equation at fixed nominal controls.
The error convention is D(e)=D(0) exp[-i sum_a e_a K_a+O(e^2)].
No new instantaneous control operations are assumed to be implemented.
"""

import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from validate_endpoint_protocol import DATA, I2, SIGMA, norm2, phase_error
from validate_symmetry_compensation import SymmetryProtocol


def energy_parts(stage, u, ratio):
    x, y, z = SIGMA
    q = np.hypot(u, 1-u)
    if stage == 1:
        return -(1-u)/q*z, ratio*u*u/q*z
    if stage == 2:
        return u/q*y, ratio*(1-u)*z
    return y.copy(), np.zeros((2, 2), dtype=complex)


def coefficients(matrix):
    return np.real(np.einsum('aij,ji->a', SIGMA, matrix))/2


def primitives(protocol):
    cache = {}
    for name in dict.fromkeys(protocol.sequence()):
        stage, position, rate = protocol.definition(name)
        def rhs(s, value):
            d, j_e, j_eta = value.reshape(3, 2, 2)
            epart, tpart = energy_parts(stage, position(s), protocol.ratio)
            ge, gt = rate(s)*epart, rate(s)*tpart
            g = ge+gt
            return np.array([-1j*g@d, -1j*(g@j_e+ge@d),
                             -1j*(g@j_eta+gt@d)]).ravel()
        initial = np.zeros((3, 2, 2), dtype=complex)
        initial[0] = I2
        sol = solve_ivp(rhs, (0., 1.), initial.ravel(), method='DOP853',
                        rtol=3e-12, atol=3e-14)
        assert sol.success
        d, j_e, j_eta = sol.y[:, -1].reshape(3, 2, 2)
        generators = np.array([1j*d.conj().T@j_e, 1j*d.conj().T@j_eta])
        assert max(norm2(k-k.conj().T) for k in generators) < 1e-9
        assert max(abs(np.trace(k)) for k in generators) < 1e-9
        cache[name] = (d, generators)
    return cache


def propagate(protocol, errors):
    cache = {}
    e_e, e_eta, e_clock = errors
    d = I2.copy()
    for name in protocol.sequence():
        if name not in cache:
            stage, position, rate = protocol.definition(name)
            def rhs(s, value):
                epart, tpart = energy_parts(stage, position(s), protocol.ratio)
                g = (1+e_clock)*rate(s)*((1+e_e)*epart+(1+e_eta)*tpart)
                return (-1j*g@value.reshape(2, 2)).ravel()
            sol = solve_ivp(rhs, (0., 1.), I2.ravel(), method='DOP853',
                            rtol=2e-12, atol=2e-14)
            assert sol.success
            cache[name] = sol.y[:, -1].reshape(2, 2)
        d = cache[name]@d
    return d


def main():
    protocol = SymmetryProtocol()
    cache = primitives(protocol)
    d = I2.copy()
    total = np.zeros((2, 2, 2), dtype=complex)
    contributions = []
    for index, name in enumerate(protocol.sequence()):
        segment, local = cache[name]
        toggled = d.conj().T@local@d
        total += toggled
        contributions.append(dict(index=index, name=name,
                                  E_vector=coefficients(toggled[0]).tolist(),
                                  eta_vector=coefficients(toggled[1]).tolist()))
        d = segment@d
    assert norm2(d-protocol.target()) < 1e-9
    total = np.array([(k+k.conj().T)/2 for k in total])
    all_generators = [total[0], total[1], total.sum(axis=0)]
    vectors = np.array([coefficients(k) for k in all_generators])
    normal = np.cross(vectors[0], vectors[1])
    normal /= np.linalg.norm(normal)
    singular = np.linalg.svd(vectors[:2], compute_uv=False)
    reflect = np.einsum('a,aij->ij', normal, SIGMA)
    report = dict(
        model='Leading low-energy model; fixed nominal control schedule',
        convention='D(e)=D0 exp[-i(e_E K_E+e_eta K_eta+e_clock K_clock)+O(e^2)]',
        original_duration=142.28888410606967,
        nominal_target_error=float(norm2(d-protocol.target())),
        generators={name: dict(vector=vector.tolist(), norm=float(np.linalg.norm(vector)))
                    for name, vector in zip(('E1', 'eta', 'clock'), vectors)},
        two_parameter_singular_values=singular.tolist(),
        hypothetical_common_reflection_axis=normal.tolist(),
        common_reflection_residuals=[float(norm2(k+reflect@k@reflect)) for k in all_generators],
        pauli_reflection_residuals={name: [float(norm2(k+axis@k@axis)) for k in all_generators]
                                    for name, axis in zip(('X','Y','Z'), SIGMA)},
        segment_contributions=contributions,
        derivative_checks=[], finite_errors=[],
    )
    for index, name in enumerate(('E1', 'eta', 'clock')):
        direction = np.eye(3)[index]
        step = 1e-5
        derivative = (propagate(protocol, step*direction)-propagate(protocol, -step*direction))/(2*step)
        fd = 1j*d.conj().T@derivative
        residual = float(norm2(fd-all_generators[index]))
        assert residual < 3e-5
        report['derivative_checks'].append(dict(parameter=name, step=step, residual=residual))
        for error in (1e-4, 1e-3, 1e-2):
            actual = propagate(protocol, error*direction)
            prediction = d@expm(-1j*error*all_generators[index])
            report['finite_errors'].append(dict(
                parameter=name, fractional_error=error,
                actual_matrix_error=float(phase_error(actual, protocol.target())),
                linear_error_norm=float(error*np.linalg.norm(vectors[index])),
                first_order_exponential_error=float(norm2(actual-prediction)),
            ))
    # Scaling all times is exactly equivalent to scaling both weak energies
    # for this low-energy model, even beyond the derivative at zero.
    clock = propagate(protocol, np.array([0.,0.,.003]))
    energies = propagate(protocol, np.array([.003,.003,0.]))
    report['finite_clock_scaling_identity_error'] = float(norm2(clock-energies))
    assert report['finite_clock_scaling_identity_error'] < 1e-9
    target = DATA/'compensation_sensitivity.json'
    target.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in (
        'generators','two_parameter_singular_values','hypothetical_common_reflection_axis',
        'pauli_reflection_residuals','derivative_checks')},indent=2),flush=True)
    print(target,flush=True)


if __name__ == '__main__':
    main()
