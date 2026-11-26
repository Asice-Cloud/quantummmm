"""Test three-stage exchange symmetry and phase retiming. Units: C = hbar = 1.

Stage II uses the one-turn reference clock. Stage I and III use rescaled
copies of that clock; the four-dimensional evolution is continuous.
"""
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp

from plot_gate_waveform_001 import ETA, clock_rate
from scan_fixed_E_dynamics import phases
from scan_ratio_dynamics import low_endpoint
from validate_endpoint_protocol import F, I2, I4, Z, controls, frame, hamiltonian, rotation


A, B, DURATION = phases()  # DURATION = e0*T2/hbar
Q0, QF = frame(1, 0), frame(3, 1)


def relative_phase(block, reference):
    product = block[1, 1] * block[0, 0].conjugate()
    baseline = reference[1, 1] * reference[0, 0].conjugate()
    return np.angle(product * baseline.conjugate())


def low(a, b, first_scale, third):
    return rotation(Z, a*third) @ low_endpoint(a, b) @ rotation(Z, first_scale*(A*b-B*a))


def stage_final(stage, a, b, scale, initial, tol):
    h0 = hamiltonian(controls(stage, 0, 1, ETA*b), actual_E=ETA*a)
    h1 = hamiltonian(controls(stage, 1, 1, ETA*b), actual_E=ETA*a)
    slope = h1-h0

    def rhs(u, state):
        return (-1j*scale*clock_rate(u)*(h0+u*slope) @ state.reshape(4, 2)).ravel()

    sol = solve_ivp(rhs, (0, 1), initial.ravel(), rtol=tol, atol=tol/100, method='DOP853')
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1].reshape(4, 2)


@lru_cache(None)
def first_two(a, b, first_scale, tol):
    start = stage_final(1, a, b, first_scale, Q0, tol)
    return stage_final(2, a, b, 1., start, tol)


def full(a, b, first_scale, third, tol=2e-11):
    states = stage_final(3, a, b, third/DURATION, first_two(a, b, first_scale, tol), tol)
    np.testing.assert_allclose(states.conj().T @ states, I2, atol=3e-9, rtol=0)
    high = (I4-QF@QF.conj().T)@states
    return F.conj().T @ QF.conj().T @ states, np.linalg.norm(high, 2)**2


def checks(tol):
    results = []
    for first_scale, d in [(1., DURATION), (1., A+B), (1.1, 1.1*(A+B))]:
        for xi in [.02, .1]:
            a, b = np.exp(xi/2), np.exp(-xi/2)
            left, leak_left = full(a, b, first_scale, d, tol)
            right, leak_right = full(b, a, first_scale, d, tol)
            predicted = 2*(d-first_scale*(A+B))*(a-b)
            np.testing.assert_allclose(relative_phase(low(a,b,first_scale,d), low(b,a,first_scale,d)),
                                       predicted, atol=8e-13)
            results.append([first_scale, d, xi, predicted, relative_phase(left,right),
                            max(leak_left, leak_right)])
    return np.array(results)


def compensation(tol):
    target = low(1., 1., 1., DURATION)
    reference, _ = full(1., 1., 1., DURATION, tol)
    results = []
    for r in (.99, 1.01, 1.05):
        initial = low(1., r, 1., DURATION)
        drift = relative_phase(initial, target)
        third = DURATION - drift/2
        timed = low(1., r, 1., third)
        p = abs(timed[1, 0])**2
        distance = np.sqrt(2*p/(1+np.sqrt(1-p)))
        np.testing.assert_allclose(relative_phase(timed,target), 0., atol=1e-13)
        np.testing.assert_allclose(np.linalg.norm(timed-target, 2), distance, atol=4e-13)
        raw, _ = full(1., r, 1., DURATION, tol)
        actual, leak = full(1., r, 1., third, tol)
        results.append([r, third-DURATION, relative_phase(raw,reference),
                        relative_phase(actual,reference), p, abs(actual[1,0])**2, leak, distance])
    return np.array(results)


def balanced_phase(tol):
    third = A + B
    baseline, _ = full(1., 1., 1., third, tol)
    longer, _ = full(1., 1., 1.1, 1.1*third, tol)
    predicted = relative_phase(low(1., 1., 1.1, 1.1*third), low(1., 1., 1., third))
    np.testing.assert_allclose(predicted, 0.4*A, atol=1e-13)
    shifts = []
    for xi in (.1, -.1):
        a, b = np.exp(xi/2), np.exp(-xi/2)
        block, _ = full(a, b, 1., third, tol)
        shifts.append(relative_phase(block, baseline))
    return np.array([predicted, relative_phase(longer, baseline), *shifts])


if __name__ == '__main__':
    for fn in (checks, compensation, balanced_phase):
        rows = fn(2e-11)
        refined = fn(2e-12)
        np.testing.assert_allclose(rows, refined, atol=1e-8, rtol=0)
        print(fn.__name__, 'max refinement change:', np.max(abs(rows-refined)))
        print(np.array2string(refined, precision=9))
