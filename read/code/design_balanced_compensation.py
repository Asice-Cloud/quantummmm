"""Search existing paired endpoint holds for first-order error cancellation.

The path, all thirteen traversals, their speeds, and stages I/III stay fixed.
Only thirteen nonnegative hold angles vary: an initial wait and six pairs
(a,b), with the same b on both sides of each retracing loop.  Optimization
enforces the nominal gate and both weak-energy error generators together.
"""

import json

import numpy as np
from scipy.optimize import least_squares

from analyze_compensation_sensitivity import coefficients, primitives, propagate
from validate_endpoint_protocol import DATA, I2, SIGMA, norm2, phase_error, rotation
from validate_symmetry_compensation import SymmetryProtocol


class BalancedProtocol(SymmetryProtocol):
    def __init__(self, angles, target_sign=-1, tolerance=2e-10, density=1):
        super().__init__(tolerance=tolerance, density=density)
        self.angles = np.asarray(angles)
        self.target_sign = target_sign

    def hold_spec(self, name):
        if name == 'hold_bal_start':
            return 1, 0., self.angles[0], -SIGMA[2], 0
        fields = name.split('_')
        loop, kind = int(fields[2]), fields[3]
        angle = self.angles[1+2*loop+(kind == 'b')]
        endpoint = int((kind == 'a') if loop == 0 else (kind == 'b'))
        axis = SIGMA[1] if endpoint else SIGMA[2]
        error_index = 0 if endpoint else 1
        duration = angle if endpoint else angle/self.ratio
        return 2, float(endpoint), duration, axis, error_index

    def definition(self, name):
        if name.startswith('hold_bal'):
            stage, u, duration, _, _ = self.hold_spec(name)
            return stage, lambda s: u, lambda s: duration
        return super().definition(name)

    def expected(self, name):
        if name.startswith('hold_bal'):
            _, _, duration, axis, error_index = self.hold_spec(name)
            return rotation(axis, duration*(self.ratio if error_index else 1.))
        return super().expected(name)

    def sequence(self, loops=True):
        assert loops
        sequence = ['hold_bal_start', 'I', 'hold_bal_0_b', 'go',
                    'hold_bal_0_a', 'back', 'hold_bal_0_b', 'main']
        for j in range(1, 6):
            sequence += [f'hold_bal_{j}_b', 'back', f'hold_bal_{j}_a',
                         'go', f'hold_bal_{j}_b']
        return [*sequence, 'III']

    def target(self, loops=True):
        assert loops
        return self.target_sign*I2


class HoldDesigner:
    def __init__(self):
        original = SymmetryProtocol()
        self.initial = np.array([original.start_phase, original.ah, original.bh,
                                 original.ah, original.bh,
                                 *([original.ac, original.bc]*4)])
        self.protocol = BalancedProtocol(self.initial)
        self.fixed = {key: value for key, value in primitives(original).items()
                      if key in ('I', 'III', 'go', 'back', 'main')}
        self.sequence = self.protocol.sequence()

    def calculate(self, angles):
        self.protocol.angles = angles
        d = I2.copy()
        total = np.zeros((2, 2, 2), dtype=complex)
        duration = self.protocol.T1+self.protocol.T3+13*self.protocol.Th
        for name in self.sequence:
            if name.startswith('hold_bal'):
                _, _, dt, axis, error_index = self.protocol.hold_spec(name)
                angle = dt*(self.protocol.ratio if error_index else 1.)
                segment = rotation(axis, angle)
                local = np.zeros((2, 2, 2), dtype=complex)
                local[error_index] = angle*axis
                duration += dt
            else:
                segment, local = self.fixed[name]
            total += d.conj().T@local@d
            d = segment@d
        vectors = np.array([coefficients(k) for k in total])
        quaternion = -np.imag(np.einsum('aij,ji->a', SIGMA, d))/2
        return d, vectors, quaternion, duration

    def residual(self, angles):
        _, vectors, quaternion, _ = self.calculate(angles)
        return np.r_[10*quaternion, vectors.ravel()/10]


def main():
    designer = HoldDesigner()
    original_d, original_k, _, original_duration = designer.calculate(designer.initial)
    assert norm2(original_d+I2) < 1e-9
    assert abs(original_duration-142.28888410606967) < 1e-9
    rng = np.random.default_rng(20261111)
    best = None
    trials = []
    lower, upper = np.zeros(13), np.full(13, 2*np.pi)
    upper[0] = np.pi
    for attempt in range(4):
        if attempt == 0:
            start = designer.initial
        else:
            start = np.clip(designer.initial+rng.normal(0, .8, 13), lower+1e-5, upper-1e-5)
        solution = least_squares(designer.residual, start, bounds=(lower, upper),
                                 max_nfev=800, ftol=1e-11, xtol=1e-11, gtol=1e-11)
        d, vectors, quaternion, duration = designer.calculate(solution.x)
        trial = dict(attempt=attempt, residual_norm=float(np.linalg.norm(solution.fun)),
                     nominal_quaternion_norm=float(np.linalg.norm(quaternion)),
                     generator_norms=np.linalg.norm(vectors,axis=1).tolist(),
                     duration=float(duration), nfev=solution.nfev)
        trials.append(trial)
        print(trial,flush=True)
        if best is None or trial['residual_norm'] < best[0]:
            best = (trial['residual_norm'], solution.x.copy())
        if trial['nominal_quaternion_norm'] < 1e-8 and max(trial['generator_norms']) < 1e-7:
            break
    d, vectors, quaternion, duration = designer.calculate(best[1])
    success = float(np.linalg.norm(quaternion)) < 1e-8 and np.max(np.linalg.norm(vectors,axis=1)) < 1e-7
    sign = 1 if np.trace(d).real > 0 else -1
    report = dict(
        status='first_order_candidate' if success else 'search_did_not_close_constraints',
        scope='Leading low-energy search; paired holds; no claim of global optimum',
        angles=best[1].tolist(), angle_order=['initial rho']+[f'loop {j} {k}' for j in range(6) for k in ('a','b')],
        target_sign=sign, duration=float(duration),
        nominal_matrix_error=float(norm2(d-sign*I2)),
        error_vectors=vectors.tolist(), generator_norms=np.linalg.norm(vectors,axis=1).tolist(),
        original_error_vectors=original_k.tolist(), original_angles=designer.initial.tolist(), trials=trials,
    )
    if success:
        p = BalancedProtocol(best[1], target_sign=sign)
        # Independently integrate the actual low-energy ODE of the new holds.
        exact = propagate(p, np.zeros(3))
        report['independent_low_target_error'] = float(norm2(exact-sign*I2))
        report['finite_error_checks'] = []
        for i, name in enumerate(('E1','eta','clock')):
            for error in (1e-4,1e-3,1e-2,-1e-2):
                actual = propagate(p, error*np.eye(3)[i])
                report['finite_error_checks'].append(dict(parameter=name, fractional_error=error,
                    matrix_error=float(phase_error(actual, sign*I2))))
    target = DATA/'balanced_compensation_candidate.json'
    target.write_text(json.dumps(report,indent=2)+'\n')
    print(target,flush=True)


if __name__ == '__main__':
    main()
