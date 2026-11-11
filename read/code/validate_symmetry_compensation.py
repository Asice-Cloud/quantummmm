"""Finite retracing loops compensate F_f through third-stage axis conjugation.

The new target is the ideal reference braid, modulo a common phase.  The
construction is exact in the leading low-energy model.  Full-model validation
below is one calibrated example, not a robustness or optimality claim.
"""

import json

import numpy as np

from validate_endpoint_protocol import (
    DATA, F, I2, J, K, Protocol, T1, T3, Y, Z, norm2, rotation,
)


class SymmetryProtocol(Protocol):
    def __init__(self, tolerance=2e-10, density=1):
        super().__init__(C=100., ratio=1., delta=1/np.sqrt(99),
                         helper_index=2, first_duration=T1, third_duration=T3+np.pi,
                         tolerance=tolerance, density=density)
        self.correction_count = 4
        self.chi = np.pi/(4*self.correction_count)
        mixing = np.sin(self.chi)/np.sin(2*self.theta_h)
        assert mixing < 1
        self.ac = np.arccos(mixing)
        self.bc = np.angle(-np.cos(2*self.theta_h)*np.cos(self.ac)
                           + 1j*np.sin(self.ac))/2
        self.gamma = ((J*self.ratio-K)*self.T1
                      + np.pi/4*np.sqrt(1+self.delta**-2) + self.T3)
        self.phase_integer = int(np.floor(self.gamma/np.pi))
        self.start_phase = self.gamma-self.phase_integer*np.pi
        assert 0 <= self.start_phase < np.pi

    def definition(self, name):
        if name == "hold_start":
            return 1, lambda s: 0., lambda s: self.start_phase
        if name == "hold_corr_yb":
            return 2, lambda s: 1., lambda s: self.bc
        if name == "hold_corr_za":
            return 2, lambda s: 0., lambda s: self.ac/self.ratio
        return super().definition(name)

    def expected(self, name):
        if name == "hold_start":
            return rotation(Z, -self.start_phase)
        if name == "hold_corr_yb":
            return rotation(Y, self.bc)
        if name == "hold_corr_za":
            return rotation(Z, self.ac)
        return super().expected(name)

    def sequence(self, loops=True):
        assert loops
        core = super().sequence(loops=True)
        unit = ["hold_corr_yb", "back", "hold_corr_za", "go", "hold_corr_yb"]
        return ["hold_start", *core[:-1], *(unit*self.correction_count), "III"]

    def target(self, loops=True):
        assert loops
        return (-1.)**self.phase_integer*I2

    def algebra(self):
        # Ordered products act on the initial state from right to left.
        loop = I2.copy()
        for name in ("hold_corr_yb", "back", "hold_corr_za", "go", "hold_corr_yb"):
            loop = self.expected(name) @ loop
        correction = np.linalg.matrix_power(loop, self.correction_count)
        third = self.expected("III")
        full = I2.copy()
        for name in self.sequence():
            full = self.expected(name) @ full
        return {
            "pure_Z_loop_error": float(norm2(loop-rotation(Z, self.chi))),
            "third_stage_conjugation_error": float(norm2(
                third @ correction @ third.conj().T-F.conj().T)),
            "complete_low_matrix_error": float(norm2(full-self.target())),
        }


def main():
    # The common evaluator now obtains its target through a method.  Verify that
    # this refactor preserves the previously validated baseline.
    old = json.loads((DATA/"endpoint_protocol_validation.json").read_text())["nominal"]
    legacy, _, _ = Protocol().evaluate()
    regression = {key: abs(legacy[key]-old[key]) for key in (
        "matrix_error", "final_leakage", "duration")}
    assert max(regression.values()) < 1e-8

    protocol = SymmetryProtocol()
    algebra = protocol.algebra()
    assert max(algebra.values()) < 1e-13
    result, trace, coarse_U = protocol.evaluate(store_trace=True)
    report = dict(
        units="E1=1; time=hbar/E1",
        scope="One nominal full-model check; no noise or calibration errors",
        correction_count=protocol.correction_count,
        correction_exponent_angle=float(protocol.chi),
        correction_a=float(protocol.ac), correction_b=float(protocol.bc),
        start_wait=float(protocol.start_phase),
        original_gamma=float(protocol.gamma), phase_integer=protocol.phase_integer,
        target="D=-I; physical U=-B, equivalent to ideal single braid modulo phase",
        algebra=algebra, baseline_regression=regression, nominal=result,
    )
    target = DATA/"symmetry_compensation_validation.json"
    target.write_text(json.dumps(report, indent=2)+"\n")
    np.savez_compressed(DATA/"symmetry_compensation_trace.npz", **trace)
    print({key: result[key] for key in (
        "duration", "matrix_error", "low_target_error", "final_leakage",
        "peak_spectral_leakage", "peak_speed_scale")}, flush=True)
    refined, _, fine_U = SymmetryProtocol(tolerance=2e-12, density=2).evaluate()
    report["convergence"] = dict(
        full_U_difference=float(norm2(fine_U-coarse_U)),
        matrix_metric_difference=abs(refined["matrix_error"]-result["matrix_error"]),
        leakage_difference=abs(refined["final_leakage"]-result["final_leakage"]),
        sampled_peak_difference=abs(refined["peak_spectral_leakage"]-result["peak_spectral_leakage"]),
        refined_unitarity_error=refined["full_unitarity_error"],
    )
    target.write_text(json.dumps(report, indent=2)+"\n")
    print(target, flush=True)


if __name__ == "__main__":
    main()
