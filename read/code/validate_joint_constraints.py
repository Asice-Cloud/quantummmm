"""Check a constrained slow family without modifying the earlier validation data.

The speed budget is a local design criterion, not a leakage probability bound.
Use helper_index=2 and the same main delta: both accumulate 5*pi.  Increase
the third-stage angle by pi so the complete logical target is unchanged up to
a common sign relative to the earlier half-turn generalized protocol.
"""

import json

import numpy as np

from validate_endpoint_protocol import (
    DATA, F, J, K, Protocol, T1, T3, Z, norm2, phase_error, rotation,
)


P_MIN = (44-7*np.sqrt(7))/54
SPEED_BUDGET = .01
HELPER_INDEX = 2
DELTA = 1/np.sqrt(4*(2*HELPER_INDEX+1)**2-1)


def add_constraints(row):
    C, ratio = row["C_over_E1"], row["eta_over_E1"]
    row["weak_scale"] = np.sqrt(1+ratio**2)/C
    row["second_stage_speed_bound"] = DELTA*max(ratio**2, 1/ratio)/(C*P_MIN)
    row["first_stage_speed_bound"] = np.pi/(np.sqrt(2)*C*row["first_duration"])
    row["third_stage_speed_bound"] = np.pi/(np.sqrt(2)*C*row["third_duration"])
    row["joint_speed_bound"] = max(row[key] for key in (
        "second_stage_speed_bound", "first_stage_speed_bound", "third_stage_speed_bound"))
    row["static_phase_scale_not_error_bound"] = row["duration"]*(1+ratio**2)**1.5/C**2
    old_angle = (J*ratio-K)*T1 + np.pi/2 + T3
    new_angle = ((J*ratio-K)*row["first_duration"]
                 + np.pi/4*np.sqrt(1+DELTA**-2) + row["third_duration"])
    old_target, new_target = F @ rotation(Z, old_angle), F @ rotation(Z, new_angle)
    row["same_gate_modulo_phase_error"] = float(phase_error(new_target, old_target))
    assert row["joint_speed_bound"] <= SPEED_BUDGET
    assert row["peak_speed_scale"] <= row["joint_speed_bound"]+1e-12
    assert row["same_gate_modulo_phase_error"] < 1e-13
    return row


def main():
    old = json.loads((DATA/"endpoint_protocol_validation.json").read_text())
    # A single regression confirms that generalizing the primitives preserved
    # the previously checked original protocol and all normalization choices.
    legacy, _, _ = Protocol().evaluate()
    legacy_diff = {key: abs(legacy[key]-old["nominal"][key]) for key in (
        "matrix_error", "final_leakage", "duration")}
    assert max(legacy_diff.values()) < 1e-8
    report = {
        "units": "E1=1; time=hbar/E1; energies C,eta in E1",
        "assumptions": "C/E1>=100, 1/2<=eta/E1<=2; known stable parameters",
        "speed_budget_not_probability_bound": SPEED_BUDGET,
        "helper_index": HELPER_INDEX, "delta_main_and_helper": float(DELTA),
        "path_denominator_minimum": float(P_MIN),
        "old_protocol_regression": legacy_diff,
        "old_same_gate_reference_C100": next(
            row for row in old["strength_scan"] if row["C_over_E1"] == 100),
        "cases": [],
    }
    target = DATA/"joint_constraints_validation.json"
    baseline_U = None
    for ratio in (.5, 1., 2.):
        p = Protocol(C=100., ratio=ratio, delta=DELTA, helper_index=HELPER_INDEX,
                     first_duration=T1, third_duration=T3+np.pi)
        row, trace, full_U = p.evaluate(store_trace=(ratio == 1))
        report["cases"].append(add_constraints(row))
        if ratio == 1:
            baseline_U = full_U
            np.savez_compressed(DATA/"joint_constraints_trace.npz", **trace)
        print(f"ratio={ratio:g}: speed<={row['joint_speed_bound']:.5g}, "
              f"dM={row['matrix_error']:.6g}, Lf={row['final_leakage']:.6g}, "
              f"peak={row['peak_spectral_leakage']:.6g}, T={row['duration']:.6g}", flush=True)
        target.write_text(json.dumps(report, indent=2)+"\n")
    refined, _, fine_U = Protocol(
        C=100., ratio=1., delta=DELTA, helper_index=HELPER_INDEX,
        first_duration=T1, third_duration=T3+np.pi,
        tolerance=2e-12, density=2,
    ).evaluate()
    coarse = report["cases"][1]
    report["convergence"] = {
        "full_U_difference": float(norm2(fine_U-baseline_U)),
        "matrix_metric_difference": abs(refined["matrix_error"]-coarse["matrix_error"]),
        "leakage_difference": abs(refined["final_leakage"]-coarse["final_leakage"]),
        "sampled_peak_difference": abs(refined["peak_spectral_leakage"]-coarse["peak_spectral_leakage"]),
        "refined_unitarity_error": refined["full_unitarity_error"],
    }
    target.write_text(json.dumps(report, indent=2)+"\n")
    print(target, flush=True)


if __name__ == "__main__":
    main()
