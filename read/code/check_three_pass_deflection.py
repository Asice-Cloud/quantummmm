"""Compare one forward passage with a phase-controlled forward, reverse, forward passage."""
import numpy as np
from scipy.linalg import expm

from plot_gate_waveform_001 import ENERGY, ETA, clock_rate
from scan_ratio_dynamics import low_endpoint, propagate
from validate_endpoint_protocol import F, I4, X, Z, controls, frame, hamiltonian, rotation


W = 15*np.pi/128 + 1j*np.sqrt(15)/8
PHASE = np.angle(W)
WAIT_Y = np.pi - np.pi/6 - PHASE
WAIT_Z = PHASE - np.pi/6
FINAL_Y = np.pi/3


def low_blocks(p):
    forward = low_endpoint(1., p)
    reverse = X @ forward.conj().T @ X
    composite = (rotation(Z, FINAL_Y) @ forward @ rotation(Z, p*WAIT_Z)
                 @ reverse @ rotation(Z, WAIT_Y) @ forward)
    return forward, composite


def full_readouts(p, tolerance):
    start = frame(2, 0)[:, :1]
    end = frame(2, 1)
    h_start = hamiltonian(controls(2, 0., 1., p*ETA), actual_E=ENERGY)
    h_end = hamiltonian(controls(2, 1., 1., p*ETA), actual_E=ENERGY)

    def sweep(state, reverse=False):
        def rhs(progress, column):
            u = 1-progress if reverse else progress
            return -1j*clock_rate(u)*((1-u)*h_start + u*h_end) @ column
        return propagate(rhs, 1., state, tolerance)

    def read(state):
        amplitudes = F.conj().T @ end.conj().T @ state
        leakage = np.linalg.norm((I4-end@end.conj().T)@state)**2
        np.testing.assert_allclose(np.linalg.norm(amplitudes)**2+leakage, 1., atol=3e-9, rtol=0)
        return abs(amplitudes[1, 0])**2, leakage

    forward = sweep(start)
    reverse = sweep(expm(-1j*WAIT_Y/ENERGY*h_end) @ forward, reverse=True)
    composite = sweep(expm(-1j*WAIT_Z/ETA*h_start) @ reverse)
    return read(forward), read(expm(-1j*FINAL_Y/ENERGY*h_end) @ composite)


if __name__ == "__main__":
    expected = W - np.exp(-2j*WAIT_Y)*W.conjugate() + np.exp(-2j*(WAIT_Y+WAIT_Z))*W
    np.testing.assert_allclose(expected, 0, atol=1e-14)
    step = 1e-5
    reference = low_blocks(1.)[1]
    derivative = (low_blocks(1+step)[1]-low_blocks(1-step)[1])/(2*step)
    az = 15*np.sqrt(15)*np.pi/128
    np.testing.assert_allclose(1j*reference.conj().T@derivative, (3*az+WAIT_Z)*Z, atol=2e-8, rtol=0)
    print("epsilon | single 2D P | composite 2D P | single 4D P, leakage | composite 4D P, leakage")
    for epsilon in [-.05, -.01, 0., .01, .05]:
        p = 1+epsilon
        single, composite = low_blocks(p)
        full = np.array(full_readouts(p, 2e-11))
        refined = np.array(full_readouts(p, 2e-12))
        np.testing.assert_allclose(full, refined, atol=1e-9, rtol=0)
        print(epsilon, abs(single[1, 0])**2, abs(composite[1, 0])**2, *refined.ravel())
