"""Check the single QD control loop by solving the fermionic Schrödinger equation.

Run with NumPy and SciPy. Set hbar and the excitation gap Delta to one.
Mode order: dot, data fermion formed from gamma1 and gamma2, spectator fermion.
"""
import numpy as np
from scipy.integrate import solve_ivp


identity = np.eye(2)
x = np.array([[0, 1], [1, 0]])
y = np.array([[0, -1j], [1j, 0]])
z = np.diag([1, -1])
dot = np.kron(np.array([[0, 1], [0, 0]]), np.eye(4))
gamma1 = np.kron(z, np.kron(x, identity))
gamma2 = np.kron(z, np.kron(y, identity))
dot_number = dot.conj().T @ dot
detuning_term = dot_number - 0.5 * np.eye(8)
tunnel1 = (dot.conj().T - dot) @ gamma1 / 2
tunnel2 = (dot.conj().T - dot) @ gamma2 / 2
initial = np.eye(8, dtype=complex)[:, [0, 3]]  # empty dot, even data: |00>, |11>
target = gamma2 @ gamma1 @ initial


def controls(fraction):
    """One meridian from north to south, another from south to north."""
    first_leg = fraction < 0.5
    progress = 2*fraction if first_leg else 2*fraction - 1
    angle = np.pi*(1 - np.cos(np.pi*progress))/2
    if first_leg:
        return np.sin(angle), 0., np.cos(angle)
    return 0., np.sin(angle), -np.cos(angle)


def verify(duration):
    def evolution(time, columns):
        t1, t2, epsilon = controls(time/duration)
        h = epsilon*detuning_term + t1*tunnel1 + t2*tunnel2
        return (-1j*h @ columns.reshape(8, 2)).ravel()

    result = solve_ivp(evolution, (0, duration), initial.ravel(), method="DOP853",
                       t_eval=np.linspace(0, duration, 5), rtol=2e-12, atol=2e-14)
    if not result.success:
        raise RuntimeError(result.message)
    states = result.y.T.reshape(5, 8, 2)
    final = states[-1]
    fidelity = abs(np.trace(target.conj().T @ final)/2)**2
    worst_occupied = np.linalg.norm(dot_number @ final, ord=2)**2
    dot_history = np.linalg.norm(states[:, 4:, 0], axis=1)**2
    return fidelity, worst_occupied, dot_history


if __name__ == "__main__":
    for duration in (40, 80, 160):
        fidelity, leakage, occupancy = verify(duration)
        print(f"T Delta/hbar = {duration}: F = {fidelity:.9f}, "
              f"max final P(occupied) = {leakage:.3e}")
        print("  QD occupation at the five landmarks:", np.round(occupancy, 5))
