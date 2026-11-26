"""Sample a calibrated second-stage envelope at AWG interval midpoints."""

import argparse
import csv
import math
from pathlib import Path


# Each entry gives E1*T2/hbar, P(z) and Q(z) in ascending powers.
PULSES = {
    1.0: (3.44706683981223,
          (-0.392605, -0.276574, 0.791964, -0.325155, -0.177884),
          (1.0, -1.112940, -0.121891, 0.827513, -0.106081)),
    1.1: (3.27543290637562,
          (-0.275606, -0.429145, 0.662068, -0.195956, -0.208899),
          (1.0, -0.785290, -0.250830, 0.816774, 0.050565)),
}


def polynomial(coefficients, z):
    value = 0.0
    for coefficient in reversed(coefficients):
        value = value * z + coefficient
    return value


def pulse_from_reference(center):
    """Retimestamp the r0=1 one-turn reference at fixed E1 and delta0."""
    import numpy as np
    from scipy.integrate import cumulative_trapezoid
    from scipy.interpolate import PchipInterpolator

    reference = Path(__file__).resolve().parents[2] / "dynamic/data/gate_waveform_001.csv"
    table = np.genfromtxt(reference, delimiter=",", names=True)
    # Work in E1*t/hbar so the caller can use its own measured E1.
    ref_time = table["t_C_over_hbar"] * table["E1_over_C"]
    beta = table["beta_rad"]
    rate = center / np.hypot(center*np.cos(beta), np.sin(beta))**3
    clock = cumulative_trapezoid(rate, ref_time, initial=0)
    return clock[-1], PchipInterpolator(clock/clock[-1], table["u"])


def fixed_axis_series(center, order):
    """Return E1*T2/hbar and the Chebyshev envelope in x=t/T2 for one turn."""
    import numpy as np
    from numpy.polynomial import Chebyshev
    from scipy.integrate import cumulative_simpson

    def clock_weight(u):
        a = 1 - u
        q = np.hypot(a, u)
        return center * (a*a + u*q*q) / np.hypot(center*a*q, u)**3

    # v=sin(phi/2)^2 resolves the square roots at both ends of arccos.
    phi = np.linspace(0, np.pi, max(2049, 32*order + 1))
    v = np.sin(phi/2)**2
    dv = np.sin(phi)/2
    density = clock_weight(v) * dv
    clock = cumulative_simpson(density, x=phi, initial=0)
    remaining = cumulative_simpson(density[::-1], x=phi, initial=0)[::-1]
    angle = 2*np.arctan2(np.sqrt(clock), np.sqrt(remaining))
    coeff = np.zeros(order+1)
    coeff[:2] = (0.5, -0.5)
    for n in range(2, order+1):
        moment = 2*np.trapezoid(np.sin(n*angle)*dv, x=phi)/(np.pi*n)
        coeff[n % 2] += moment
        coeff[n] = -moment

    envelope = Chebyshev(coeff, domain=[0, 1], window=[1, -1])
    residual = envelope.deriv()(v)*clock_weight(envelope(v))/clock[-1] - 1
    return math.sqrt(15)*clock[-1]/2, envelope, float(np.max(np.abs(residual)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--center", type=float, default=1.0, help="positive calibration ratio eta0/E1")
    method = parser.add_mutually_exclusive_group()
    method.add_argument("--reference-clock", action="store_true", help="retime the r0=1 pulse table (requires NumPy and SciPy)")
    method.add_argument("--order", type=int, help="use the general series truncated at this degree (requires NumPy and SciPy)")
    parser.add_argument("--ratio", type=float, help="actual eta/E1 on the calibrated pulse")
    parser.add_argument("--e1-mhz", type=float, default=10.0, help="E1/h in MHz")
    parser.add_argument("--c-ghz", type=float, default=1.0, help="C/h in GHz")
    parser.add_argument("--rate", type=float, default=2.0, help="sample rate in GSa/s")
    parser.add_argument("output", type=Path, help="CSV of normalized coupling magnitudes")
    args = parser.parse_args()
    ratio = args.center if args.ratio is None else args.ratio
    if not all(math.isfinite(v) and v > 0 for v in (args.center, ratio, args.e1_mhz, args.c_ghz, args.rate)):
        parser.error("energies, ratio and sample rate must be finite and positive")

    if args.reference_clock:
        duration, envelope = pulse_from_reference(args.center)
    elif args.order is None and args.center in PULSES:
        duration, numerator, denominator = PULSES[args.center]

        def envelope(x):
            z = 2*x - 1
            return x + x*(1-x)*polynomial(numerator, z)/polynomial(denominator, z)
    else:
        if args.order is not None and args.order < 2:
            parser.error("--order must be at least 2")
        degrees = (args.order,) if args.order is not None else (16, 32, 64, 128, 256, 512)
        for degree in degrees:
            duration, envelope, error = fixed_axis_series(args.center, degree)
            if error < 1e-7:
                break
        if not math.isfinite(error) or error >= 1:
            parser.error("sampled clock residual too large to verify monotone playback; increase --order")
        print(f"Degree {degree}, maximum sampled relative clock residual {error:.3g}")
    target_ns = 1000 * duration / (2 * math.pi * args.e1_mhz)
    count = round(target_ns * args.rate)
    if count < 1:
        parser.error("pulse shorter than half the sample period")
    peak = ratio * args.e1_mhz / (1000 * args.c_ghz)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("sample", "t_start_ns", "d_over_C", "abs_t1_over_C", "abs_t2_over_C", "abs_t3_over_C"))
        for index in range(count):
            x = (index + 0.5) / count
            u = envelope(x)
            writer.writerow((index, f"{index / args.rate:.12g}", 0,
                             f"{peak * (1-u):.10f}", f"{1-u:.10f}", f"{u:.10f}"))
    print(f"{count} samples, target {target_ns:.9f} ns, playback {count / args.rate:.9f} ns")
    print(f"Sample rate for exact target duration with this buffer: {count / target_ns:.10f} GSa/s")


if __name__ == "__main__":
    main()
