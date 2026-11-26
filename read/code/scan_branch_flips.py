"""Fixed-pulse precession-branch readout and its odd-insertion expansion."""
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.signal import find_peaks

from analyze_fixed_E_ratio import axes, DELTA, configure_style
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
L = np.pi / 2


def series(ratios, samples=2049):
    s = np.linspace(0, L, samples)
    _, _, speed, omega = axes(s, ratios[:, None])
    phase = cumulative_simpson(omega, x=s, initial=0)
    kernel = 0.5 * speed * np.exp(-2j * phase)
    prev = np.ones_like(kernel)
    odd = np.zeros(len(ratios), complex)
    probs = []
    for m in range(1, 6):
        term = kernel * prev.conj()
        prev = (cumulative_simpson(term.real, x=s, initial=0)
                + 1j * cumulative_simpson(term.imag, x=s, initial=0))
        if m % 2:
            odd += (-1)**(m//2) * prev[:, -1]
            probs.append(abs(odd)**2)
    return np.column_stack(probs)


def bloch(ratios):
    # In parallel-transport coordinates, F(0)=I and F(L) maps +Z to +Y.
    initial_angle = axes(0, ratios)[1]
    final_angle = axes(L, ratios)[1]
    initial = np.array([np.sin(initial_angle), np.zeros_like(ratios), np.cos(initial_angle)])

    def rhs(s, vec):
        x, y, z = vec.reshape(3, -1)
        hy = np.sin(s)/DELTA
        hz = ratios*np.cos(s)/DELTA
        return np.array([hy*z-hz*y, hz*x, -hy*x]).ravel()

    sol = solve_ivp(rhs, [0, L], initial.ravel(), t_eval=[L], method='DOP853',
                    rtol=2e-12, atol=2e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    final = sol.y[:, -1].reshape(3, -1)
    np.testing.assert_allclose(np.linalg.norm(final, axis=0), 1, atol=1e-10, rtol=0)
    readout_axis = np.array([np.sin(final_angle), np.cos(final_angle), np.zeros_like(ratios)])
    return np.sum((final-readout_axis)**2, axis=0)/4


def probabilities(ratios, samples=2049):
    return np.column_stack([bloch(ratios), series(ratios, samples)])


def scan(ratios, samples):
    batches = np.array_split(ratios, (len(ratios) + 31)//32)
    return np.vstack([probabilities(chunk, samples) for chunk in batches])


def retained_amplitude(r, first_probability):
    angle = abs(np.arctan(DELTA*r)-np.arctan(DELTA/r**2))/2
    return np.divide(np.sqrt(first_probability), angle, where=angle > 0,
                     out=np.full_like(angle, 1/3))


def summarize(r, values):
    def row(ratio):
        return probabilities(np.array([ratio]))[0]

    for interval in ((.1, 1), (1, 10)):
        print('P = 1%', brentq(lambda t: row(t)[0]-.01, *interval))
    fraction = retained_amplitude(r, values[:, 1])
    i = fraction.argmin()
    optimum = minimize_scalar(lambda t: retained_amplitude(t, row(t)[1]),
                              bounds=(r[i-1], r[i+1]), method='bounded')
    print('minimum retained first-order amplitude', optimum.x, optimum.fun, row(optimum.x))
    for tolerance in (0.01, 0.001):
        for col in (1, 2):
            delta = np.abs(values[:, col]-values[:, 0])-tolerance
            crossings = np.flatnonzero(delta[1:]*delta[:-1] < 0)
            def threshold(ratio):
                probs = row(ratio)
                return abs(probs[col]-probs[0])-tolerance
            print('error crossings', tolerance, col,
                  [brentq(threshold, r[i], r[i+1]) for i in crossings])
    for col in range(values.shape[1]):
        for sign in (-1, 1):
            for i in find_peaks(sign*values[:, col])[0]:
                peak = minimize_scalar(lambda t: -sign*row(t)[col],
                                       bounds=(r[i-1], r[i+1]), method='bounded',
                                       options={'xatol': 1e-10})
                print('extremum', col, sign, peak.x, row(peak.x))
        err = abs(values[:, col]-values[:, 0])
        print('max error', col, r[err.argmax()], err.max())


def plot(ratios, probs):
    configure_style()
    fig, axes_plot = plt.subplots(1, 3, figsize=(12, 3.6), layout='constrained')
    population, cancellation, error = axes_plot
    styles = ['-', '--', ':', '-.']
    colors = ['#20262b', '#c15d23', '#146987', '#6c5893']
    labels = ['Bloch 方程', '一次', '至三次', '至五次']
    for j in (0, 1, 2):
        population.plot(np.log10(ratios), probs[:, j]*100, styles[j], color=colors[j],
                        label=labels[j], lw=2)
    for j in (1, 2, 3):
        residual = abs(probs[:, j]-probs[:, 0])*100
        error.plot(np.log10(ratios), np.where(residual > 1e-6, residual, np.nan),
                   styles[j], color=colors[j], label=labels[j], lw=2)
    population.set(ylabel='末端负分支占据（%）', ylim=(-1, 51))
    fraction = retained_amplitude(ratios, probs[:, 1])
    minimum = fraction.argmin()
    cancellation.plot(np.log10(ratios), fraction, color='#146987', lw=2)
    cancellation.plot(np.log10(ratios[minimum]), fraction[minimum], 'o', color='#c15d23')
    cancellation.annotate(r'$r\approx1.21$', (np.log10(ratios[minimum]), fraction[minimum]),
                          xytext=(13, 5), textcoords='offset points')
    cancellation.set(ylabel='相位叠加后的一阶振幅占比', ylim=(0, 1))
    error.set(yscale='log', ylabel='概率绝对误差（百分点）', ylim=(1e-6, 20))
    error.axhline(1, lw=.8, color='0.4')
    error.axhline(.1, lw=.8, color='0.4', ls=':')
    for ax in axes_plot:
        ax.set(xlabel=r'$\lg (\eta/E_1)$', xlim=(-1, 1))
        ax.grid(axis='y', alpha=.15)
        if ax is not cancellation:
            ax.legend(frameon=False, fontsize=9)
        ax.spines[['right', 'top']].set_visible(False)
    fig.savefig(ROOT/'dynamic/figures/branch_flip_scan.png', dpi=175)
    plt.close(fig)


def main():
    r = np.geomspace(.1, 10, 1001)
    values = scan(r, 2049)
    refined = scan(r[::2], 4097)
    print('refinement deviations', abs(values[::2]-refined).max(axis=0))
    data = np.load(ROOT/'dynamic/data/fixed_E_ratio_mechanism.npz')
    for ratio in (.1, .9, .99, 1, 1.01, 1.1, 10):
        expected = data[f'probability_{ratio:g}'][-1]
        np.testing.assert_allclose(bloch(np.array([float(ratio)]))[0], expected,
                                   atol=2e-10, rtol=0)
    np.savetxt(ROOT/'dynamic/data/branch_flip_scan.csv',
               np.column_stack((r, values, retained_amplitude(r, values[:, 1]))),
               delimiter=',', header='r,P_bloch,P_1,P_3,P_5,B1_over_d', comments='', fmt='%.13g')
    summarize(r, values)
    plot(r, values)


if __name__ == '__main__':
    main()
