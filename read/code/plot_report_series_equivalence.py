"""Plot ordered-series convergence to the constant-delta two-level solution."""

import os
import math
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_report_series_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_simpson

from plot_parallel_transport_frame import configure_style


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "dynamic" / "figures" / "report_series_equivalence"
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)


def cumulative_complex(values, coordinate):
    return cumulative_simpson(values.real, x=coordinate, initial=0) + 1j * cumulative_simpson(
        values.imag, x=coordinate, initial=0
    )


def series_matrix(beta, delta, order):
    phase = np.sin(beta) / (2 * delta)
    kernel = np.sin(beta) * np.exp(2j * phase) / (2 * delta)
    terms = [np.ones_like(beta, dtype=complex)]
    for _ in range(order):
        terms.append(cumulative_complex(kernel * terms[-1].conj(), beta))

    even = sum((-1) ** (m // 2) * terms[m] for m in range(0, order + 1, 2))
    odd = sum((-1) ** ((m - 1) // 2) * terms[m] for m in range(1, order + 1, 2))
    result = np.empty((len(beta), 2, 2), dtype=complex)
    result[:, 0, 0] = np.exp(-1j * phase) * even
    result[:, 0, 1] = -np.exp(-1j * phase) * odd
    result[:, 1, 0] = np.exp(1j * phase) * odd.conj()
    result[:, 1, 1] = np.exp(1j * phase) * even.conj()
    return result


def exact_matrix(beta, delta):
    k = np.sqrt(1 + delta * delta)
    theta = k * beta / (2 * delta)
    frame = np.cos(beta / 2)[:, None, None] * I2 + 1j * np.sin(beta / 2)[:, None, None] * X
    precession = np.cos(theta)[:, None, None] * I2 - (
        1j * np.sin(theta) / k
    )[:, None, None] * (Z + delta * X)
    return frame @ precession, frame


def main():
    configure_style()
    OUT.mkdir(parents=True, exist_ok=True)
    beta = np.linspace(0, np.pi / 2, 4001)
    delta = 1 / np.sqrt(15)
    exact, frame = exact_matrix(beta, delta)
    angle = np.sqrt(1 + delta * delta) * beta / (2 * delta)
    exact_mixing = (delta * np.sin(angle) / np.sqrt(1 + delta * delta)) ** 2

    orders = [1, 3, 5, 7, 9, 11, 13, 15, 17]
    calculated = {order: series_matrix(beta, delta, order) for order in orders}
    np.testing.assert_allclose(exact_mixing, np.abs((frame.conj().transpose(0, 2, 1) @ exact)[:, 1, 0]) ** 2, atol=1e-14)
    errors = [float(np.max(np.linalg.norm(calculated[order] - exact, ord=2, axis=(1, 2)))) for order in orders]
    assert errors[-1] < 1e-9, errors[-1]

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.7), constrained_layout=True)
    axes[0].plot(beta / (np.pi / 2), exact_mixing, color="#19334A", lw=2.5, label="常 $\\delta$ 闭式")
    for order, color in ((1, "#DC6846"), (3, "#C08A18"), (7, "#2374BC"), (13, "#079280")):
        candidate = calculated[order]
        mixing = np.abs((frame.conj().transpose(0, 2, 1) @ candidate)[:, 1, 0]) ** 2
        axes[0].plot(beta / (np.pi / 2), mixing, lw=1.6, color=color, label=fr"级数 $M={order}$")
    axes[0].set(xlabel=r"路径进度 $\beta/(\pi/2)$", ylabel=r"参考基底混合 $|[F^\dagger D_2]_{21}|^2$",
                title="两支干涉：全过程可混合，终点返回零")
    axes[0].legend(fontsize=9)

    bound = [np.exp(1 / (2 * delta)) * (1 / (2 * delta)) ** (m + 1) / math.factorial(m + 1)
             for m in orders]
    axes[1].semilogy(orders, errors, "o-", color="#2374BC", label="与固定轴闭式的最大矩阵差")
    axes[1].semilogy(orders, bound, "--", color="#DC6846", label="阶乘型保守余项界")
    axes[1].set(xlabel="级数截断阶数 $M$", ylabel="全过程最大谱范数差",
                title="同一波形：原 $J_m$ 级数收敛到完整矩阵")
    axes[1].legend(fontsize=9)
    for ax in axes:
        ax.grid(alpha=0.2)
    fig.suptitle(r"常 $\delta_1=1/\sqrt{15}$：文献闭式与我们的有序级数", fontsize=15)
    fig.savefig(OUT.with_suffix(".png"), dpi=180)
    fig.savefig(OUT.with_suffix(".pdf"))
    plt.close(fig)
    print(f"Max matrix error at M={orders[-1]}: {errors[-1]:.3e}")
    print(OUT)


if __name__ == "__main__":
    main()
