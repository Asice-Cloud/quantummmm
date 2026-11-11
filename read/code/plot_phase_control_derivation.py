"""Figures for the phase-control derivation, from preserved validation data.

No protocol optimization or full-model propagation is repeated. Figure 3
uses the analytically proved idle-time law; it is not an experimental fit.
"""
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_phase_document_mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from plot_parallel_transport_frame import configure_style

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT/"dynamic/data"
OUT = ROOT/"dynamic/figures/phase_control"


def save(fig, name):
    for extension in ("png", "pdf"):
        fig.savefig(OUT/f"{name}.{extension}", dpi=180)
    plt.close(fig)


def main():
    configure_style()
    OUT.mkdir(parents=True, exist_ok=True)
    smoothing = json.loads((DATA/"series_smoothing_validation.json").read_text())
    phase = json.loads((DATA/"phase_protocol_design.json").read_text())
    with np.load(DATA/"phase_protocol_trace.npz") as data:
        trace = {key: data[key] for key in data.files}

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
    s = np.linspace(0, 1, 501)
    delta = smoothing["delta"]
    for k in (0., .5, 1.):
        axes[0].plot(s, delta*(1-k+6*k*s*(1-s)), label=fr"$\kappa={k:g}$")
    axes[0].set(title="固定轴条件与平滑波形", xlabel="$s=t/T_2$", ylabel=r"$\delta(s)$")
    axes[0].legend(fontsize=10)
    for key, label in (("original", "原始级数"), ("fixed", "固定参考的偏离级数"),
                       ("energy", "保留实际能量的偏离级数")):
        rows = smoothing["series"]["1.0"][key]["convergence"]
        axes[1].semilogy([r["order"] for r in rows], [r["peak_error"] for r in rows],
                         "o-", ms=3, label=label)
    axes[1].set(title=r"$\kappa=1$：同一传播的三种展开", xlabel="截断阶数",
                ylabel="逐时采样最大矩阵差")
    axes[1].legend(fontsize=9)
    rows = smoothing["scan"]
    kappas = np.array([r["kappa"] for r in rows])
    axes[2].plot(kappas, [r["mixing"] for r in rows], "o-", ms=3, label="独立二维传播")
    axes[2].plot(kappas, kappas**2*smoothing["response"]["transverse_norm"]**2,
                 "--", label="级数的一阶振幅预测")
    axes[2].set(title="偏离原参考分支的末端转移", xlabel=r"$\kappa$", ylabel=r"$P_N$")
    axes[2].legend(fontsize=9)
    for ax in axes:
        ax.grid(alpha=.2)
    fig.suptitle(r"文献给出常 $\delta$ 可解参考；级数处理实际波形的偏离", fontsize=16)
    save(fig, "methods_and_series")

    fig, axes = plt.subplots(3, 1, figsize=(12.5, 9), sharex=True, constrained_layout=True)
    t = trace["t"]
    control = trace["controls"]
    for column, label in ((0, "$d/C$"), (1, r"$u_2/C=u_1/\eta$"), (2, "$u_3/C$")):
        axes[0].plot(t, control[:, column]/100, label=label, lw=2)
    axes[0].set(ylabel="归一化耦合", ylim=(-.05, 1.45), title="保持原联动：前进—返回—再前进，插入两次正时间停留")
    axes[0].legend(loc="upper right", ncol=3, fontsize=10)
    offset = 0.
    labels = {"I": "I", "go": "前进", "hold_yb": "Y 停留", "back": "返回",
              "hold_za": "Z 停留", "III": "III"}
    for row in phase["schedule"]:
        end = offset+row["duration"]
        for ax in axes:
            ax.axvline(offset, color="gray", alpha=.25, lw=.8)
        axes[0].text((offset+end)/2, 1.05, labels[row["name"]], ha="center", fontsize=10)
        offset = end
    for i, label in enumerate((r"$\langle X\rangle$", r"$\langle Y\rangle$", r"$\langle Z\rangle$")):
        axes[1].plot(t, trace["bloch_low"][:, i], label=label, lw=1.8)
    axes[1].set(ylabel="Bloch 分量", title=r"连续低能基底中的过程：初态 $|+X\rangle$，中间允许混合")
    axes[1].legend(loc="lower right", ncol=3, fontsize=10)
    axes[2].semilogy(t, np.maximum(trace["leak_spec"], 1e-16), label="瞬时谱子空间外概率")
    axes[2].semilogy(t, np.maximum(trace["leak_ref"], 1e-16), label="参考辅助子空间外概率", alpha=.8)
    axes[2].set(ylabel="最坏输入的泄漏概率", xlabel=r"$t$（单位 $\hbar/E_1$）", ylim=(1e-12, 2e-4),
                title="完整模型的辅助激发单独检查")
    axes[2].legend(loc="lower right", fontsize=10)
    for ax in axes:
        ax.grid(alpha=.2)
    fig.suptitle(r"级数设计出的名义协议：末端 $D\simeq e^{-i\Gamma_0 Z}$，$\Gamma_0=0.04613$", fontsize=16)
    save(fig, "phase_protocol")

    gamma0 = phase["synthesis"]["gamma0"]
    wait = np.linspace(0, np.pi, 501)
    gamma = gamma0-wait
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    axes[0].plot(wait, gamma, label=r"$\Gamma(w)=\Gamma_0-w$")
    axes[0].plot(wait, 2*gamma, "--", label=r"相对相位 $2\Gamma(w)$")
    for row in phase["phase_tuning"]:
        axes[0].scatter(row["initial_wait"], row["realized_gamma_mod_global_phase"], s=35, zorder=4)
    axes[0].set(title="核心脉冲固定，仅增加起点等待", xlabel=r"$w$（单位 $\hbar/E_1$）",
                ylabel="连续选取的相位（弧度）")
    axes[0].legend(fontsize=11)
    axes[0].grid(alpha=.2)
    angle = 2*gamma
    axes[1].plot(np.cos(angle), np.sin(angle), lw=2)
    for index in (0, 100, 220, 350):
        j = min(index+12, len(angle)-1)
        axes[1].annotate("", xy=(np.cos(angle[j]), np.sin(angle[j])),
                          xytext=(np.cos(angle[index]), np.sin(angle[index])),
                          arrowprops=dict(arrowstyle="->", color="#2374BC", lw=1.5))
    axes[1].scatter(np.cos(angle[0]), np.sin(angle[0]), s=50, label="$w=0$")
    axes[1].axhline(0, color="gray", lw=.6)
    axes[1].axvline(0, color="gray", lw=.6)
    axes[1].set(aspect="equal", xlim=(-1.15, 1.15), ylim=(-1.15, 1.15),
                xlabel=r"$\langle X\rangle$", ylabel=r"$\langle Y\rangle$",
                title=r"动力学 $D(w)$ 作用于 $|+X\rangle$：可控的赤道相位")
    axes[1].legend(fontsize=10)
    fig.suptitle("解析等待定律：保留并调节相位，无需将相位设成零", fontsize=16)
    save(fig, "phase_tuning")
    print(OUT)


if __name__ == "__main__":
    main()
