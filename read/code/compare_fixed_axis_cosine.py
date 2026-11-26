"""Compare the two time schedules with identical coordinates and readout."""
from pathlib import Path

import numpy as np
from plot_fixed_axis_fidelity import fidelity_grid
from scan_calibrated_ratio_dynamics import configure_style, save
from matplotlib import pyplot as plt


def main():
    configure_style()
    cache = Path(__file__).resolve().parents[1] / "data" / "formula_grid.npz"
    with np.load(cache) as data:
        log_r, time, cosine = data["logratios"], data["lam"], data["f"]
    fixed, _, _, turns = fidelity_grid(10**log_r, time)
    center = np.argmin(abs(log_r))
    turn = turns[center]
    fig = plt.figure(figsize=(12.4, 4.5))
    grid = fig.add_gridspec(1, 4, width_ratios=(1, 1, .045, 1.03),
                            left=.064, right=.975, bottom=.155, top=.785, wspace=.28)
    fig.text(.064,.936,"相同的三段路径，两种播放速度", fontsize=18, weight="bold",color="#203c50")
    fig.text(.064,.858,"二维低能模型　·　相同的双交换重叠模 f　·　两幅热图共用 0 至 1 色标",fontsize=10.5,color="#536974")
    for j, (values, title) in enumerate(((cosine, "原文余弦包络"), (fixed, "逐比值固定轴包络"))):
        ax = fig.add_subplot(grid[0,j])
        im = ax.pcolormesh(time,log_r,values, shading="nearest", rasterized=True,
                           cmap="viridis",vmin=0,vmax=1)
        ax.axhline(0,color="white",alpha=.60,ls=":",lw=.9)
        ax.plot(turn,0,"o",mfc="none",mec="white",ms=6)
        ax.set(xlim=(0,12),ylim=(-1,1),xticks=(0,3,6,9,12),xlabel=r"$\lambda=E_1 T/\hbar$",
               yticks=(-1,-.5,0,.5,1),title=title)
        if j==0:
            ax.set_ylabel(r"$\log_{10} r$")
        else:
            ax.tick_params(labelleft=False)
    cb = fig.colorbar(im,cax=fig.add_subplot(grid[0,2]),ticks=[0,.5,1])
    cb.ax.yaxis.set_ticks_position("left")
    ax = fig.add_subplot(grid[0,3])
    ax.plot(time,cosine[center],color="#27799b",ls="--",label="余弦")
    ax.plot(time,fixed[center],color="#b35328",label="固定轴")
    ax.axvline(turn,color="#6e7980",ls=":",lw=1)
    ax.plot(turn,0,"o",ms=5,mec="#b35328",mfc="white")
    ax.set(xlim=(0,12),ylim=(-.025,1.02),xticks=(0,3,6,9,12),xlabel=r"$\lambda=E_1 T/\hbar$",
           title=r"同一截面  $r=1$",yticks=[0,.5,1])
    ax.grid(axis="y",lw=.55,color="#ced9df")
    ax.legend(frameon=False,fontsize=10)
    ax.spines[["right","top"]].set_visible(False)
    save(fig, "fixed_axis_vs_cosine_readout")


if __name__ == "__main__":
    main()
