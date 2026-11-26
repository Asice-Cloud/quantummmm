"""State and precession-axis deviations on one frozen one-turn pulse."""
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.spatial.transform import Rotation

from analyze_fixed_E_ratio import axes
from plot_calibrated_bloch_spheres import AXES, INK, MUTED, N0, camera, sphere, stages
from scan_calibrated_ratio_dynamics import DELTA, configure_style, pulse, save
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


def trajectories():
    p_values = np.array([.99, 1., 1.01])  # p = r/r0, with r0 = 1.
    x = np.linspace(0, 1, 1201)
    v, clock, phase = pulse(1.)
    time = x*clock[-1]
    q = np.hypot(v, 1-v)
    k1 = cumulative_simpson(v*v/q, x=clock, initial=0)
    u, phi, k1 = PchipInterpolator(clock, np.stack([v, phase, k1]), axis=1)(time)
    s = np.arctan2(u, (1-u)*np.hypot(u, 1-u))
    third_rotation = Rotation.from_rotvec(2*time[:, None]*AXES[1])
    paths = []
    tilt = []
    for p in p_values:
        angle = 2*(phi+(p-1)*k1)
        first = np.column_stack((np.cos(angle), np.sin(angle), np.zeros_like(angle)))

        def bloch_rhs(angle_s, state):
            field = np.array([0, np.sin(angle_s), p*np.cos(angle_s)])/DELTA
            return np.cross(field, state)

        sol = solve_ivp(bloch_rhs, (s[0], s[-1]), first[-1], t_eval=s,
                        method="DOP853", rtol=2e-12, atol=2e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        middle = sol.y.T
        paths.append(np.stack([first, middle, third_rotation.apply(middle[-1])]))
        tilt.append(np.rad2deg(axes(s, p)[1]-np.arctan(DELTA)))
    paths = np.asarray(paths)
    tilt = np.asarray(tilt)
    ref = paths[1]
    distance = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(ref, paths), axis=-1),
                                     (ref*paths).sum(axis=-1)))

    # Pull Z back into the initial logical basis and integrate to obtain k(s).
    rot_x = Rotation.from_rotvec(-s[:, None]*AXES[0])
    rot_n = Rotation.from_rotvec(4*s[:, None]*N0)
    rot_first = Rotation.from_rotvec(2*phi[-1]*AXES[2])
    direction = rot_first.inv().apply(rot_n.inv().apply(rot_x.inv().apply(AXES[2])))
    middle_k = k1[-1]*AXES[2]+cumulative_simpson(
        np.cos(s[:, None])*direction/(2*DELTA), x=s, axis=0, initial=0)
    final_k = k1[-1]*AXES[2]+rot_first.inv().apply(
        15*np.pi/32*N0+np.sqrt(15)/8*AXES[1])
    np.testing.assert_allclose(middle_k[-1], final_k, atol=1e-10)
    response = np.rad2deg(.02*np.r_[k1, np.linalg.norm(middle_k[1:, 1:], axis=1),
                                     np.full(len(x)-1, np.linalg.norm(final_k[1:]))])
    np.testing.assert_allclose(np.linalg.norm(paths, axis=-1), 1, atol=1e-11, rtol=0)
    np.testing.assert_allclose(ref, stages(1., x, v, clock, phase), atol=1e-10)
    np.testing.assert_allclose(paths[:, :-1,-1], paths[:, 1:,0], atol=1e-12)
    np.testing.assert_allclose(np.ptp(distance[:, 2], axis=1), 0, atol=2e-11)
    return p_values, x, paths, tilt, distance, response


def draw():
    p_values, x, paths, tilt, distance, response = trajectories()
    colors = ("#196ba4", "#233b48", "#c05a29")
    styles = ("-", ":", "--")
    markers = ("v", "o", "^")
    fig = plt.figure(figsize=(12.5, 7.6))
    fig.subplots_adjust(left=.075, right=.971, top=.78, bottom=.11, wspace=.35, hspace=.34)
    grid = fig.add_gridspec(2, 6, height_ratios=[1.55, 1])
    fig.text(.075, .945, "同一条固定轴脉冲，对 1% 比值漂移有多敏感？",
             color=INK, fontsize=20, weight="bold")
    fig.text(.075, .895, r"只在 $r_0=1$ 标定　·　固定 $E_1$、包络与段长 $T$　·　初态 $|+X\rangle$　·　球面坐标取平行输运逻辑标架",
             color=MUTED, fontsize=11)
    handles = [Line2D([], [], color=c, lw=2, ls=ls, marker=m, markersize=6,
                      label=fr"$r={p:.2f}$") for p,c,ls,m in zip(p_values,colors,styles,markers)]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.066,.845),
               ncol=3, frameon=False, fontsize=10.5, handlelength=2.7, columnspacing=2.4)
    fig.text(.51,.845,"符号标出段末态，浅线位于球背。",va="center",color=MUTED,fontsize=10)
    view = camera([-.85,-1.65,.92])
    for j, title in enumerate(("第一段　绕 Z 轴", "第二段　失配使进动轴偏转", "第三段　共同绕 Y 轴")):
        ax = fig.add_subplot(grid[0, 2*j:2*j+2])
        sphere(ax, view)
        ax.set_title(title, fontsize=12, pad=5, color=INK)
        projected = paths[:, j] @ view.T
        for front in (False, True):
            for i in (0,2,1):
                xy = projected[i,:,:2].copy()
                xy[(projected[i,:,2] >= 0) != front] = np.nan
                ax.plot(*xy.T, color=colors[i], ls=styles[i], lw=(2.8,1.15,1.8)[i],
                        alpha=1 if front else .40, zorder=5 if front else 4)
        for i in (0,2,1):
            ax.plot(*projected[i,-1,:2], marker=markers[i], ms=6, color=colors[i],
                    mec="white", mew=.6, zorder=6)
    left = fig.add_subplot(grid[1,:3])
    right = fig.add_subplot(grid[1,3:])
    for ax in (left,right):
        ax.spines[["top","right"]].set_visible(False)
        for side in ("bottom","left"):
            ax.spines[side].set_color("#b2bfc7")
        ax.grid(axis="y", lw=.6, color="#dbe2e6")
        ax.tick_params(labelsize=9, length=2.5, color=MUTED)
    left.set_title("瞬时进动轴相对校准轴的有符号偏角", fontsize=12, color=INK)
    left.set(xlim=(0,1), xticks=[0,.25,.5,.75,1], xlabel="第二段内时间 / T", ylabel="能量标架中的偏角（°）")
    right.set_title("同一时刻，实际态与校准态的球面夹角", fontsize=12, color=INK)
    right.set(xlim=(0,3), ylim=(0,distance.max()*1.1), xticks=[0,1,2,3], xlabel="从第一段起点计时 / T", ylabel="态夹角（°）")
    total_x = np.r_[x, 1+x[1:], 2+x[1:]]
    for i in (0,2,1):
        left.plot(x, tilt[i], color=colors[i], ls=styles[i], lw=1.9)
        if i != 1:
            d = distance[i]
            right.plot(total_x, np.r_[d[0], d[1,1:], d[2,1:]], color=colors[i],
                       ls=styles[i], lw=2.1)
    for boundary in (1,2):
        right.axvline(boundary, color="#9eaeb6", ls=":", lw=.9, zorder=0)
    at = np.linspace(0, len(total_x)-1, 16, dtype=int)
    right.plot(total_x[at], response[at], "o", ms=4.2, mfc="white", mec="#424e55",
               mew=.8, label="一阶解析响应")
    right.legend(loc="lower right", frameon=False, fontsize=9)
    for i in (0,2):
        print(f"r={p_values[i]}: axis {np.max(np.abs(tilt[i])):.6f} deg, "
              f"stage ends {distance[i,:,-1]} deg")
    print(f"Linear prediction at all stage ends: {response[::len(x)-1][1:]} deg")
    save(fig, "fixed_pulse_bloch_stability")


if __name__ == "__main__":
    configure_style()
    draw()
