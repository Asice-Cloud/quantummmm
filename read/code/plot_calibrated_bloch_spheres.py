"""Bloch-sphere orbits and directional occupancy for individually calibrated ratios."""
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from scan_calibrated_ratio_dynamics import configure_style, pulse, save, trace
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D

AXES = np.eye(3)
N0 = np.array([1., 0., np.sqrt(15)])/4
TIME = LinearSegmentedColormap.from_list("elapsed", ["#193d83", "#007e99", "#009b81", "#d98715", "#972e36"])
INK = "#17334a"
MUTED = "#5f7180"
HEADINGS = ["第一段  ·  绕 Z 转动", "第二段  ·  能量标架中绕固定轴", "第三段  ·  绕 Y 转动"]


def stages(r, x, v, clock, phase):
    """All vectors are expressed in the same parallel-transport frame."""
    tau = clock[-1]*x
    u = PchipInterpolator(clock, v)(tau)
    phi = PchipInterpolator(clock, phase)(tau)
    first = np.column_stack([np.cos(2*phi), np.sin(2*phi), np.zeros_like(phi)])
    beta = np.arctan2(u, r*(1-u)*np.hypot(u, 1-u))
    entry = np.array([np.cos(2*phase[-1]), np.sin(2*phase[-1]), 0])
    moving = Rotation.from_rotvec(4*beta[:, None]*N0).apply(entry)
    second = Rotation.from_rotvec(-beta[:, None]*AXES[0]).apply(moving)
    end_angle = 2*(phase[-1]+tau)
    third = np.column_stack([np.cos(end_angle), np.zeros_like(phi), -np.sin(end_angle)])
    return np.stack([first, second, third])


def camera(view):
    normal = np.asarray(view)/np.linalg.norm(view)
    right = np.cross(AXES[2], normal)
    right /= np.linalg.norm(right)
    return np.stack([right, np.cross(normal, right), normal])


def surface_grid(size, view):
    coord = np.linspace(-1, 1, size)
    a, b = np.meshgrid(coord, coord)
    inside = a*a + b*b <= 1
    depth = np.sqrt(np.maximum(0, 1-a*a-b*b))
    world = np.stack([a, b, depth], axis=-1) @ view
    base = .90+.085*np.clip(.62*depth-.22*a+.35*b, 0, 1)
    rgb = np.stack([base, base+.009, base+.018, inside], axis=-1)
    return world, inside, rgb


def sphere(ax, view, rgba=None):
    if rgba is None:
        _, _, rgba = surface_grid(255, view)
    ax.imshow(rgba, extent=(-1, 1, -1, 1), origin="lower",
              interpolation="bilinear", zorder=0)
    theta = np.linspace(0, 2*np.pi, 321)
    circles = []
    for lat in np.deg2rad([-60, -30, 0, 30, 60]):
        circles.append(np.column_stack([np.cos(lat)*np.cos(theta), np.cos(lat)*np.sin(theta),
                                        np.sin(lat)*np.ones_like(theta)]))
    for lon in np.deg2rad(range(0, 180, 30)):
        circles.append(np.column_stack([np.cos(lon)*np.cos(theta), np.sin(lon)*np.cos(theta),
                                        np.sin(theta)]))
    for circle in circles:
        xy = circle @ view.T
        xy[xy[:, 2]<0, :2] = np.nan
        ax.plot(xy[:, 0], xy[:, 1], color="#708b9a", lw=.65, alpha=.43, zorder=1)
    ax.add_patch(plt.Circle((0,0), 1, fill=False, edgecolor="#8ba2ae", lw=1))
    for axis, name in zip(AXES, "XYZ"):
        direction = axis @ view.T
        sign = 1 if direction[2] > 0 else -1
        pos = direction[:2]*sign
        label = ("+" if sign>0 else "−")+name
        ax.plot(*pos, ".", ms=3, color=MUTED)
        ax.text(*(pos*1.20), label, fontsize=9, color=INK, ha="center", va="center",
                bbox=dict(facecolor="white", edgecolor="none", alpha=.8, pad=.4), zorder=3)
    ax.set(xlim=(-1.16, 1.16), ylim=(-1.15, 1.15), aspect="equal")
    ax.axis("off")


def orbit(ax, vectors, view, x):
    proj = vectors @ view.T
    segments = np.stack([proj[:-1, :2], proj[1:, :2]], axis=1)
    behind = (proj[:-1, 2]+proj[1:, 2]) < 0
    colors = TIME((x[:-1]+x[1:])/2)
    for mask, width, alpha in ((behind, 2., .42), (~behind, 4., 1.)):
        collection = LineCollection(segments[mask], colors=colors[mask], alpha=alpha,
                                    linewidth=width, capstyle="round", zorder=4)
        ax.add_collection(collection)
    ax.plot(*proj[0,:2], "o", ms=8.2, mfc="white", mec=INK, mew=1.6, zorder=6)
    ax.plot(*proj[-1,:2], "D", ms=6.6, mfc="#9f2d35", mec="white", mew=.9, zorder=7)


def single_ratio(view):
    x = np.linspace(0, 1, 901)
    v, clock, phi = pulse(1)
    paths = stages(1, x, v, clock, phi)
    fig = plt.figure(figsize=(11.3, 6.05))
    fig.subplots_adjust(left=.069, right=.972, top=.85, bottom=.195, wspace=.19, hspace=.10)
    grid = fig.add_gridspec(2, 3, height_ratios=[3.2, 1])
    fig.text(.07,.955,"一次编织在 Bloch 球上走过的路径",weight="bold",fontsize=19,color=INK)
    fig.text(.07,.905,r"$r=1$　·　初态 $|+X\rangle$　·　三段等时　·　平行输运逻辑标架",
             color=MUTED,fontsize=11)
    for j, vec in enumerate(paths):
        ax = fig.add_subplot(grid[0,j])
        sphere(ax, view)
        orbit(ax, vec, view, x)
        ax.set_title(HEADINGS[j], fontsize=12, pad=2, color=INK)
        strip = fig.add_subplot(grid[1,j])
        points = np.column_stack([x, vec[:,0]])
        strip.add_collection(LineCollection(np.stack([points[:-1], points[1:]],axis=1),
                                            colors=TIME(x[:-1]), linewidths=2.5, capstyle="round"))
        strip.axhline(0, color="#afbec6", lw=.65)
        strip.set(xlim=(0,1), ylim=(-1.12,1.12), xticks=[0,.5,1], yticks=[-1,0,1])
        strip.tick_params(labelsize=9, length=2.5, color="#a4b3b9")
        strip.spines[["right","top"]].set_visible(False)
        for spine in ("bottom","left"):
            strip.spines[spine].set_color("#b4c1c8")
        if j==0:
            strip.set_ylabel(r"$\langle X\rangle$", fontsize=12)
        else:
            strip.tick_params(labelleft=False)
    cb = fig.colorbar(ScalarMappable(Normalize(0,1),TIME), cax=fig.add_axes([.08,.070,.33,.014]),
                      orientation="horizontal", ticks=[0,.5,1])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2,labelsize=9)
    fig.text(.08,.105,"各段内经过的时间比例",color=MUTED,fontsize=10)
    fig.text(.48,.081,"○  段首      ◆  段末      细浅线为球背轨迹",color=INK,fontsize=11)
    save(fig, "calibrated_bloch_path")


def local_ratio_paths():
    ratios = (.99, 1., 1.01)
    colors = ("#196caa", "#273d49", "#c95c25")
    styles = ("-", ":", "--")
    markers = ("v", "o", "^")
    x = np.linspace(0, 1, 1001)
    paths = []
    endpoint_angles = []
    for r in ratios:
        v, clock, phase = pulse(r)
        paths.append(stages(r, x, v, clock, phase))
        endpoint_angles.append(2*np.array([phase[-1], phase[-1], phase[-1]+clock[-1]]))
    paths = np.asarray(paths)
    reference = paths[1]
    distance = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(reference, paths), axis=-1),
                                     np.sum(reference*paths, axis=-1)))
    expected = np.asarray(endpoint_angles) - endpoint_angles[1]
    np.testing.assert_allclose(distance[:, :, -1], np.rad2deg(np.arccos(np.cos(expected))), atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(paths, axis=-1), 1, atol=2e-14, rtol=0)
    np.testing.assert_allclose(paths[:, :-1, -1], paths[:, 1:, 0], atol=2e-13, rtol=0)

    fig = plt.figure(figsize=(12, 7.1))
    fig.subplots_adjust(left=.073, right=.97, top=.79, bottom=.185, wspace=.21, hspace=.22)
    grid = fig.add_gridspec(2, 3, height_ratios=[2.6, 1])
    view = camera([-.85, -1.65, .92])
    fig.text(.073, .94, "比值改变 1%，Bloch 球上的轨迹偏离多少？",
             fontsize=20, weight="bold", color=INK)
    fig.text(.073, .894, r"各比值分别校准一圈固定轴波形　·　初态 $|+X\rangle$　·　三段等时　·　平行输运逻辑标架",
             fontsize=11, color=MUTED)
    handles = [Line2D([], [], color=c, linestyle=ls, marker=m, lw=2, markersize=6.5,
                      label=fr"$r={r:.2f}$") for r, c, ls, m in zip(ratios, colors, styles, markers)]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.067,.844), ncol=3,
               frameon=False, fontsize=10.5, handlelength=2.8, columnspacing=1.9)
    fig.text(.50, .844, "符号标出各段终点，浅色轨迹位于球背。", va="center", fontsize=10, color=MUTED)

    for j, title in enumerate(HEADINGS):
        ax = fig.add_subplot(grid[0, j])
        sphere(ax, view)
        ax.set_title(title, fontsize=12, color=INK, pad=2)
        # The paths of stages I and III share great circles. Draw the reference
        # as a thin dotted line so that coincident arcs remain legible.
        projected = paths[:, j] @ view.T
        for front in (False, True):
            for i in (0, 2, 1):
                xy = projected[i, :, :2].copy()
                xy[(projected[i, :, 2] >= 0) != front] = np.nan
                ax.plot(*xy.T, color=colors[i], ls=styles[i], lw=(2.8, 1.15, 1.8)[i],
                        alpha=1 if front else .43, zorder=5 if front else 4)
        for i in (0, 2, 1):
            ax.plot(*projected[i,-1,:2], marker=markers[i], ms=6.8, color=colors[i],
                    mec="white", mew=.75, zorder=6)

        strip = fig.add_subplot(grid[1, j])
        for i in (0, 2):
            strip.plot(x, distance[i, j], color=colors[i], ls=styles[i], lw=2)
        strip.set(xlim=(0, 1), ylim=(-.12, 5.15), xticks=[0, .5, 1], yticks=[0, 2, 4])
        strip.grid(axis="y", color="#dbe2e6", lw=.7)
        strip.spines[["top", "right"]].set_visible(False)
        for side in ("bottom", "left"):
            strip.spines[side].set_color("#b1bfc7")
        strip.tick_params(labelsize=9, length=2, color="#a2b0ba")
        strip.set_xlabel("段内时间比例", fontsize=10, color=MUTED)
        if j == 0:
            strip.set_ylabel("与基准态的夹角（°）", fontsize=10, color=INK)
        strip.text(.00, -.60, "段末", color=MUTED, fontsize=10, transform=strip.transAxes)
        for i, left in ((0,.19),(2,.59)):
            strip.text(left, -.60, f"{ratios[i]:.2f}：{distance[i,j,-1]:.2f}°",
                       color=colors[i], fontsize=10, transform=strip.transAxes)
    save(fig, "calibrated_bloch_local_ratio")


def directional_map():
    ratios = np.geomspace(.1, 10, 401)
    x = (np.arange(600)+.5)/600
    points = np.empty((3,len(ratios),len(x),3))
    for k, r in enumerate(ratios):
        v, clock, phase = pulse(r)
        points[:,k] = stages(r,x,v,clock,phase)
    # Counts inside equal-solid-angle spherical caps, independent of map projection.
    trees = [cKDTree(stage.reshape(-1,3)) for stage in points]
    maps = []
    view0 = np.array([1.05,1.42,.93])
    for view in (camera(view0),camera(-view0)):
        world, inside, base = surface_grid(245,view)
        row = []
        for tree in trees:
            counts = tree.query_ball_point(world[inside],2*np.sin(np.deg2rad(5)/2),
                                           return_length=True)
            row.append(100*counts/tree.n)
        maps.append((view,inside,base,row))
    max_percent = max(max(p.max() for p in row) for _,_,_,row in maps)
    norm = LogNorm(.01, 10)
    fig, axes = plt.subplots(2,3,figsize=(10.6,7.0))
    fig.subplots_adjust(left=.093,right=.971,top=.84,bottom=.135,wspace=.04,hspace=-.015)
    fig.text(.065,.94,"哪些球面方向被扫过？",weight="bold",fontsize=19,color=INK)
    fig.text(.065,.895,r"$0.1 \leq r \leq 10$　·　401 个逐点校准的比值　·　每段按归一化时间均匀取样",
             fontsize=11,color=MUTED)
    cmap = plt.get_cmap("viridis")
    for i, (view,inside,base,row) in enumerate(maps):
        for j, percent in enumerate(row):
            ax = axes[i,j]
            rgba = base.copy()
            seen = inside.copy()
            seen[inside] = percent>0
            rgba[seen] = cmap(norm(np.maximum(percent[percent>0], norm.vmin)))
            sphere(ax,view,rgba)
            if i==0:
                ax.set_title(HEADINGS[j], fontsize=12, pad=1)
    fig.text(.069,.64,"正向\n视角",ha="center",fontsize=11,color=MUTED)
    fig.text(.069,.30,"反向\n视角",ha="center",fontsize=11,color=MUTED)
    ticks = [.01,.03,.1,.3,1,3,10]
    cb = fig.colorbar(ScalarMappable(norm,cmap),cax=fig.add_axes([.18,.086,.64,.017]),
                      orientation="horizontal",ticks=ticks,extend="max" if max_percent>10 else "neither")
    cb.ax.set_xticks(ticks,labels=[str(v) for v in ticks])
    cb.ax.minorticks_off()
    cb.outline.set_visible(False)
    cb.set_label("与该方向相距 5° 以内的采样占比（%）",fontsize=10)
    print(f"Maximum sampled cap occupancy: {max_percent:.4f}%")
    save(fig,"calibrated_bloch_coverage")


def verify():
    x = np.linspace(0,1,401)
    for r in np.geomspace(.1,10,21):
        v, clock, phase = pulse(r)
        paths = stages(r,x,v,clock,phase)
        mx = np.r_[paths[0,:,0],paths[1,1:,0],paths[2,1:,0]]
        np.testing.assert_allclose(mx,trace(r,x,v,clock,phase),atol=2e-13,rtol=0)
        np.testing.assert_allclose(np.linalg.norm(paths,axis=-1),1,atol=2e-14,rtol=0)
        np.testing.assert_allclose(paths[:-1,-1],paths[1:,0],atol=2e-13,rtol=0)
    print("Confirmed Bloch norm, stage continuity, and X projection at 21 ratios.")


if __name__ == "__main__":
    configure_style()
    verify()
    single_ratio(camera([1.05,1.42,.93]))
    local_ratio_paths()
    directional_map()
