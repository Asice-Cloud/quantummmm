"""A true-scale 3D Bloch precession and synchronized eigenbranch phases.

Uses the same state, delta and physical waveform as the 2D animation. The
camera remains fixed, so only the state moves. The cone is the surface swept
out by the Bloch vector, not a second physical object or an energy surface.
"""

import argparse
from pathlib import Path
import shutil
import subprocess

# Reuse both the waveform and phase-clock artists of the 2D figure.
from animate_precession_phase import (
    BLUE, ORANGE, GREEN, GRAY, INK, MUTED, DELTA, FPS, OUT,
    trajectory, check_geometry, circle_panel, set_angle,
)
from plot_parallel_transport_frame import configure_style

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d import proj3d
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
from PIL import Image


PREFIX = "precession_phase_3d"
WIDTH, HEIGHT = 1200, 760
THETA = np.arctan(DELTA)
AXIS = np.array([np.sin(THETA), 0, np.cos(THETA)])
E1 = np.array([-np.cos(THETA), 0, np.sin(THETA)])
E2 = np.array([0, -1, 0])


def orbit(phi):
    phi = np.atleast_1d(phi)
    return (np.cos(THETA)*AXIS
            + np.sin(THETA)*(np.cos(phi)[:, None]*E1
                             + np.sin(phi)[:, None]*E2))


class Arrow3D(FancyArrowPatch):
    def __init__(self, start, end, **kwargs):
        super().__init__((0, 0), (0, 0), **kwargs)
        self.set_positions_3d(start, end)

    def set_positions_3d(self, start, end):
        self.points = np.array([start, end])

    def do_3d_projection(self, renderer=None):
        x, y, z = proj3d.proj_transform(*self.points.T, self.axes.get_proj())
        self.set_positions((x[0], y[0]), (x[1], y[1]))
        return float(np.min(z))

    def draw(self, renderer):
        self.do_3d_projection()
        super().draw(renderer)


def add_arrow(ax, end, color, width, scale, zorder=5):
    patch = Arrow3D(np.zeros(3), end, arrowstyle="-|>",
                    mutation_scale=scale, lw=width, color=color,
                    shrinkA=0, shrinkB=0, zorder=zorder)
    ax.add_artist(patch)
    return patch


def make_scene():
    fig = plt.figure(figsize=(12, 7.6), dpi=100, facecolor="white")
    fig.text(.035, .945, "三维进动：态向量绕固定轴画出一个圆锥", fontsize=22, weight="bold")
    fig.text(.035, .89,
             r"同一例子：$\delta_0=1/\sqrt{15}$，初态 $|+Z\rangle$，$E_1=\eta$；镜头固定，态向量运动",
             fontsize=12, color=MUTED)
    fig.text(.29, .825, "活动标架中的 Bloch 球", fontsize=17,
             ha="center", weight="bold", color=GREEN)
    ax = fig.add_axes([.005, .195, .60, .64], projection="3d", computed_zorder=False)
    ax.set_proj_type("ortho")
    ax.view_init(elev=23, azim=-67)
    ax.set(xlim=(-1.08, 1.08), ylim=(-1.08, 1.08), zlim=(-1.08, 1.30))
    ax.set_box_aspect((2.16, 2.16, 2.38), zoom=1.24)
    ax.set_axis_off()
    az = np.linspace(0, 2*np.pi, 121)
    polar = np.linspace(0, np.pi, 41)
    aa, pp = np.meshgrid(az[::3], polar[::2])
    ax.plot_surface(np.sin(pp)*np.cos(aa), np.sin(pp)*np.sin(aa), np.cos(pp),
                    color="#B7D5E7", alpha=.035, shade=False, linewidth=0, zorder=0)
    for latitude in (-.5, 0, .5):
        radius = np.sqrt(1-latitude**2)
        ax.plot(radius*np.cos(az), radius*np.sin(az), np.full_like(az, latitude),
                color=GRAY, lw=.9, alpha=.8, zorder=1)
    for a in np.linspace(0, np.pi, 4, endpoint=False):
        ax.plot(np.sin(az)*np.cos(a), np.sin(az)*np.sin(a), np.cos(az),
                color=GRAY, lw=.8, alpha=.75, zorder=1)
    for vec, label in zip(np.eye(3), ("X", "Y", "Z")):
        ax.plot(*np.array([-vec, 1.1*vec]).T, color=GRAY, lw=.9, ls=":", zorder=1)
        if label != "Z":
            ax.text(*(1.17*vec), label, color=MUTED, fontsize=11)
    whole = orbit(az)
    faces = [[np.zeros(3), a, b] for a, b in zip(whole[::3][:-1], whole[::3][1:])]
    ax.add_collection3d(Poly3DCollection(faces, facecolor=GREEN, edgecolor="none",
                                        alpha=.055, zorder=2))
    ax.plot(*whole.T, color=GREEN, lw=1.7, ls="--", alpha=.5, zorder=3)
    center = np.cos(THETA)*AXIS
    add_arrow(ax, 1.28*AXIS, INK, 2.4, 17, zorder=5)
    ax.text(*(1.31*AXIS+np.array([.025, 0, 0])), r"固定轴 $\boldsymbol{n}_0$",
            color=INK, fontsize=13, zorder=8)
    ax.plot([0, 0], [0, 0], [0, 1], color=MUTED, ls=":", lw=1.4, zorder=3)
    ax.plot([0], [0], [1], marker="o", ms=5, markerfacecolor="white",
            markeredgecolor=INK, zorder=7)
    ax.text(-.12, 0, 1.045, r"起点 $+Z$", ha="right", color=MUTED, fontsize=11, zorder=8)
    ax.plot([0], [0], [0], "o", ms=4, color=INK, zorder=9)
    ax.text(0, 0, -.1, "O", color=MUTED, fontsize=10, zorder=8)
    trail, = ax.plot([], [], [], color=GREEN, lw=3.3, zorder=6)
    radius_line, = ax.plot([], [], [], color=GREEN, lw=1.5, ls=":", zorder=7)
    dot, = ax.plot([], [], [], "o", ms=8, color=GREEN, zorder=9)
    state_arrow = add_arrow(ax, np.array([0, 0, 1]), GREEN, 3.3, 22, zorder=8)
    angle_readout = fig.text(.29, .225, "", ha="center", color=GREEN, fontsize=20)
    fig.text(.29, .178, r"绿色：态向量；与固定轴的夹角始终为 $14.48^\circ$",
             ha="center", fontsize=12, color=MUTED)

    fig.text(.795, .825, "同一时刻，两支累计相位", fontsize=16,
             ha="center", weight="bold")
    fig.text(.69, .757, r"$|+\boldsymbol{n}_0\rangle$", ha="center", fontsize=18, color=BLUE)
    fig.text(.9, .757, r"$|-\boldsymbol{n}_0\rangle$", ha="center", fontsize=18, color=ORANGE)
    plus = circle_panel(fig, [.59, .45, .20, .29], BLUE)
    minus = circle_panel(fig, [.8, .45, .20, .29], ORANGE)
    fig.text(.69, .435, r"$e^{-i\Phi/2}$", ha="center", fontsize=23, color=BLUE)
    fig.text(.9, .435, r"$e^{+i\Phi/2}$", ha="center", fontsize=23, color=ORANGE)
    plus_text = fig.text(.69, .383, "", ha="center", fontsize=17, color=BLUE)
    minus_text = fig.text(.9, .383, "", ha="center", fontsize=17, color=ORANGE)
    fig.text(.795, .31, r"相位差 $=\Phi$", ha="center", fontsize=20, color=GREEN)
    fig.text(.795, .26, "两支权重不变，相位反向积累", ha="center", fontsize=12, color=MUTED)
    stage_text = fig.text(.51, .115, "", ha="center", fontsize=15, weight="bold")
    progress = fig.add_axes([.06, .061, .72, .018])
    progress.set(xlim=(0, 1), ylim=(-1, 1))
    progress.axis("off")
    progress.plot([0, 1], [0, 0], color=GRAY, lw=5, solid_capstyle="round")
    bar, = progress.plot([], [], color=GREEN, lw=5, solid_capstyle="round")
    pointer, = progress.plot([], [], "o", color=GREEN, ms=8)
    time_text = fig.text(.815, .061, "", fontsize=12)
    fig.text(.035, .018, "轨道按真实比例绘制：圆锥是态向量扫过的面；相位钟显示单位相位因子。关键位置暂停仅为演示。",
             fontsize=10, color=MUTED)

    def update(time, phi):
        position = orbit(phi)[0]
        path = orbit(np.linspace(0, phi, 161))
        trail.set_data_3d(*path.T)
        dot.set_data_3d(*position[:, None])
        radius_line.set_data_3d(*np.array([center, position]).T)
        state_arrow.set_positions_3d(np.zeros(3), position)
        set_angle(plus, -phi/2)
        set_angle(minus, phi/2)
        degrees = float(np.degrees(phi))
        angle_readout.set_text(fr"进动角 $\Phi={degrees:.0f}^\circ$")
        plus_text.set_text(f"−{degrees/2:.0f}°" if degrees > 1e-7 else "0°")
        minus_text.set_text(f"+{degrees/2:.0f}°" if degrees > 1e-7 else "0°")
        quarter = int(round(degrees/90))
        milestone = abs(degrees-quarter*90) < 1e-7
        captions = ["起点：态向量指向 +Z，两支相位因子均为 +1",
                    "进动四分之一圈：两支分别积累 −45° 与 +45°",
                    "进动半圈：两支分别积累 −90° 与 +90°",
                    "进动四分之三圈：两支分别积累 −135° 与 +135°",
                    "整圈返回：态向量方向复原，两支相位因子均为 −1"]
        stage_text.set_text(captions[quarter] if milestone
                            else "固定轴不动，态向量进动；两只相位钟同步反向转动")
        bar.set_data([0, time], [0, 0])
        pointer.set_data([time], [0])
        time_text.set_text(fr"$t/T_2={time:.2f}$")
        return milestone, quarter

    return fig, update


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--preview", action="store_true")
    args = parser.parse_args()
    configure_style()
    times, phases, total = trajectory()
    check_geometry(phases)
    points = orbit(phases)
    np.testing.assert_allclose(np.linalg.norm(points, axis=1), 1, atol=1e-14)
    np.testing.assert_allclose(points@AXIS, np.cos(THETA), atol=1e-14)
    np.testing.assert_allclose(points[[0, -1]], [[0, 0, 1], [0, 0, 1]], atol=1e-14)
    fig, update = make_scene()
    OUT.mkdir(parents=True, exist_ok=True)
    quarter_index = np.argmin(abs(phases-np.pi/2))
    update(times[quarter_index], phases[quarter_index])
    preview = OUT / f"{PREFIX}_preview.png"
    fig.savefig(preview, dpi=100)
    if args.preview:
        print(preview)
        plt.close(fig)
        return

    ffmpeg = shutil.which("ffmpeg")
    video = None
    video_path = OUT / f"{PREFIX}.mp4"
    if ffmpeg:
        video = subprocess.Popen([
            ffmpeg, "-y", "-loglevel", "error", "-f", "rawvideo", "-vcodec", "rawvideo",
            "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS), "-i", "-",
            "-an", "-c:v", "libx264", "-crf", "20", "-pix_fmt", "yuv420p",
            "-movflags", "+faststart", str(video_path),
        ], stdin=subprocess.PIPE)
    images, durations, snapshots = [], [], []
    palette = None
    try:
        for i, (time, phi) in enumerate(zip(times, phases)):
            milestone, quarter = update(time, phi)
            fig.canvas.draw()
            rgb = np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3])
            frame = Image.fromarray(rgb)
            if palette is None:
                palette = frame.quantize(colors=192)
            images.append(frame.quantize(palette=palette, dither=Image.Dither.NONE))
            copies = (34 if quarter == 4 else 17) if milestone else 1
            durations.append(copies*1000//FPS)
            if milestone:
                snapshots.append(frame.copy())
            if video:
                data = rgb.tobytes()
                for _ in range(copies):
                    video.stdin.write(data)
            if i % 60 == 0:
                print(f"Rendered {i+1}/{len(times)} frames", flush=True)
    finally:
        if video:
            video.stdin.close()
            if video.wait() != 0:
                raise RuntimeError("ffmpeg could not encode the 3D animation")
    gif_path = OUT / f"{PREFIX}.gif"
    images[0].save(gif_path, save_all=True, append_images=images[1:],
                   duration=durations, loop=0, disposal=2, optimize=False)
    sheet = Image.new("RGB", (WIDTH, HEIGHT*3//2), "white")
    for i, frame in enumerate(snapshots):
        sheet.paste(frame.resize((WIDTH//2, HEIGHT//2), Image.Resampling.LANCZOS),
                    ((i%2)*WIDTH//2, (i//2)*HEIGHT//2))
    sheet.save("/tmp/quantumsss_precession_3d_contact.png")
    plt.close(fig)
    print(f"T2 * eta / hbar = {total:.10f}")
    print(f"Duration = {sum(durations)/1000:.2f}s")
    print(gif_path)
    if video:
        print(video_path)


if __name__ == "__main__":
    main()
