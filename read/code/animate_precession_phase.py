"""Animate one exact projected-model orbit and its two eigenbranch phases.

The displayed orbit is the transverse Bloch projection, magnified by four,
for delta=1/sqrt(15), input |+Z>. Physical timing follows E1=eta and the
linked control path in the report. Pedagogical pauses occur at quarter turns.
Export a looping GIF, a seekable MP4, and a contact sheet for visual review.
"""

import os
from pathlib import Path
import shutil
import subprocess

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_precession_schematic_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import numpy as np
from PIL import Image
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator

from plot_parallel_transport_frame import configure_style


OUT = Path(__file__).resolve().parents[2] / "dynamic" / "figures"
BLUE, ORANGE, GREEN = "#2374BC", "#D26341", "#008F81"
GRAY, INK, MUTED = "#C9D5DE", "#19334A", "#607487"
DELTA = 1 / np.sqrt(15)
FPS = 20


def trajectory():
    """Time in hbar/eta units, E1/eta=1; no numerical propagation needed."""
    u = np.linspace(0, 1, 16001)
    q = np.hypot(u, 1-u)
    eps = np.hypot(1-u, u/q)
    beta = np.arctan2(u/q, 1-u)
    beta_u = ((1-u)**2/q**3 + u/q) / eps**2
    time = cumulative_simpson(beta_u/(2*DELTA*eps), x=u, initial=0)
    milestones = PchipInterpolator(beta, time)(np.arange(5)*np.pi/8)
    frames_t = np.unique(np.r_[np.linspace(0, time[-1], 241), milestones])
    frames_beta = PchipInterpolator(time, beta)(frames_t)
    for j, t in enumerate(milestones):
        frames_beta[np.argmin(abs(frames_t-t))] = j*np.pi/8
    return frames_t/time[-1], 4*frames_beta, float(time[-1])


def check_geometry(phi):
    """Verify the actual spinor and the magnified orbit, including its sign."""
    theta = np.arctan(DELTA)
    sine, cosine = np.sin(theta), np.cos(theta)
    axis = np.array([sine, 0, cosine])
    e1, e2 = np.array([-cosine, 0, sine]), np.array([0, -1, 0])
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]], complex)
    z = np.diag([1, -1])
    n = (z+DELTA*x)/np.sqrt(1+DELTA**2)
    propagators = (np.cos(phi/2)[:, None, None]*np.eye(2)
                   - 1j*np.sin(phi/2)[:, None, None]*n)
    psi = propagators[:, :, 0]
    bloch = np.stack([np.einsum("ni,ij,nj->n", psi.conj(), p, psi).real
                      for p in (x, y, z)], axis=-1)
    np.testing.assert_allclose(bloch@e1/sine, np.cos(phi), atol=2e-14)
    np.testing.assert_allclose(bloch@e2/sine, np.sin(phi), atol=2e-14)
    np.testing.assert_allclose(bloch@axis, cosine, atol=2e-14)
    np.testing.assert_allclose(propagators[-1], -np.eye(2), atol=2e-14)


def circle_panel(fig, bounds, color, precession=False):
    ax = fig.add_axes(bounds)
    ax.set_aspect("equal")
    ax.set(xlim=(-1.24, 1.35), ylim=(-1.24, 1.24))
    ax.axis("off")
    ax.add_patch(Circle((0, 0), 1, fill=False, ec=GRAY, lw=1.7, ls="--"))
    for angle in np.arange(4)*np.pi/2:
        point = np.array([np.cos(angle), np.sin(angle)])
        ax.plot(*(np.array([.97*point, 1.04*point]).T), color=GRAY, lw=1.6)
    ax.plot([0, 1], [0, 0], color=GRAY, lw=1.2)
    trail, = ax.plot([], [], color=color, lw=3.5, alpha=.65)
    hand = FancyArrowPatch((0, 0), (1, 0), arrowstyle="-|>",
                          mutation_scale=20, color=color, lw=2.7,
                          shrinkA=0, shrinkB=0)
    ax.add_patch(hand)
    point, = ax.plot([], [], "o", color=color, ms=10)
    if precession:
        ax.add_patch(Circle((0, 0), .055, facecolor="white", ec=INK, lw=1.3, zorder=5))
        ax.plot(0, 0, ".", color=INK, ms=5, zorder=6)
        ax.text(.07, -.16, r"固定轴 $\boldsymbol{n}_0$", fontsize=11, color=INK)
        ax.text(1.09, -.1, "起点", fontsize=11, color=MUTED)
    else:
        ax.text(1.09, -.09, "+1", fontsize=11, color=MUTED)
        ax.text(-1.1, -.2, "−1", fontsize=11, color=MUTED, ha="center")
        ax.text(0, 1.1, "$i$", fontsize=11, color=MUTED, ha="center")
    return trail, hand, point


def set_angle(artists, angle):
    trail, hand, point = artists
    angles = np.linspace(0, angle, 181)
    trail.set_data(np.cos(angles), np.sin(angles))
    end = (np.cos(angle), np.sin(angle))
    hand.set_positions((0, 0), end)
    point.set_data([end[0]], [end[1]])


def main():
    configure_style()
    times, phases, total_time = trajectory()
    check_geometry(phases)
    OUT.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(11, 6.4), dpi=100, facecolor="white")
    fig.text(.04, .94, "态进动一圈，两支相位各转半圈", fontsize=22, weight="bold")
    fig.text(.04, .885, r"活动标架中：$\delta_0=1/\sqrt{15}$，$\Phi=4\beta$，初态 $|+Z\rangle$，$E_1=\eta$",
             fontsize=12, color=MUTED)
    fig.text(.25, .81, "态的圆周进动", ha="center", fontsize=17, weight="bold", color=GREEN)
    fig.text(.25, .768, "沿固定轴俯视 · 圆轨道放大", ha="center", fontsize=11, color=MUTED)
    orbit = circle_panel(fig, [.04, .26, .43, .49], GREEN, precession=True)
    fig.text(.635, .79, r"$|+\boldsymbol{n}_0\rangle$ 分支", ha="center", fontsize=14, color=BLUE)
    fig.text(.865, .79, r"$|-\boldsymbol{n}_0\rangle$ 分支", ha="center", fontsize=14, color=ORANGE)
    plus = circle_panel(fig, [.53, .43, .21, .33], BLUE)
    minus = circle_panel(fig, [.76, .43, .21, .33], ORANGE)
    fig.text(.635, .405, r"$e^{-i\Phi/2}$", ha="center", fontsize=21, color=BLUE)
    fig.text(.865, .405, r"$e^{+i\Phi/2}$", ha="center", fontsize=21, color=ORANGE)
    phase_plus = fig.text(.635, .35, "", ha="center", fontsize=16, color=BLUE)
    phase_minus = fig.text(.865, .35, "", ha="center", fontsize=16, color=ORANGE)
    phase_orbit = fig.text(.25, .257, "", ha="center", fontsize=20, color=GREEN)
    equality = fig.text(.75, .278, "", ha="center", fontsize=16, color=GREEN)
    fig.text(.75, .226, "两支权重不变，只积累相位", ha="center", fontsize=12, color=MUTED)
    stage_text = fig.text(.5, .165, "", ha="center", fontsize=15, weight="bold", color=INK)
    progress_ax = fig.add_axes([.065, .085, .72, .035])
    progress_ax.axis("off")
    progress_ax.set(xlim=(0, 1), ylim=(-1, 1))
    progress_ax.plot([0, 1], [0, 0], color=GRAY, lw=5, solid_capstyle="round")
    progress_line, = progress_ax.plot([], [], color=GREEN, lw=5, solid_capstyle="round")
    progress_dot, = progress_ax.plot([], [], "o", color=GREEN, ms=9)
    progress_label = fig.text(.81, .095, "", fontsize=13, va="center")
    fig.text(.04, .025, "同一演化的两种表示：进动角 = 两支累计相位之差；关键角度处短暂停顿。",
             fontsize=11, color=MUTED)

    def update(time, phi):
        degrees = float(np.degrees(phi))
        half = degrees/2
        set_angle(orbit, phi)
        set_angle(plus, -phi/2)
        set_angle(minus, phi/2)
        phase_orbit.set_text(fr"$\Phi={degrees:.0f}^\circ$")
        phase_plus.set_text(f"−{half:.0f}°（顺时针）" if half > 1e-8 else "0°")
        phase_minus.set_text(f"+{half:.0f}°（逆时针）" if half > 1e-8 else "0°")
        stages = {
            0: "起点：态从这里出发，两只相位钟都指向 +1",
            1: "四分之一圈：态转 90°，两支各积累 45° 相位",
            2: "半圈：态转 180°，两支各积累 90° 相位",
            3: "四分之三圈：态转 270°，两支各积累 135° 相位",
            4: "整圈：态方向回到起点，两支相位因子都变为 −1",
        }
        quadrant = int(np.rint(degrees/90))
        at_milestone = abs(degrees-90*quadrant) < 1e-7
        # Avoid an apparent mismatch caused by independently rounding angles.
        equality.set_text(f"相位差：{half:.0f}° − (−{half:.0f}°) = {degrees:.0f}°"
                          if at_milestone else r"相位差：$\Phi/2-(-\Phi/2)=\Phi$")
        stage_text.set_text(stages[quadrant] if at_milestone
                            else "看绿色态方向与两只相位钟同步转动")
        progress_line.set_data([0, time], [0, 0])
        progress_dot.set_data([time], [0])
        progress_label.set_text(fr"$t/T_2={time:.2f}$")
        return at_milestone, quadrant

    video_path = OUT / "precession_phase_animation.mp4"
    ffmpeg = shutil.which("ffmpeg")
    video = None
    if ffmpeg:
        video = subprocess.Popen([
            ffmpeg, "-y", "-loglevel", "error", "-f", "rawvideo",
            "-vcodec", "rawvideo", "-pix_fmt", "rgb24", "-s", "1100x640",
            "-r", str(FPS), "-i", "-", "-an", "-c:v", "libx264",
            "-crf", "20", "-pix_fmt", "yuv420p", "-movflags", "+faststart",
            str(video_path),
        ], stdin=subprocess.PIPE)
    images, durations, snapshots = [], [], []
    palette = None
    try:
        for index, (time, phi) in enumerate(zip(times, phases)):
            milestone, quarter = update(time, phi)
            fig.canvas.draw()
            rgb = np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3])
            frame = Image.fromarray(rgb)
            if palette is None:
                palette = frame.quantize(colors=128)
            images.append(frame.quantize(palette=palette, dither=Image.Dither.NONE))
            copies = 1
            if milestone:
                copies = 34 if quarter == 4 else 17
                snapshots.append(frame.copy())
                if quarter == 1:
                    frame.save(OUT / "precession_phase_animation_preview.png")
            durations.append(copies*1000//FPS)
            if video:
                data = rgb.tobytes()
                for _ in range(copies):
                    video.stdin.write(data)
            if index % 80 == 0:
                print(f"Rendered {index+1}/{len(times)} frames", flush=True)
    finally:
        if video:
            video.stdin.close()
            if video.wait() != 0:
                raise RuntimeError("ffmpeg could not encode the animation")
    gif_path = OUT / "precession_phase_animation.gif"
    images[0].save(gif_path, save_all=True, append_images=images[1:],
                   duration=durations, loop=0, disposal=2, optimize=False)
    # Save a five-frame contact sheet to /tmp, not to the report's figure gallery.
    sheet = Image.new("RGB", (1100, 320*3), "white")
    for i, frame in enumerate(snapshots):
        thumb = frame.resize((550, 320), Image.Resampling.LANCZOS)
        sheet.paste(thumb, ((i%2)*550, (i//2)*320))
    sheet.save("/tmp/quantumsss_precession_animation_contact.png")
    plt.close(fig)
    print(f"T2 * eta / hbar = {total_time:.10f}", flush=True)
    print(f"Playback duration = {sum(durations)/1000:.2f} s", flush=True)
    print(gif_path, flush=True)
    if video:
        print(video_path, flush=True)


if __name__ == "__main__":
    main()
