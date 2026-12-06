"""The one-dot quarter-sphere pulse in normalized (t1, t2, epsilon_d) space."""
from io import BytesIO
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image

radius = 152


def element(parent, tag, **attrs):
    return ET.SubElement(parent, tag, {k.replace("_", "-"): str(v) for k,v in attrs.items()})


def text_at(group, pos, value, size, color, anchor="middle", italic=False):
    obj = element(group, "text", x=pos[0], y=pos[1], text_anchor=anchor, fill=color,
                  font_family="DejaVu Serif", font_style="italic" if italic else "normal", font_size=size)
    obj.text = value
    return obj


def gradient(defs, name, cx, cy, radius, stops):
    g = element(defs,"radialGradient",id=name,cx=cx,cy=cy,r=radius)
    for offset, color in stops:
        element(g,"stop",offset=offset,stop_color=color)


def arrow_tip(layer, p, tangent, length, halfwidth, color):
    u = tangent / np.linalg.norm(tangent)
    n = np.array([-u[1],u[0]])
    xy = np.array([p, p-length*u+halfwidth*n, p-length*u-halfwidth*n])
    return element(layer,"polygon", points=" ".join(f"{x:.2f},{y:.2f}" for x,y in xy), fill=color)


def sphere_curve(lon, lat):
    lon, lat = np.broadcast_arrays(lon,lat)
    return np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],axis=-1)


# Each leg is a quarter great circle: the old control ramps down as the
# next ramps up, with the third held at zero and |delta| constant.
t1, t2, detuning = np.eye(3)
vertices = np.array([detuning, t1, -detuning, t2, detuning])
legs = len(vertices) - 1


def coupling_direction(phase):
    phase = np.clip(np.asarray(phase), 0., legs)
    leg = np.minimum(phase.astype(int), legs-1)
    angle = ((phase-leg)*np.pi/2)[..., None]
    return np.cos(angle)*vertices[leg] + np.sin(angle)*vertices[leg+1]


INK = "{http://www.inkscape.org/namespaces/inkscape}"
ET.register_namespace("inkscape", INK[1:-1])


def layer(parent, name, label):
    g = element(parent, "g", id=name)
    g.set(INK+"groupmode", "layer")
    g.set(INK+"label", label)
    return g


class Sphere:
    def __init__(self, x, azimuth, elevation):
        self.center = np.array([x, 213.])
        az, el = np.deg2rad([azimuth, elevation])
        self.eye = sphere_curve(az, el)
        self.right = np.array([-np.sin(az), np.cos(az), 0.])
        self.up = np.cross(self.eye, self.right)

    def project(self, xyz):
        return self.center + radius*np.stack([xyz@self.right, -xyz@self.up], axis=-1)

    def arcs(self, center, u, v, start, end):
        """Split a circle at the silhouette. Emit short editable cubic segments."""
        center, u, v = np.array([center, u, v], dtype=float)
        a, b = u @ self.eye, v @ self.eye
        amplitude = np.hypot(a, b)
        cuts = [start, end]
        if amplitude > abs(center @ self.eye):
            phase = np.arctan2(b, a)
            span = np.arccos(-center @ self.eye / amplitude)
            for root in (phase-span, phase+span):
                crossing = start + (root-start) % (2*np.pi)
                if start+1e-8 < crossing < end-1e-8:
                    cuts.append(crossing)

        def point(t):
            return center + u*np.cos(t) + v*np.sin(t)

        def derivative(t):
            return -u*np.sin(t) + v*np.cos(t)

        def xy(p):
            x, y = self.project(p)
            return f"{x:.4f},{y:.4f}"

        cuts.sort()
        for left, right in zip(cuts, cuts[1:]):
            count = int(np.ceil((right-left)/(np.pi/2)))
            knots = np.linspace(left, right, count+1)
            commands = ["M"+xy(point(left))]
            for first, last in zip(knots, knots[1:]):
                k = (4/3)*np.tan((last-first)/4)
                commands.append("C"+" ".join((xy(point(first)+k*derivative(first)),
                                              xy(point(last)-k*derivative(last)), xy(point(last)))))
            yield point((left+right)/2) @ self.eye >= 0, " ".join(commands)


def materials(defs):
    gradient(defs, "porcelain", ".32", ".22", ".85", [
        (0, "#FFFFFF"), (.44, "#F4F4F3"), (.78, "#DBE1E5"), (1, "#B5C0CC"),
    ])
    gradient(defs, "amber", ".31", ".25", ".78", [
        (0, "#FFEDB0"), (.27, "#FFD074"), (.55, "#E6A64D"),
        (.83, "#B67230"), (1, "#8B501F"),
    ])
    gradient(defs, "indigo", ".30", ".24", ".79", [
        (0, "#E4EFFA"), (.26, "#A0B5D2"), (.57, "#7284A5"),
        (.85, "#4F607B"), (1, "#38475E"),
    ])


def draw_surface(svg, sphere):
    center_x, center_y = sphere.center
    shell = layer(svg, "shell", "球面底色")
    element(shell, "circle", cx=center_x, cy=center_y, r=radius,
            fill="url(#porcelain)", stroke="#85949E", stroke_width=.93)

    back = layer(svg, "grid-back", "网格 · 背面")
    front = layer(svg, "grid-front", "网格 · 正面")
    for grid, color, width, opacity in ((back,"#768A98",".52",".24"),(front,"#596F7D",".69",".46")):
        grid.attrib.update({"stroke":color,"stroke-width":width,"stroke-opacity":opacity,
                            "fill":"none","stroke-linecap":"round"})
    back.set("stroke-dasharray", "1.1 2.5")
    curves = []
    for deg in (-60, -30, 0, 30, 60):
        rad = np.deg2rad(deg)
        c = np.cos(rad)
        curves.append((f"纬线 {deg}°", sphere.arcs([0,0,np.sin(rad)], [c,0,0], [0,c,0], -np.pi, np.pi)))
    for deg in range(0, 360, 30):
        u = sphere_curve(np.deg2rad(deg), 0.)
        curves.append((f"经线 {deg}°", sphere.arcs([0,0,0], u, [0,0,1], -np.pi/2, np.pi/2)))
    for name, arcs in curves:
        for near, d in arcs:
            element(front if near else back, "path", d=d).set(INK+"label", name)


def draw_cycle(svg, sphere):
    loop = layer(svg, "cycle", "闭合轨迹 · 四段")
    ink = "#00695F"
    stops = ("QD(+εd)", "γ₁", "QD(−εd)", "γ₂", "QD(+εd)")
    for index, phase in enumerate((.56, 1.44, 2.57, 3.44)):
        leg = element(loop, "g", id=f"leg-{index+1}")
        leg.set(INK+"label", f"{stops[index]} → {stops[index+1]}")
        for near, d in sphere.arcs([0,0,0], vertices[index], vertices[index+1], 0, np.pi/2):
            curve = element(leg, "path", d=d, fill="none", stroke=ink if near else "#4A827C",
                            stroke_width=2.65 if near else 2.3, stroke_linecap="round")
            curve.set(INK+"label", "轨迹" if near else "轨迹 · 背面")
        before, tip, after = sphere.project(coupling_direction(np.array([phase-.005, phase, phase+.005])))
        arrow_tip(leg, tip, after-before, 10.0, 3.95, ink).set(INK+"label", "方向箭头")


def draw_landmarks(svg, sphere):
    nodes = layer(svg, "landmarks", "节点")
    labels = layer(svg, "labels", "文字标签")
    north, left, south, right = sphere.project(coupling_direction(np.arange(4)))
    for name, pos, fill, border, r in [
        ("QD(+εd)", north, "amber", "#97642C", 6.7), ("QD(−εd)", south, "amber", "#97642C", 6.7),
        ("γ₁", left, "indigo", "#445670", 6.0), ("γ₂", right, "indigo", "#445670", 6.0),
    ]:
        marker = element(nodes, "g")
        marker.set(INK+"label", name)
        x, y = pos
        element(marker, "circle", cx=x, cy=y, r=r+.60, fill="white", opacity=".94")
        element(marker, "circle", cx=x, cy=y, r=r, fill=f"url(#{fill})",
                stroke=border, stroke_width=.7)
    for pos, value, dx, anchor in ((left, "γ₁", -10, "end"), (right, "γ₂", 26, "start")):
        text_at(labels, pos+[dx, 16], value, 18.5, "#223346", anchor, italic=True)
    for pos, sign, offset in ((north, "+", [1, -17]), (south, "−", [-1, 28])):
        label = text_at(labels, pos+offset, "", 13.5, "#253744")
        element(label, "tspan", font_family="DejaVu Sans", font_weight="600").text = "QD"
        element(label, "tspan", dx="2.4").text = f"({sign}"
        element(label, "tspan", font_style="italic").text = "ε"
        element(label, "tspan", font_size="9.4", dy="2.3", font_style="italic").text = "d"
        element(label, "tspan", dy="-2.3").text = ")"


def main():
    width, height = 352, 382
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width="88mm",
                     height="95.5mm", viewBox=f"0 0 {width} {height}")
    element(svg, "title").text = "Single quantum-dot correction on a quarter of the coupling sphere"
    element(svg, "desc").text = (
        "The normalized vector (t1,t2,epsilon_d) follows +epsilon_d to gamma1 to -epsilon_d "
        "to gamma2 and back to +epsilon_d. The two amber dots depict opposite settings of the same "
        "quantum-dot level. Arrows show the closed outer boundary of two adjacent octants. "
        "The equatorial seam is only a grid line. The meridians are orthogonal, subtending pi "
        "steradians. In the ideal adiabatic model this loop implements the logical Z up to phase.")
    materials(element(svg, "defs"))
    paper = layer(svg, "paper", "画布")
    element(paper, "rect", x=0, y=0, width=width, height=height, fill="white")
    # Look into the lune, just above its equator, exposing both meridians.
    sphere = Sphere(width / 2, 32., 5.)
    # Roll the optical frame and keep typeset labels horizontal on the page.
    roll = np.deg2rad(3.5)
    ex, ey = sphere.right, sphere.up
    sphere.right = np.cos(roll)*ex + np.sin(roll)*ey
    sphere.up = -np.sin(roll)*ex + np.cos(roll)*ey
    sphere.center[:] = [width/2 - 5, height/2]
    draw_surface(svg, sphere)
    draw_cycle(svg, sphere)
    draw_landmarks(svg, sphere)

    stem = Path(__file__).with_suffix("")
    ET.indent(svg)
    # SVG preserves whitespace between tspans when rendering an inline formula.
    for label in svg.iter("text"):
        if len(label):
            label.text = None
            for span in label:
                span.tail = None
    editable = stem.parent / "inkscape" / (stem.name+".svg")
    editable.parent.mkdir(exist_ok=True)
    ET.ElementTree(svg).write(editable, encoding="utf-8", xml_declaration=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-b", "white", "-o",
                    str(stem.with_suffix(".pdf")), str(editable)], check=True)
    png = subprocess.run(["rsvg-convert", "--dpi-x", "600", "--dpi-y", "600",
                          str(editable)], capture_output=True, check=True).stdout
    preview = Image.open(BytesIO(png)).convert("RGB")
    preview.save(stem.with_suffix(".png"), dpi=(600, 600))


if __name__ == "__main__":
    main()
