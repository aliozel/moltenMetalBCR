#!/usr/bin/env python3
"""Writes figures/fig_3dconfig.tex: TikZ schematic of the three-dimensional configurations.

Orifice positions and O-grid dimensions are taken from the case generator
(OFSims/quasi2DCampaign/generate3D.py), so the figure matches the meshes.
"""
import math
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "OFSims" / "quasi2DCampaign"))
import generate3D as g3   # noqa: E402

SV = 4.5          # vertical scale of the side views, cm per m
W = 2.6           # drawn width of the campaign column, cm (not to scale)
WLAB = 0.5        # drawn width of the laboratory column, cm (not to scale)
SB = 7.0          # scale of the bottom views, cm per m
X0 = 7.7          # left edge of the right-hand panels, cm
METAL = "fill=gray!22"


def c(x, y):
    return f"({x:.3f},{y:.3f})"


def bubbles(rng, xs, x_spread, y0, y1, n):
    out = []
    for _ in range(n):
        xc = rng.choice(xs) + rng.uniform(-x_spread, x_spread)
        y = rng.uniform(y0, y1)
        r = rng.uniform(0.035, 0.07) * (1 + 0.5 * (y - y0) / (y1 - y0))
        out.append(f"\\draw[gray!70!black, fill=white] {c(xc, y)} circle ({r:.3f});")
    return out


def side_view_campaign(rng, x0):
    """Campaign column drawn with its left wall at x0 (cm); panel (b)."""
    hm = g3.HMELT * SV
    h = hm + g3.GAP["jg11p5"] * SV        # headspace (0.15 m at the higher gas velocity, to scale)
    ys = 1.10 * SV
    x1 = x0 + W
    xs = [x0 + 0.25 * W, x0 + 0.5 * W, x0 + 0.75 * W]
    L = [f"% (b) campaign column, side view",
         f"\\fill[gray!22] {c(x0, 0)} rectangle {c(x1, hm)};",
         f"\\draw[gray!60!black] {c(x0, hm)} -- {c(x1, hm)};"]
    L += bubbles(rng, xs, 0.12, 0.25, hm - 0.12, 46)
    L += [f"\\draw[red!70!black, dashed, thick] {c(x0, ys)} -- {c(x1, ys)};",
          f"\\draw[very thick] {c(x0, h)} -- {c(x0, 0)} -- {c(x1, 0)} -- {c(x1, h)};",
          f"\\draw[thick, densely dashed, blue!60!black] {c(x0 - 0.1, h)} -- {c(x1 + 0.1, h)};",
          f"\\node[font=\\scriptsize] at {c(x0 + 0.5 * W, 0.5 * (hm + h))} {{gas headspace}};",
          f"\\draw[{{Stealth[length=1.2mm]}}-{{Stealth[length=1.2mm]}}] {c(x0 - 0.35, hm)} -- {c(x0 - 0.35, h)} "
          f"node[midway, left, font=\\scriptsize] {{0.05--\\SI{{0.15}}{{m}}}};"]
    for x in xs:
        L += [f"\\draw[line width=2.2pt] {c(x - 0.12, 0)} -- {c(x + 0.12, 0)};",
              f"\\draw[-{{Stealth[length=2mm]}}, thick, blue!60!black] {c(x, -0.55)} -- {c(x, -0.04)};"]
    L += [f"\\node[below, font=\\scriptsize, align=center] at {c(x0 + 0.5 * W, -0.55)} "
          "{\\ce{CH4}/Ar through orifices\\\\(hexagonal lattice), $Q_o$ each};",
          f"\\draw[-{{Stealth[length=2mm]}}, thick, blue!60!black] {c(x0 + 0.5 * W, h + 0.05)} -- {c(x0 + 0.5 * W, h + 0.6)};",
          f"\\node[right, font=\\scriptsize, align=left] at {c(x0 + 0.5 * W + 0.1, h + 0.4)} "
          "{outlet,\\\\$p = \\SI{100}{kPa}$};",
          f"\\node[right, font=\\scriptsize, red!70!black, align=left] at {c(x1 + 0.05, ys - 0.05)} "
          "{$y = \\SI{1.10}{m}$\\\\(conversion)};",
          f"\\node[right, font=\\scriptsize, align=left] at {c(x1 + 0.05, 1.6)} "
          "{molten\\\\\\ce{Ni_{0.27}Bi_{0.73}}};",
          # dimensions
          f"\\draw[{{Stealth[length=1.6mm]}}-{{Stealth[length=1.6mm]}}] {c(x0 - 0.35, 0)} -- {c(x0 - 0.35, hm)} "
          f"node[midway, left, font=\\scriptsize] {{\\SI{{1.15}}{{m}}}};",
          f"\\draw[{{Stealth[length=1.6mm]}}-{{Stealth[length=1.6mm]}}] {c(x0, h + 1.1)} -- {c(x1, h + 1.1)} "
          f"node[midway, above, font=\\scriptsize] {{$D = 0.10$, 0.30, \\SI{{0.50}}{{m}}}};",
          f"\\node[font=\\small\\bfseries] at {c(x0 - 1.2, h + 1.6)} {{(b)}};"]
    return L


def side_view_lab(rng, x0):
    hm = g3.HMELT * SV
    h = hm + g3.GAP["jg0p575"] * SV       # headspace 0.05 m
    xm = x0 + 0.5 * WLAB
    L = [f"% (a) laboratory column, side view",
         f"\\fill[gray!22] {c(x0, 0)} rectangle {c(x0 + WLAB, hm)};"]
    L += bubbles(rng, [xm], 0.05, 0.25, hm - 0.12, 14)
    L += [f"\\draw[gray!60!black] {c(x0, hm)} -- {c(x0 + WLAB, hm)};",
          f"\\draw[very thick] {c(x0, h)} -- {c(x0, 0)} -- {c(x0 + WLAB, 0)} -- {c(x0 + WLAB, h)};",
          f"\\draw[thick, densely dashed, blue!60!black] {c(x0 - 0.1, h)} -- {c(x0 + WLAB + 0.1, h)};",
          f"\\draw[line width=2.2pt] {c(xm - 0.08, 0)} -- {c(xm + 0.08, 0)};",
          f"\\draw[-{{Stealth[length=2mm]}}, thick, blue!60!black] {c(xm, -0.55)} -- {c(xm, -0.04)};",
          f"\\draw[-{{Stealth[length=2mm]}}, thick, blue!60!black] {c(xm, h + 0.05)} -- {c(xm, h + 0.6)};",
          f"\\node[above, font=\\scriptsize, align=center] at {c(xm, h + 0.6)} {{outlet}};",
          f"\\node[below, font=\\scriptsize, align=center] at {c(xm, -0.55)} {{$D = \\SI{{0.03}}{{m}}$}};",
          f"\\node[font=\\small\\bfseries] at {c(x0 - 0.75, g3.HMELT * SV + 1.6)} {{(a)}};"]
    return L


def bottom_views(y0):
    L = ["% (c) orifice layouts"]
    x = X0
    for name, D in g3.DIAMETERS.items():
        R = 0.5 * D * SB
        xc = x + R
        L.append(f"\\draw[thick, fill=gray!8] {c(xc, y0)} circle ({R:.3f});")
        pts = g3.orifices(D)
        for px, pz in pts:
            L.append(f"\\fill {c(xc + px * SB, y0 + pz * SB)} circle ({g3.R_ORIFICE * SB:.3f});")
        L.append(f"\\node[below, font=\\scriptsize, align=center] at {c(xc, y0 - 1.75)} "
                 f"{{$D = \\SI{{{D:.2f}}}{{m}}$\\\\$N_o = {len(pts)}$}};")
        x += 2 * R + 0.45
    L.append(f"\\node[font=\\small\\bfseries] at {c(X0 - 0.3, y0 + 2.1)} {{(c)}};")
    return L


def ogrid(xc, yc, Rd, D=0.10, dx=0.01):
    """Five-block O-grid of g3.block_mesh drawn with radius Rd (cm)."""
    R = D / 2
    a = 0.55 * R
    nt = max(2, int(round(2 * a / dx)))
    nr = max(1, int(round((R - a) / dx)))
    s = Rd / R
    A = a * s
    L = [f"% (d) O-grid of D = {D} m, {nt} x {nt} inner, {nr} radial",
         f"\\fill[gray!8] {c(xc, yc)} circle ({Rd:.3f});"]
    for k in range(nt + 1):   # inner square
        u = -A + 2 * A * k / nt
        L.append(f"\\draw[gray!60!black, thin] {c(xc + u, yc - A)} -- {c(xc + u, yc + A)};")
        L.append(f"\\draw[gray!60!black, thin] {c(xc - A, yc + u)} -- {c(xc + A, yc + u)};")
    sides = [((-A, -A), (A, -A), 225.0), ((A, -A), (A, A), 315.0),
             ((A, A), (-A, A), 45.0), ((-A, A), (-A, -A), 135.0)]
    for (p0, p1, th0) in sides:
        def pin(t):
            return (p0[0] + t * (p1[0] - p0[0]), p0[1] + t * (p1[1] - p0[1]))

        def pout(t):
            th = math.radians(th0 + 90.0 * t)
            return (Rd * math.cos(th), Rd * math.sin(th))

        for k in range(nt + 1):   # radial lines
            pi, po = pin(k / nt), pout(k / nt)
            L.append(f"\\draw[gray!60!black, thin] {c(xc + pi[0], yc + pi[1])} -- {c(xc + po[0], yc + po[1])};")
        for m in range(1, nr):    # tangential lines: linear blend between the inner edge and the arc
            w = m / nr
            pts = []
            for q in range(25):
                t = q / 24
                pi, po = pin(t), pout(t)
                pts.append(c(xc + (1 - w) * pi[0] + w * po[0], yc + (1 - w) * pi[1] + w * po[1]))
            L.append("\\draw[gray!60!black, thin] " + " -- ".join(pts) + ";")
    L.append(f"\\draw[thick] {c(xc, yc)} circle ({Rd:.3f});")
    for (px, py) in ((-A, -A), (A, -A), (A, A), (-A, A)):
        L.append(f"\\fill[red!70!black] {c(xc + px, yc + py)} circle (0.045);")
    L.append(f"\\node[right, font=\\scriptsize, align=left] at {c(xc + Rd + 0.15, yc)} "
             f"{{five-block O-grid\\\\$D = \\SI{{{D:.2f}}}{{m}}$, \\SI{{{dx * 1000:.0f}}}{{mm}} cells\\\\"
             f"{{\\color{{red!70!black}}$\\bullet$}} block corners}};")
    L.append(f"\\node[font=\\small\\bfseries] at {c(X0 - 0.3, yc + Rd - 0.05)} {{(d)}};")
    return L


def main():
    rng = random.Random(4)
    # (a) laboratory column at the left, (b) campaign column to its right, (c) and (d) in the right-hand column
    body = side_view_lab(rng, 0.0) + side_view_campaign(rng, 2.1) + bottom_views(4.7) + ogrid(X0 + 1.4, 0.35, 1.25)
    tex = ("% generated by figures/make_fig_3dconfig.py -- edit the script, not this file\n"
           "\\begin{tikzpicture}[line cap=round]\n" + "\n".join(body) + "\n\\end{tikzpicture}%\n")
    (HERE / "fig_3dconfig.tex").write_text(tex)
    print("wrote", HERE / "fig_3dconfig.tex", len(body), "commands")


if __name__ == "__main__":
    main()
