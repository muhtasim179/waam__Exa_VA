#!/usr/bin/env python3
"""Thesis figures for the ExaCA validation (Stage 3).

  python3 figures.py sections  EBSD.ctf BOUNDARY.csv ExaCA.vtk OUT.png
        NIST's EBSD cross-section next to an ExaCA cross-section of the same
        case, same scale, both coloured by crystal orientation along the build
        direction (inverse pole figure colours), pool boundaries drawn.
  python3 figures.py kanak     ExaCA.vtk OUT.png
        Kanak et al. Fig. 3f reproduced: grain-boundary misorientation
        distribution (/uniform) with the random-texture curve and Kanak's peaks.
  python3 figures.py metrics   ebsd_caseB.json compare_A.txt [compare_B.txt ...] OUT.png
        Stage 3a summary: each grain statistic as a ratio to the EBSD value,
        ExaCA mean and 5-95% scatter per cell size.

Run through 4_figures.sh, which finds the files from Stages 3a and 3b.
"""
import argparse
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exaca_val as V   # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

INK = "#1f2933"
BLUE = "#1f4e79"
ORANGE = "#b8471b"
GREY = "#8a9099"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.titlesize": 10,
                     "savefig.dpi": 300, "font.family": "DejaVu Sans"})


# ----------------------------------------------------------------- orientation colours

def rotation_matrices(q):
    """Unit quaternions (w,x,y,z), sample->crystal -> 3x3 matrices (v_crystal = R v_sample)."""
    w, x, y, z = np.moveaxis(q, -1, 0)
    return np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)], -1),
                     np.stack([2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)], -1),
                     np.stack([2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)], -1)], -2)


def ipf_colour(q, axis):
    """Standard cubic inverse-pole-figure colours for one sample axis:
    <001> red, <101> green, <111> blue (the usual TSL/Oxford key)."""
    h = np.abs(rotation_matrices(q) @ np.asarray(axis, float))
    h = -np.sort(-h, axis=-1)                           # h0 >= h1 >= h2 >= 0
    # barycentric weights inside the standard triangle 001-101-111
    r = h[..., 0] - h[..., 1]
    g = h[..., 1] - h[..., 2]
    b = h[..., 2] * math.sqrt(3) / 1.0
    c = np.stack([r, g, b], -1)
    c = c / np.maximum(c.max(-1, keepdims=True), 1e-12)
    return c ** 0.6                                      # lift mid-tones, as the vendor keys do


def ipf_key(ax):
    """Colour key: the standard 001-101-111 triangle in stereographic projection."""
    n = 220
    xm = math.tan(math.pi / 8)                       # projection of 101 lies at x = tan(22.5 deg)
    X, Y = np.meshgrid(np.linspace(0, xm, n), np.linspace(0, xm, n))
    s = 1 + X * X + Y * Y
    d = np.stack([2 * X / s, 2 * Y / s, (1 - X * X - Y * Y) / s], -1)   # unit vectors, 001 at origin
    inside = (d[..., 1] >= 0) & (d[..., 0] >= d[..., 1]) & (d[..., 2] >= d[..., 0])
    h = -np.sort(-np.abs(d), axis=-1)
    c = np.stack([h[..., 0] - h[..., 1], h[..., 1] - h[..., 2], h[..., 2] * math.sqrt(3)], -1)
    c = (c / np.maximum(c.max(-1, keepdims=True), 1e-12)) ** 0.6
    img = np.ones((n, n, 4)); img[..., :3] = c; img[..., 3] = inside
    ax.imshow(img, origin="lower", extent=[0, xm, 0, xm])
    y111 = 1 / (math.sqrt(3) + 1)                    # stereographic position of 111
    ax.text(0, -0.02, "001", ha="center", va="top", fontsize=7)
    ax.text(xm, -0.02, "101", ha="center", va="top", fontsize=7)
    ax.text(y111 + 0.02, y111, "111", ha="left", va="center", fontsize=7)
    ax.set_xlim(-0.05, xm + 0.1); ax.set_ylim(-0.08, xm + 0.02); ax.set_aspect("equal"); ax.axis("off")


# ----------------------------------------------------------------- figure 1: sections

def ebsd_section(ctf, boundary):
    E = V.read_ctf(ctf)
    nx, ny, st, ok, q = E["nx"], E["ny"], E["step"], E["indexed"], E["q"]
    b = np.loadtxt(boundary, delimiter=",", comments="#")
    b = b[np.argsort(b[:, 0])]
    x = np.arange(nx) * st
    top = np.where(ok.any(0), np.argmax(ok, 0), ny) * st
    out = (x < b[:, 0].min() - 1) | (x > b[:, 0].max() + 1)
    pa, pb = np.polyfit(x[out], top[out], 1)
    xc = 0.5 * (b[0, 0] + b[-1, 0])
    yb = np.interp(x, b[:, 0], b[:, 1], left=np.nan, right=np.nan)
    col = ipf_colour(q, (0, 1, 0))                   # map vertical = build direction
    col[~ok] = 1.0
    Y = np.arange(ny)[:, None] * st
    sub = ok & ~((Y < np.nan_to_num(yb, nan=-1)[None, :]))
    col[sub] = 0.45 * col[sub] + 0.55                # base metal washed out
    plate_c = pa * xc + pb
    ext = [(0 - xc), (nx * st - xc), (ny * st - plate_c), (0 - plate_c)]
    return col, ext, (b[:, 0] - xc, b[:, 1] - (pa * b[:, 0] + pb))


def exaca_section(vtk, euler="GrainOrientationEulerAnglesBungeZXZ.csv", frac=0.6):
    g = V.read_field(vtk, "GrainID"); L = V.read_field(vtk, "LayerID")
    head = open(vtk, "rb").read(600).decode(errors="replace")
    org = [float(v) for v in re.search(r"ORIGIN (\S+) (\S+) (\S+)", head).groups()]
    dx = float(re.search(r"SPACING (\S+)", head).group(1))
    nz, ny, nx = g.shape
    i = int(frac * nx)
    G = g[::-1, :, i]; M = L[::-1, :, i] >= 0           # row 0 = top
    eul = np.radians(np.loadtxt(V.find_material(euler), delimiter=",", skiprows=1))
    qo = V.quat_from_bunge(eul)
    col = ipf_colour(qo[(np.abs(G) - 1) % len(qo)], (0, 0, 1))   # ExaCA Z = build direction
    col[~M] = 0.45 * col[~M] + 0.55
    y0 = org[1] * 1e6; z_top = (org[2] + (nz - 1) * dx) * 1e6; d = dx * 1e6
    ext = [y0 - d / 2, y0 + (ny - 0.5) * d, (nz - 0.5) * d + (z_top - 0) * -1 + 0, -d / 2]
    # depth axis: 0 at the plate surface (z = 0); ExaCA's top row is z_top (= 0 here)
    ext[2] = (nz - 0.5) * d - z_top; ext[3] = -0.5 * d - z_top
    ys = y0 + np.arange(ny) * d
    depth = np.array([(np.nonzero(M[:, j])[0].max() + 1) * d - z_top if M[:, j].any() else np.nan
                      for j in range(ny)])
    return col, ext, (ys, depth), d


def cmd_sections(a):
    ce, ee, (bx, by) = ebsd_section(a.ctf, a.boundary)
    cx, ex, (sy, sd), d = exaca_section(a.vtk)
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.16], hspace=0.38, wspace=0.05)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])]
    for ax, img, ext, title in ((axes[0], ce, ee, "(a) Measured: NIST AMB2018-02 Case B, EBSD"),
                                (axes[1], cx, ex, f"(b) ExaCA, cell {d:g} µm, mid-track cross-section")):
        ax.imshow(img, extent=ext, interpolation="nearest")
        ax.set_xlim(-80, 80); ax.set_ylim(55, -6)
        ax.set_aspect("equal"); ax.set_title(title, loc="left")
        ax.set_ylabel("depth below plate (µm)")
        ax.axhline(0, color=GREY, lw=0.6, ls=":")
    axes[0].plot(bx, by, color=INK, lw=1.4)
    melted = np.isfinite(sd)
    j0, j1 = np.nonzero(melted)[0][[0, -1]]
    xs = np.r_[sy[j0] - d / 2, np.repeat(sy[j0:j1 + 1], 2) + np.tile([-d / 2, d / 2], j1 - j0 + 1), sy[j1] + d / 2]
    ds = np.r_[0.0, np.repeat(sd[j0:j1 + 1], 2), 0.0]
    axes[1].plot(xs, ds, color=INK, lw=1.4)
    axes[1].set_xlabel("distance from track centre (µm)")
    key = fig.add_subplot(gs[:, 1]); ipf_key(key)
    key.set_title("IPF ∥ build\ndirection", fontsize=8)
    fig.text(0.01, 0.005, "Pale: base metal (not melted). Black line: melt-pool boundary "
             "(a: drawn by NIST; b: last melted cell).", fontsize=7, color=GREY)
    fig.savefig(a.out, bbox_inches="tight")
    print(f"written {a.out}")


# ----------------------------------------------------------------- figure 2: Kanak Fig. 3f

def cmd_kanak(a):
    eul = np.radians(np.loadtxt(V.find_material("GrainOrientationEulerAnglesBungeZXZ.csv"),
                                delimiter=",", skiprows=1))
    qo = V.quat_from_bunge(eul); n = len(qo)
    g = V.read_field(a.vtk, "GrainID"); L = V.read_field(a.vtk, "LayerID")
    nx = g.shape[2]
    angs = []
    for i in range(int(0.3 * nx), int(0.8 * nx), 8):
        G = g[:, :, i]; M = L[:, :, i] >= 0; Q = qo[(np.abs(G) - 1) % n]
        for A, B, m in ((Q[:, :-1], Q[:, 1:], M[:, :-1] & M[:, 1:] & (G[:, :-1] != G[:, 1:])),
                        (Q[:-1], Q[1:], M[:-1] & M[1:] & (G[:-1] != G[1:]))):
            angs.append(V.disorientation(A[m], B[m]))
    ang = np.concatenate(angs); ang = ang[ang >= 5]
    bins = np.arange(0, 65, 2.5); c = 0.5 * (bins[1:] + bins[:-1])
    h, _ = np.histogram(ang, bins=bins, density=True)
    mk = V.mackenzie_pdf(bins)
    k = int(np.argmax(h))
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    ax.plot(c, mk * 62.8, color=GREY, lw=1.2, ls="--", label="random grains")
    ax.plot(c, h * 62.8, "o-", color=BLUE, ms=3, lw=1.4, label="ExaCA, this work")
    ax.plot([42.5], [2.40], "s", color=ORANGE, ms=6, mfc="white", mew=1.5,
            label="Kanak et al., model")
    ax.plot([45.5], [2.38], "^", color=ORANGE, ms=6, label="Kanak et al., expt.")
    ax.annotate(f"{h[k] * 62.8:.2f} at {c[k]:.1f}°", (c[k], h[k] * 62.8), xytext=(-115, -4),
                textcoords="offset points", fontsize=8, color=BLUE,
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))
    ax.set_xlabel("grain-boundary misorientation (°)")
    ax.set_ylabel("relative frequency / uniform")
    ax.set_xlim(0, 65); ax.set_ylim(0, None)
    ax.grid(alpha=0.25, lw=0.5); ax.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.8))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(a.out, bbox_inches="tight")
    print(f"written {a.out}: peak {h[k] * 62.8:.2f} at {c[k]:.1f} deg")


# ----------------------------------------------------------------- figure 3: Stage 3a metrics

ROWS = [("grains per 1000 um2 of pool", "grains_per_1000um2", "grain number density"),
        ("mean grain area (um2)", "mean_grain_area_um2", "mean grain area"),
        ("area in grains rooted below, same section", "epitaxial_area_fraction", "area rooted in base metal"),
        ("equiaxed area fraction (aspect < 2)", "equiaxed_area_fraction", "equiaxed area fraction"),
        ("median aspect ratio", "median_aspect", "median aspect ratio"),
        ("median tilt of long axis from vertical (deg)", "median_tilt_deg", "median tilt from vertical")]


def parse_compare(path):
    t = open(path).read().split("EBSD (NIST")[0]
    cell = float(re.search(r"_c([\d.]+)\.txt$", path).group(1))
    out = {}
    for label, key, _ in ROWS:
        m = re.search(re.escape(label) + r"\s+([\d.]+)\s+\[([\d.]+) \.\. ([\d.]+)\]", t)
        out[key] = tuple(float(v) for v in m.groups())
    return cell, out


def cmd_metrics(a):
    import json
    E = json.load(open(a.ebsd))
    runs = sorted((parse_compare(p) for p in a.compare), key=lambda r: -r[0])
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    nrow = len(ROWS)
    off = np.linspace(0.14, -0.14, len(runs)) if len(runs) > 1 else [0.0]
    colours = [BLUE, "#5b8db8", "#9bbad6"]
    for r, (label, key, name) in enumerate(ROWS):
        y = nrow - 1 - r
        ev = E[key]
        for (cell, vals), o, col in zip(runs, off, colours):
            mean, lo, hi = vals[key]
            inside = lo <= ev <= hi
            ax.plot([lo / ev, hi / ev], [y + o, y + o], color=col, lw=3, solid_capstyle="butt", alpha=0.55)
            ax.plot(mean / ev, y + o, "o", color=col, ms=5, mfc=col if inside else "white", mew=1.4)
        ax.text(0.38, y, name, ha="right", va="center", fontsize=8)
    ax.axvline(1.0, color=ORANGE, lw=1.2)
    ax.text(1.0, nrow - 0.35, "EBSD", color=ORANGE, ha="center", fontsize=8)
    for (cell, _), col in zip(runs, colours):
        ax.plot([], [], "o-", color=col, lw=3, ms=4, alpha=0.8, label=f"ExaCA {cell:g} µm (mean, 5–95%)")
    ax.plot([], [], "o", color=GREY, mfc="white", mew=1.4, ms=5, label="open: EBSD outside the 5\u201395% range")
    ax.set_xlim(0.4, 2.25); ax.set_ylim(-0.6, nrow - 0.2)
    ax.set_yticks([]); ax.set_xlabel("ExaCA value / EBSD value")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", alpha=0.25, lw=0.5)
    ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    fig.tight_layout(); fig.savefig(a.out, bbox_inches="tight")
    print(f"written {a.out}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(dest="cmd", required=True)
    q = s.add_parser("sections"); q.add_argument("ctf"); q.add_argument("boundary")
    q.add_argument("vtk"); q.add_argument("out")
    q = s.add_parser("kanak"); q.add_argument("vtk"); q.add_argument("out")
    q = s.add_parser("metrics"); q.add_argument("ebsd"); q.add_argument("compare", nargs="+")
    q.add_argument("out")
    a = p.parse_args()
    {"sections": cmd_sections, "kanak": cmd_kanak, "metrics": cmd_metrics}[a.cmd](a)


if __name__ == "__main__":
    main()
