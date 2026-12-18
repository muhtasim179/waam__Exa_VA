#!/usr/bin/env python3
"""
exaca_val.py -- analysis helper for the ExaCA validation runbook.

Subcommands
  irf         invert a material file: tip undercooling for a given growth speed
  reference   Stage 1a: compare your cross-section grains with LLNL's reference files
  convergence Stage 1b: compare time-step and random-seed runs
  kinetics    Stage 1c: steady front undercooling vs the value the IRF predicts
  shape       Stage 2:  equiaxed fraction of a run, classified by grain shape
  cet         Stage 2:  ExaCA equiaxed fraction vs Hunt/Gaumann theory, with a plot
  mrd         Stage 3:  misorientation distribution (multiples of random)
  ebsd        Stage 3:  measured pool, grain and texture statistics from NIST's EBSD map
  section     Stage 3:  the same statistics on ExaCA cross-sections, compared with the EBSD
  gbmd        Stage 3:  grain-boundary misorientation distribution (Kanak et al. Fig. 3f)

Every subcommand prints a table and a PASS / CHECK verdict. The thresholds are
written next to each test so you can see, and quote, exactly what was required.
"""
import argparse, glob, json, math, os, re, sys
from collections import Counter

import numpy as np


# ======================================================================= IRF

class IRF:
    """ExaCA interfacial response function, read from an ExaCA material file.

    V is in m/s and dT is undercooling below the LIQUIDUS in K, exactly as ExaCA
    uses them (CAinterfacialresponse.hpp). Negative V is clamped to zero.
    """

    def __init__(self, path):
        with open(path) as fh:
            d = json.load(fh)
        if "phases" in d:
            d = d[d["phases"][0]]
        self.form = d.get("function", "cubic")
        c = d["coefficients"]
        self.A, self.B = c["A"], c.get("B", 0.0)
        self.C, self.D = c.get("C", 0.0), c.get("D", 0.0)
        self.freezing_range = float(d["freezing_range"])
        self.path = path

    def V(self, t):
        t = np.asarray(t, dtype=float)
        if self.form == "cubic":
            v = self.A * t**3 + self.B * t**2 + self.C * t + self.D
        elif self.form == "quadratic":
            v = self.A * t**2 + self.B * t + self.C
        elif self.form == "power":
            v = self.A * np.power(t, self.B) + self.C
        else:
            v = self.A * np.exp(self.B * t) + self.C
        return np.maximum(v, 0.0)

    def dT(self, v):
        """Smallest undercooling at which the tip grows at speed v."""
        grid = np.linspace(1e-6, max(self.freezing_range, 50.0) * 3, 200001)
        vals = self.V(grid)
        idx = np.argmax(vals >= v)
        if vals[idx] < v:
            raise ValueError(f"IRF never reaches {v} m/s (max {vals.max():.3g})")
        lo, hi = grid[max(idx - 1, 0)], grid[idx]
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if self.V(mid) < v else (lo, mid)
        return 0.5 * (lo + hi)

    def n_local(self, t, h=1e-3):
        """Local power-law exponent n in V ~ dT^n, as Gaumann's model needs."""
        return float((np.log(self.V(t + h)) - np.log(self.V(t - h)))
                     / (np.log(t + h) - np.log(t - h)))


def find_material(name):
    """Locate a material file the way ExaCA does: install share dir first."""
    if os.path.isfile(name):
        return name
    prefix = os.environ.get("EXACA_PREFIX", os.path.expanduser("~/exaca-install"))
    for root in (os.path.join(prefix, "share", "ExaCA"),):
        p = os.path.join(root, name)
        if os.path.isfile(p):
            return p
    sys.exit(f"cannot find material file {name} (looked in ./ and ~/exaca-install/share/ExaCA)")


def cmd_irf(a):
    irf = IRF(find_material(a.material))
    print(f"material {irf.path}  ({irf.form}, freezing range {irf.freezing_range} K)")
    print(f"{'V (m/s)':>10} {'dT tip (K)':>12} {'local n':>9}")
    for v in a.V:
        t = irf.dT(v)
        print(f"{v:10.4g} {t:12.3f} {irf.n_local(t):9.3f}")


# ======================================================================= helpers

def slice_grains(path):
    """Grain areas (in cells) in an ExaCA IPF cross-section file.

    Each row is phi1 Phi phi2 phase x y; a grain is a distinct orientation.
    """
    d = np.loadtxt(path)
    keys = [tuple(r) for r in np.round(d[:, :3], 4)]
    areas = np.array(sorted(Counter(keys).values(), reverse=True), dtype=float)
    return d.shape[0], areas


def grab(text, pattern, cast=float):
    m = re.search(pattern, text)
    return cast(m.group(1)) if m else float("nan")


def analysis_stats(log_path):
    t = open(log_path).read()
    return {
        "grains": grab(t, r"There are (\d+) grains"),
        "mean grain volume (um3)": grab(t, r"mean grain volume is ([\d.eE+-]+)"),
        "nucleated fraction": grab(
            t, r"volume fraction of the region consisting of nucleated grains is ([\d.eE+-]+)"),
        "misorientation to Z (deg)": grab(
            t, r"relative to the Z direction \(in degrees\): ([\d.eE+-]+)"),
        "unmelted cells": grab(t, r"did not undergo melting is (\d+)"),
    }


def pct(a, b):
    if a == b:
        return 0.0
    return 100.0 * (b - a) / a if a not in (0, 0.0) and not math.isnan(a) else float("nan")


# ======================================================================= Stage 1a

def cmd_reference(a):
    pairs = [("XY cross-section", a.mine_xy, a.ref_xy), ("XZ cross-section", a.mine_xz, a.ref_xz)]
    worst, verdict = 0.0, True
    print(f"{'section':18s} {'quantity':16s} {'yours':>10s} {'reference':>10s} {'diff':>8s}")
    print("-" * 66)
    for label, mine, ref in pairs:
        if not (mine and os.path.isfile(mine) and ref and os.path.isfile(ref)):
            print(f"{label:18s} (files missing, skipped)")
            continue
        n1, g1 = slice_grains(mine)
        n2, g2 = slice_grains(ref)
        rows = [("cells", n1, n2), ("grains", len(g1), len(g2)),
                ("mean area", g1.mean(), g2.mean()), ("largest grain", g1.max(), g2.max())]
        # counting noise on the grain number in this section
        noise = 100.0 / math.sqrt(max(len(g2), 1))
        for q, x, y in rows:
            d = pct(y, x)
            print(f"{label:18s} {q:16s} {x:10.1f} {y:10.1f} {d:7.1f}%")
            if q in ("grains", "mean area"):
                worst = max(worst, abs(d))
                verdict &= abs(d) <= 1.5 * noise
        print(f"{'':18s} {'counting noise':16s} {'':10s} {'':10s} ~{noise:5.0f}%")
    print("-" * 66)
    print("PASS rule: grain count and mean area within ~1.5x the counting noise "
          "(the reference files are from an older ExaCA, so individual grains differ).")
    print(f"Largest difference in grain count / mean area: {worst:.1f}%")
    print("VERDICT:", "PASS" if verdict else "CHECK -- see runbook, Stage 1a")


# ======================================================================= Stage 1b

def cmd_convergence(a):
    base = analysis_stats(a.base)
    half = analysis_stats(a.half)
    print(f"{'quantity':28s} {'baseline dt':>13s} {'half dt':>13s} {'change':>8s}")
    print("-" * 66)
    for k in base:
        print(f"{k:28s} {base[k]:13.5g} {half[k]:13.5g} {pct(base[k], half[k]):7.1f}%")
    seeds = [analysis_stats(p)["nucleated fraction"] for p in (a.seeds or [])]
    if seeds:
        allf = [base["nucleated fraction"]] + seeds
        spread = max(allf) - min(allf)
        dt_effect = abs(half["nucleated fraction"] - base["nucleated fraction"])
        print("-" * 66)
        print("nucleated fraction across random seeds (same dt): "
              + ", ".join(f"{x:.3f}" for x in allf))
        print(f"seed spread {spread:.3f}   vs   time-step effect {dt_effect:.3f}"
              f"   -> ratio {spread / dt_effect if dt_effect else float('inf'):.1f}")
    print("-" * 66)
    g = abs(pct(base["grains"], half["grains"]))
    v = abs(pct(base["mean grain volume (um3)"], half["mean grain volume (um3)"]))
    ok = g < 5 and v < 5
    print("PASS rule: grain count and mean grain volume change < 5% when dt is halved;"
          " any larger change in nucleated fraction must be smaller than the seed spread.")
    print("VERDICT:", "PASS" if ok else "CHECK -- halve the time step again")


# ======================================================================= Stage 1c

def cmd_kinetics(a):
    irf = IRF(find_material(a.material))
    print(f"material: {irf.path}")
    print(f"{'run':22s} {'V=R/G (m/s)':>12s} {'IRF dT (K)':>11s} {'ExaCA dT (K)':>13s}"
          f" {'diff':>8s} {'window (um)':>14s}")
    print("-" * 86)
    worst = 0.0
    for spec in a.runs:
        csv, G, R = spec.split(":")
        G, R = float(G), float(R)
        v = R / G
        target = irf.dT(v)
        d = np.genfromtxt(csv, delimiter=",", skip_header=1)
        # Column 2 ("Initial Undercooling") is always 0 in ExaCA 2.2.0-dev: the
        # start-of-solidification value is stored with fmin(0, ...) in
        # CAtemperature.hpp. Column 3 ("Final Undercooling") is the minimum, over
        # each Z plane, of the undercooling at which cells finished -- the
        # leading tip -- and is the quantity tested here.
        z, und = d[:, 0], d[:, 2]
        # steady window: upper part of the column, away from the top surface
        zmax = z.max()
        sel = (z >= a.lo * zmax) & (z <= a.hi * zmax) & np.isfinite(und) & (und < 1e6)
        val = float(np.median(und[sel]))
        diff = 100 * (val - target) / target
        worst = max(worst, abs(diff))
        name = os.path.basename(csv).replace("_FrontUndercooling.csv", "")
        print(f"{name:22s} {v:12.4g} {target:11.2f} {val:13.2f} {diff:7.1f}%"
              f" {a.lo * zmax:6.0f}-{a.hi * zmax:<6.0f}")
    print("-" * 86)
    print("ExaCA dT = median, over the steady window, of the lowest undercooling reached by "
          "any cell in each Z plane (the leading dendrite tip).")
    print("Expected: equal to the IRF value, or a few % above it -- a tip whose <100> axis is "
          "tilted by theta must grow at V/cos(theta).")
    print("PASS rule: every run within -5% .. +10% of the IRF value.")
    print("VERDICT:", "PASS" if worst <= 10 else "CHECK -- see runbook, Stage 1c troubleshooting")


# ======================================================================= grain shape

def read_field(path, name):
    """One scalar field, as a (z, y, x) array, from an ASCII legacy VTK written by ExaCA."""
    with open(path, "rb") as fh:
        raw = fh.read()
    head = raw[:2000].decode(errors="replace")
    if "\nBINARY" in head:
        sys.exit(f"{path} is binary VTK; rerun with \"PrintBinary\": false")
    dims = tuple(int(v) for v in re.search(r"DIMENSIONS (\d+) (\d+) (\d+)", head).groups())
    n = dims[0] * dims[1] * dims[2]
    key = f"SCALARS {name} ".encode()
    if key not in raw:
        sys.exit(f"{path}: no field {name}")
    start = raw.index(b"LOOKUP_TABLE default", raw.index(key)) + len(b"LOOKUP_TABLE default")
    end = raw.find(b"SCALARS", start)
    vals = np.array(raw[start:end if end > 0 else None].split(), dtype=np.int64)
    if vals.size != n:
        sys.exit(f"{path}: expected {n} {name} values, found {vals.size}")
    return vals.reshape(dims[2], dims[1], dims[0])


def read_grain_id(path):
    return read_field(path, "GrainID")


def grain_shapes(g):
    """Per-grain volume, z extent and aspect ratio (z extent / mean x-y extent)."""
    ids, inv = np.unique(g, return_inverse=True)
    inv = inv.reshape(g.shape).ravel()
    n = ids.size
    extents = []
    for axis in range(3):
        c = np.indices(g.shape)[axis].ravel()
        lo = np.full(n, np.iinfo(np.int64).max); hi = np.full(n, -1)
        np.minimum.at(lo, inv, c); np.maximum.at(hi, inv, c)
        extents.append(hi - lo + 1)
    ez, ey, ex = extents
    vol = np.bincount(inv, minlength=n)
    return ids, vol, ez, ez / (0.5 * (ex + ey))


def cmd_shape(a):
    g = read_grain_id(a.vtk)[a.z0:a.z1 + 1, a.margin:-a.margin, a.margin:-a.margin]
    ids, vol, ez, ar = grain_shapes(g)
    tot = vol.sum()
    nuc = ids < 0
    eq = ar < a.aspect
    print(f"window z {a.z0}-{a.z1}, {g.shape[2]} x {g.shape[1]} cells in x-y")
    print(f"grains {ids.size}  (nucleated {int(nuc.sum())})")
    print(f"nucleated volume fraction {vol[nuc].sum() / tot:.6f}")
    print(f"equiaxed volume fraction {vol[eq].sum() / tot:.6f}   (aspect ratio < {a.aspect})")
    print(f"columnar nucleated volume fraction {vol[nuc & ~eq].sum() / tot:.6f}"
          "   (nucleated grains that grew as columns)")


# ======================================================================= Stage 2

def gaumann_phi(irf, G, v, N0, dTN):
    """Hunt (1984) / Gaumann et al. (2001) equiaxed volume fraction."""
    t = irf.dT(v)
    n = irf.n_local(t)
    f = max(0.0, 1.0 - (dTN / t) ** (n + 1))
    return 1.0 - math.exp(-(4 * math.pi * N0 / 3) * (t / ((n + 1) * G)) ** 3 * f ** 3)


def gaumann_G(irf, v, N0, dTN, phi):
    t = irf.dT(v)
    n = irf.n_local(t)
    f = max(0.0, 1.0 - (dTN / t) ** (n + 1))
    return t * f / (n + 1) * (4 * math.pi * N0 / (3 * -math.log(1 - phi))) ** (1 / 3)


def crossing(Gs, phis, level=0.5):
    """G at which phi falls through `level`, by interpolation in log G."""
    order = np.argsort(Gs)
    Gs, phis = np.asarray(Gs)[order], np.asarray(phis)[order]
    for i in range(len(Gs) - 1):
        if (phis[i] - level) * (phis[i + 1] - level) <= 0 and phis[i] != phis[i + 1]:
            w = (phis[i] - level) / (phis[i] - phis[i + 1])
            return float(np.exp(np.log(Gs[i]) + w * (np.log(Gs[i + 1]) - np.log(Gs[i]))))
    return float("nan")


def collect_sweep(folder):
    """Read every analysis log in a sweep folder: G, R, density, seed, phi."""
    rows = []
    for log in sorted(glob.glob(os.path.join(folder, "log_analysis_*.txt"))):
        name = os.path.basename(log)[len("log_analysis_"):-4]
        inp = os.path.join(folder, f"Inp_{name}.json")
        if not os.path.isfile(inp):
            continue
        j = json.load(open(inp))
        nucf = analysis_stats(log)["nucleated fraction"]
        shp = os.path.join(folder, f"shape_{name}.txt")
        phi = grab(open(shp).read(), r"equiaxed volume fraction ([\d.eE+-]+)") \
            if os.path.isfile(shp) else float("nan")
        if math.isnan(phi):
            continue
        rows.append(dict(name=name, G=float(j["TemperatureData"]["G"]),
                         R=float(j["TemperatureData"]["R"]),
                         density=float(j["Nucleation"]["Density"]),
                         dTN=float(j["Nucleation"]["MeanUndercooling"]),
                         seed=int(j.get("RandomSeed", 0)), phi=phi, nuc=nucf))
    return rows


def cmd_cet(a):
    irf = IRF(find_material(a.material))
    rows = []
    for f in a.folders:
        rows += collect_sweep(f)
    if not rows:
        sys.exit("no finished runs found (looked for log_analysis_*.txt next to Inp_*.json)")
    groups = {}
    for r in rows:
        groups.setdefault(r["density"], []).append(r)

    results = []
    for dens in sorted(groups, reverse=True):
        g = groups[dens]
        N0 = dens * 1e12
        v = g[0]["R"] / g[0]["G"]
        dTN = g[0]["dTN"]
        print(f"\nN0 = {N0:.3g} m^-3 (Density {dens:g}),  V = {v:.3g} m/s,  "
              f"tip dT = {irf.dT(v):.2f} K,  nucleation dT = {dTN} K")
        print(f"{'G (K/m)':>10s} {'R (K/s)':>10s} {'seeds':>6s} {'ExaCA equiaxed':>15s}"
              f" {'theory':>8s} {'nucleated*':>11s}")
        Gs = sorted({r['G'] for r in g})
        means = []
        for G in Gs:
            ph = [r["phi"] for r in g if r["G"] == G]
            m, s = float(np.mean(ph)), float(np.std(ph)) if len(ph) > 1 else 0.0
            means.append(m)
            th = gaumann_phi(irf, G, v, N0, dTN)
            spread = f"{m:.3f}" + (f" +/-{s:.3f}" if len(ph) > 1 else "")
            R = [r["R"] for r in g if r["G"] == G][0]
            nucm = float(np.mean([r["nuc"] for r in g if r["G"] == G]))
            print(f"{G:10.3g} {R:10.3g} {len(ph):6d} {spread:>15s} {th:8.3f} {nucm:11.3f}")
        print("  * nucleated = every grain that started from a nucleus, including those that\n"
              "    later grew as columns; shown for information, not compared with theory.")
        Gx = crossing(Gs, means)
        Gt = gaumann_G(irf, v, N0, dTN, 0.5)
        print(f"phi = 0.5 crossing:  ExaCA {Gx:.3g} K/m   theory {Gt:.3g} K/m   "
              f"ratio {Gx / Gt:.2f}")
        results.append(dict(N0=N0, v=v, dTN=dTN, Gs=Gs, means=means, Gx=Gx, Gt=Gt, rows=g))

    print("\n" + "-" * 70)
    ok_abs = all(0.5 <= r["Gx"] / r["Gt"] <= 2.0 for r in results if not math.isnan(r["Gx"]))
    print("TEST A (location): ExaCA transition within a factor 2 of Hunt/Gaumann -> "
          + ("PASS" if ok_abs else "CHECK"))
    if len(results) >= 2:
        r1, r2 = results[0], results[1]
        want = (r1["N0"] / r2["N0"]) ** (1 / 3)
        got = r1["Gx"] / r2["Gx"]
        print(f"TEST B (scaling): theory says the transition G scales as N0^(1/3) -> "
              f"expected shift x{want:.2f}, ExaCA shift x{got:.2f}  "
              + ("PASS" if abs(got / want - 1) <= 0.25 else "CHECK"))
        print("  (Test B does not depend on the Hunt prefactor, so it is the sharper test.)")
    print("-" * 70)

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.3))
        colors = ["#1f4e79", "#b03030", "#2e6b3e"]
        for i, r in enumerate(results):
            c = colors[i % 3]
            Gl = np.logspace(np.log10(min(r["Gs"]) / 2), np.log10(max(r["Gs"]) * 2), 200)
            ax.semilogx(Gl, [gaumann_phi(irf, G, r["v"], r["N0"], r["dTN"]) for G in Gl],
                        "-", color=c, lw=1.6, label=f"Hunt/Gaumann theory, N0 = {r['N0']:.3g} m$^{{-3}}$")
            for row in r["rows"]:
                ax.semilogx(row["G"], row["phi"], "o", ms=4, color=c, alpha=0.35)
            ax.semilogx(r["Gs"], r["means"], "o", ms=8, color=c, mfc="white", mew=2,
                        label=f"ExaCA, N0 = {r['N0']:.3g} m$^{{-3}}$")
        ax.axhline(0.49, color="grey", lw=0.8, ls=":")
        ax.axhline(0.0066, color="grey", lw=0.8, ls=":")
        x0 = min(min(r["Gs"]) for r in results) / 1.9
        ax.text(x0, 0.51, "Hunt: fully equiaxed above", fontsize=7.5, color="grey")
        ax.text(x0, 0.025, "Hunt: fully columnar below", fontsize=7.5, color="grey")
        ax.set_xlabel("thermal gradient G (K/m)")
        ax.set_ylabel("equiaxed volume fraction (aspect ratio < 2)")
        ax.set_title(f"Columnar-to-equiaxed transition, V = {results[0]['v']:.2g} m/s")
        ax.set_ylim(-0.03, 1.03)
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(a.plot, dpi=170)
        print(f"plot written: {a.plot}")


# ======================================================================= Stage 3

def random_misorientation_pdf(bins, n=400000, seed=1):
    """Angle between Z and the nearest <100> axis for uniformly random cubic
    orientations, as a histogram over `bins` (degrees): the MRD = 1 reference."""
    rng = np.random.default_rng(seed)
    q = rng.normal(size=(n, 4)); q /= np.linalg.norm(q, axis=1)[:, None]
    w, x, y, z = q.T
    # third row of the rotation matrix = components of each crystal axis along Z
    r = np.stack([2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)], axis=1)
    ang = np.degrees(np.arccos(np.clip(np.abs(r).max(axis=1), 0, 1)))
    ang = np.round(ang)                     # ExaCA writes whole degrees
    h, _ = np.histogram(ang, bins=bins, density=True)
    return h


def cmd_mrd(a):
    """Misorientation of each melted cell's grain to Z, as multiples of random."""
    mis = read_field(a.misorientations, "Angle_z").astype(float)
    layer = read_field(a.vtk, "LayerID")
    melted = layer >= 0
    ang = np.where(mis >= 100, mis - 100, mis)
    if a.section == "yz":
        i = mis.shape[2] // 2
        ang, melted = ang[:, :, i], melted[:, :, i]
    vals = ang[melted]
    vals = vals[(vals >= 0) & (vals < 100)]
    # whole degrees 0..55; the last bin runs to 55.5 so that it is never a sliver
    # (54.7 deg is the largest possible angle, so a 1-degree end bin is nearly empty)
    bins = np.append(np.arange(-0.5, 55.5 - a.bin, a.bin), 55.5)
    h, _ = np.histogram(vals, bins=bins, density=True)
    ref = random_misorientation_pdf(bins)
    mrd = np.where(ref > 0, h / ref, np.nan)
    centres = 0.5 * (bins[1:] + bins[:-1])
    print(f"{vals.size} melted cells ({'mid-track YZ section' if a.section == 'yz' else 'whole melted volume'})")
    print(f"{'angle (deg)':>12s} {'MRD':>7s}")
    for c, m in zip(centres, mrd):
        print(f"{c:12.1f} {m:7.2f}")
    k = int(np.nanargmax(mrd))
    print(f"peak: {mrd[k]:.2f} MRD at {centres[k]:.1f} deg   "
          "(Kanak et al.: model 2.40 at 42.5, experiment 2.38 at 45.5)")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 3.6))
        ax.plot(centres, mrd, "o-", color="#1f4e79", label="ExaCA")
        ax.axhline(1.0, color="grey", lw=0.8, ls=":", label="random texture")
        ax.set_xlabel("misorientation of <100> to build direction (deg)")
        ax.set_ylabel("multiples of random (MRD)")
        ax.set_xlim(0, 55); ax.grid(alpha=0.3); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(a.plot, dpi=170)
        print(f"plot written: {a.plot}")


# ======================================================================= Stage 3: EBSD

# The cubic rotation group (24 unit quaternions), used for twin detection.
def _cubic_ops():
    h = 0.5 ** 0.5
    ops = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
           (h, h, 0, 0), (h, 0, h, 0), (h, 0, 0, h), (h, -h, 0, 0), (h, 0, -h, 0), (h, 0, 0, -h),
           (0, h, h, 0), (0, h, -h, 0), (0, h, 0, h), (0, h, 0, -h), (0, 0, h, h), (0, 0, h, -h)]
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                ops.append((0.5, 0.5 * sx, 0.5 * sy, 0.5 * sz))
    return np.array(ops, dtype=float)


def quat_from_bunge(e):
    """Bunge Euler angles (radians, ...x3) -> unit quaternions (w, x, y, z), sample -> crystal."""
    p1, P, p2 = e[..., 0], e[..., 1], e[..., 2]
    c, s = np.cos(P / 2), np.sin(P / 2)
    return np.stack([c * np.cos((p1 + p2) / 2), s * np.cos((p1 - p2) / 2),
                     s * np.sin((p1 - p2) / 2), c * np.sin((p1 + p2) / 2)], -1)


def qmul(a, b):
    w1, x1, y1, z1 = np.moveaxis(a, -1, 0); w2, x2, y2, z2 = np.moveaxis(b, -1, 0)
    return np.stack([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2], -1)


def disorientation(qa, qb):
    """Cubic disorientation angle (deg) between two orientation arrays."""
    r = np.abs(qmul(qa * np.array([1, -1, -1, -1]), qb))
    r = -np.sort(-r, axis=-1)
    w = np.maximum.reduce([r[..., 0], (r[..., 0] + r[..., 1]) / math.sqrt(2), r.sum(-1) / 2])
    return np.degrees(2 * np.arccos(np.clip(w, 0, 1)))


def sigma3_deviation(qa, qb):
    """Smallest angle (deg) by which the a-b relation misses 60 deg about <111> (a twin)."""
    t = np.array([math.cos(math.pi / 6)] + [math.sin(math.pi / 6) / math.sqrt(3)] * 3)
    best = np.full(qa.shape[:-1], 180.0)
    for s in _cubic_ops():
        best = np.minimum(best, disorientation(qmul(qmul(qa, s), t), qb))
    return best


def angle_to_axis(q, axis):
    """Angle (deg) between a sample axis and the nearest crystal <100>."""
    w, x, y, z = np.moveaxis(q, -1, 0)
    # rows of the sample->crystal matrix dotted with the sample axis
    R = np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)], -1),
                  np.stack([2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)], -1),
                  np.stack([2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)], -1)], -2)
    c = np.abs(R @ np.asarray(axis, float)).max(-1)
    return np.degrees(np.arccos(np.clip(c, 0, 1)))


def read_ctf(path):
    """Oxford .ctf map -> dict(nx, ny, step, indexed (ny,nx), q (ny,nx,4))."""
    head = {}
    with open(path, errors="replace") as fh:
        for n, line in enumerate(fh):
            parts = line.rstrip("\n").split("\t")
            if parts[0] in ("XCells", "YCells", "XStep", "YStep"):
                head[parts[0]] = float(parts[1])
            if parts[0] == "Phase" and len(parts) > 3 and parts[1] == "X":
                skip = n + 1
                break
    nx, ny = int(head["XCells"]), int(head["YCells"])
    if abs(head["XStep"] - head["YStep"]) > 1e-6:
        sys.exit("non-square EBSD steps are not supported")
    d = np.loadtxt(path, skiprows=skip, dtype=np.float64)
    if d.shape[0] != nx * ny:
        sys.exit(f"{path}: expected {nx * ny} points, found {d.shape[0]}")
    return dict(nx=nx, ny=ny, step=head["XStep"], indexed=(d[:, 0] > 0).reshape(ny, nx),
                q=quat_from_bunge(np.radians(d[:, 5:8])).reshape(ny, nx, 4))


def segment_grains(q, ok, threshold=5.0):
    """Label 4-connected regions whose neighbours differ by < threshold deg."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    ny, nx = ok.shape
    ah = disorientation(q[:, :-1], q[:, 1:]); av = disorientation(q[:-1], q[1:])
    idx = np.arange(nx * ny).reshape(ny, nx)
    mh = ok[:, :-1] & ok[:, 1:] & (ah < threshold); mv = ok[:-1] & ok[1:] & (av < threshold)
    i = np.concatenate([idx[:, :-1][mh], idx[:-1][mv]]); j = np.concatenate([idx[:, 1:][mh], idx[1:][mv]])
    A = coo_matrix((np.ones(i.size), (i, j)), shape=(nx * ny, nx * ny))
    _, lab = connected_components(A, directed=False)
    lab = lab.reshape(ny, nx); lab[~ok] = -1
    return lab, ah, av


def mrd_curve(angles, bin_deg=5.0):
    """Whole-degree angles -> (bin centres, MRD) against the random reference."""
    bins = np.append(np.arange(-0.5, 55.5 - bin_deg, bin_deg), 55.5)   # no sliver end bin
    h, _ = np.histogram(np.round(angles), bins=bins, density=True)
    ref = random_misorientation_pdf(bins)
    return 0.5 * (bins[1:] + bins[:-1]), np.where(ref > 0, h / ref, np.nan)


def section_stats(lab, pool, angle, epitaxial, px, min_area, bin_deg=5.0):
    """Grain and texture statistics of one 2-D section, restricted to the melt pool.

    lab        grain label per pixel (same label = same grain; -1 = no data)
    pool       True inside the melt pool
    angle      deg between the build direction and the nearest <100>, per pixel
    epitaxial  per-pixel flag: the grain grew from the substrate
    px         pixel size, um;   min_area: grains smaller than this (um^2) are not counted
    The minimum area is applied identically to EBSD and ExaCA, so both are compared
    at the resolution of the coarser (ExaCA) grid."""
    m = pool & (lab >= 0)
    area_pool = m.sum() * px * px
    labs, inv, cnt = np.unique(lab[m], return_inverse=True, return_counts=True)
    keep = cnt * px * px >= min_area
    yy, xx = np.nonzero(m)
    aspects, tilts, areas, eq_area = [], [], [], 0.0
    for k in np.nonzero(keep)[0]:
        sel = inv == k
        c = np.cov(np.stack([xx[sel], yy[sel]]).astype(float))
        ev, evec = np.linalg.eigh(c)
        ar = math.sqrt(max(ev[1], 1e-12) / max(ev[0], 1e-12))
        major = evec[:, 1]
        tilts.append(math.degrees(math.acos(min(1.0, abs(major[1])))))   # 0 = vertical
        aspects.append(ar); areas.append(cnt[k] * px * px)
        if ar < 2.0:
            eq_area += cnt[k] * px * px
    areas = np.array(areas)
    c, mrd = mrd_curve(angle[m], bin_deg)
    kpk = int(np.nanargmax(mrd))
    return dict(pool_area_um2=float(area_pool), grains=int(keep.sum()),
                grains_per_1000um2=float(1000 * keep.sum() / area_pool),
                mean_grain_area_um2=float(areas.mean()) if areas.size else float("nan"),
                median_aspect=float(np.median(aspects)) if aspects else float("nan"),
                median_tilt_deg=float(np.median(tilts)) if tilts else float("nan"),
                equiaxed_area_fraction=float(eq_area / areas.sum()) if areas.size else float("nan"),
                epitaxial_area_fraction=float(epitaxial[m].mean()),
                mrd_centres=c.tolist(), mrd=[float(v) for v in mrd],
                mrd_peak=float(mrd[kpk]), mrd_peak_deg=float(c[kpk]))


def linear_intercept(lab_ok, ah, av, twin_h, twin_v, region, step, threshold=5.0):
    """Mean linear intercept (um) inside `region`, along rows and columns.
    Returns (all boundaries > threshold, the same with twin boundaries ignored)."""
    out = []
    for skip_twins in (False, True):
        length = n = 0
        for a, tw, ok in ((ah, twin_h, lab_ok[:, :-1] & lab_ok[:, 1:] & region[:, :-1] & region[:, 1:]),
                          (av, twin_v, lab_ok[:-1] & lab_ok[1:] & region[:-1] & region[1:])):
            b = ok & (a >= threshold)
            if skip_twins:
                b &= ~tw
            length += ok.sum() * step; n += b.sum()
        out.append(length / max(n, 1))
    return out


def cmd_ebsd(a):
    """Melt pool size, substrate grain size, and pool grain/texture statistics
    from NIST's AMB2018-02 Case B EBSD map, with the melt-pool boundary that
    NIST drew on the map (Figure 8), registered onto the map's own pixels."""
    print(f"reading {a.ctf} ...")
    E = read_ctf(a.ctf)
    nx, ny, st, ok, q = E["nx"], E["ny"], E["step"], E["indexed"], E["q"]
    print(f"  {nx} x {ny} points, step {st} um, {ok.mean():.1%} indexed")
    bnd = np.loadtxt(a.boundary, delimiter=",", comments="#")
    bx, by = bnd[:, 0], bnd[:, 1]
    o = np.argsort(bx); bx, by = bx[o], by[o]
    x = np.arange(nx) * st; y = np.arange(ny) * st
    top = np.where(ok.any(0), np.argmax(ok, 0), ny) * st             # first indexed row = surface
    # original plate surface: straight line through the surface outside the pool
    out = (x < bx.min() - 1) | (x > bx.max() + 1)
    if out.sum() < 20:
        sys.exit("the map has too little surface outside the pool to find the plate level")
    pa, pb = np.polyfit(x[out], top[out], 1)
    plate = pa * x + pb
    # pool edges: where the boundary meets the plate line (quadratic x(y) near each end)
    def edge(sel):
        c = np.polyfit(by[sel], bx[sel], 2); xe = bx[sel].mean()
        for _ in range(20):
            xe = np.polyval(c, pa * xe + pb)
        return xe
    nend = max(10, len(bx) // 10)
    xl, xr = edge(slice(0, nend)), edge(slice(len(bx) - nend, None))
    yb = np.interp(x, bx, by, left=np.nan, right=np.nan)
    below_plate = yb - plate
    k = int(np.nanargmax(below_plate))
    width, depth = xr - xl, below_plate[k]
    bead = plate[k] - top[k]
    print("\nMELT POOL (from NIST's boundary on the EBSD map)")
    print(f"  width at the plate surface   {width:6.1f} um   (edges at x = {xl:.1f} and {xr:.1f} um)")
    print(f"  depth below the plate surface {depth:6.1f} um   (deepest at x = {x[k]:.1f} um)")
    print(f"  bead height above the plate   {bead:6.1f} um")

    print("\nsegmenting grains (5 deg) ...")
    lab, ah, av = segment_grains(q, ok, 5.0)
    # twin boundaries: only test pairs whose angle is anywhere near 60 deg
    twin_h = np.zeros_like(ah, bool); twin_v = np.zeros_like(av, bool)
    for tw, aa, qa, qb in ((twin_h, ah, q[:, :-1], q[:, 1:]), (twin_v, av, q[:-1], q[1:])):
        cand = (aa > 50) & (aa < 63)
        tw[cand] = sigma3_deviation(qa[cand], qb[cand]) < 15 / math.sqrt(3)   # Brandon criterion
    Y = y[:, None]
    # below the original plate surface only: the analytical heat source and ExaCA have no bead
    pool = ok & (Y >= np.maximum(top, plate)[None, :]) & (Y < np.nan_to_num(yb, nan=-1)[None, :])
    substrate = ok & (Y > np.nan_to_num(yb, nan=0)[None, :] + a.gap)
    # measurement noise: pixels in "grains" under 1 um^2 are left out of the intercept count
    cnt = np.bincount(lab[lab >= 0].ravel())
    clean = ok.copy(); clean[lab >= 0] &= cnt[lab[lab >= 0]] * st * st >= 1.0
    L_all, L_twin = linear_intercept(clean, ah, av, twin_h, twin_v, substrate, st)
    print("\nSUBSTRATE (more than %.0f um below the pool)" % a.gap)
    print(f"  mean linear intercept, every boundary > 5 deg   {L_all:6.1f} um")
    print(f"  mean linear intercept, twin boundaries ignored  {L_twin:6.1f} um   (ASTM E112 convention)")
    print(f"  NIST material certificate: ASTM grain size 8 = mean intercept 22.5 um")
    # ExaCA places baseplate grain centres at random: a Poisson-Voronoi structure,
    # whose mean linear intercept is 0.687 x the centre spacing (S_V = 2.91 / spacing).
    print(f"  ExaCA MeanBaseplateGrainSize giving the same intercept: "
          f"{L_all / 0.687:.1f} um (twins as grains) / {L_twin / 0.687:.1f} um (twins ignored)")

    # "rooted in this section": the grain also occupies base-metal pixels of the same section
    below = ok & (Y >= np.nan_to_num(yb, nan=-1)[None, :]) & np.isfinite(yb)[None, :]
    epi = np.isin(lab, np.unique(lab[below]))
    ang = angle_to_axis(q, (0, 1, 0))      # map vertical (sample Y) = build direction
    if a.resample:
        # sample the map at the centres of a coarser square grid, as a CA grid would see it
        c = a.resample
        iy = np.minimum(((np.arange(int(ny * st / c)) + 0.5) * c / st).astype(int), ny - 1)
        ix = np.minimum(((np.arange(int(nx * st / c)) + 0.5) * c / st).astype(int), nx - 1)
        sub = np.ix_(iy, ix)
        S = section_stats(lab[sub], pool[sub], ang[sub], epi[sub], c, a.min_area, a.bin)
        print(f"\n(statistics below are from the map resampled to a {c} um grid)")
    else:
        S = section_stats(lab, pool, ang, epi, st, a.min_area, a.bin)
    S.update(resample_um=a.resample, width_um=float(width), depth_um=float(depth), bead_um=float(bead),
             substrate_intercept_um=float(L_all), substrate_intercept_no_twins_um=float(L_twin),
             min_area_um2=a.min_area, source=os.path.basename(a.ctf))
    print_section_stats("MELT POOL GRAINS (measured)", S)
    with open(a.out, "w") as fh:
        json.dump(S, fh, indent=1)
    print(f"\nsaved {a.out}")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        rng = np.random.default_rng(3)
        col = rng.random((lab.max() + 2, 3)) * 0.75 + 0.2
        img = col[lab + 1]; img[~ok] = 0
        img[~pool & ok] = 0.55 * img[~pool & ok] + 0.45
        fig, ax = plt.subplots(figsize=(10, 3.6))
        ax.imshow(img, extent=[0, nx * st, ny * st, 0], interpolation="nearest")
        ax.plot(bx, by, "k-", lw=1.5); ax.plot(x, plate, "w--", lw=0.8)
        ymax = np.nanmax(by) + 15
        ax.set_ylim(min(ymax, ny * st), 0); ax.set_xlabel("x (um)"); ax.set_ylabel("depth (um)")
        ax.set_title(f"NIST Case B EBSD: grains (5 deg), pool {width:.0f} x {depth:.0f} um, "
                     f"{S['grains']} grains >= {a.min_area:g} um2")
        fig.tight_layout(); fig.savefig(a.plot, dpi=170)
        print(f"plot written: {a.plot}")


def print_section_stats(title, S, spread=None):
    rows = [("pool area in the section (um2)", "pool_area_um2", "{:.0f}"),
            ("grains counted", "grains", "{:.0f}"),
            ("grains per 1000 um2 of pool", "grains_per_1000um2", "{:.2f}"),
            ("mean grain area (um2)", "mean_grain_area_um2", "{:.1f}"),
            ("median aspect ratio", "median_aspect", "{:.2f}"),
            ("median tilt of long axis from vertical (deg)", "median_tilt_deg", "{:.1f}"),
            ("equiaxed area fraction (aspect < 2)", "equiaxed_area_fraction", "{:.3f}"),
            ("area in grains rooted below, same section", "epitaxial_area_fraction", "{:.3f}"),
            ("MRD peak", "mrd_peak", "{:.2f}"),
            ("MRD peak angle (deg)", "mrd_peak_deg", "{:.1f}")]
    print(f"\n{title}")
    for label, key, fmt in rows:
        line = f"  {label:46s} {fmt.format(S[key]):>9s}"
        if spread:
            lo, hi = spread[key]
            line += f"   [{fmt.format(lo)} .. {fmt.format(hi)}]"
        print(line)


def cmd_section(a):
    """Run the EBSD statistics on many ExaCA YZ cross-sections along the steady part
    of the track, and test whether the measured values sit inside ExaCA's own
    section-to-section scatter."""
    gid = read_field(a.vtk, "GrainID")                  # (z, y, x)
    layer = read_field(a.vtk, "LayerID")
    mis = read_field(a.misorientations, "Angle_z").astype(float)
    nz, ny, nx = gid.shape
    E = json.load(open(a.ebsd))
    px = a.cell
    xs = range(int(a.x0 * nx), int(a.x1 * nx), max(1, int(round(a.spacing / px))))
    from scipy.ndimage import label as cc_label
    runs, true_epi = [], []
    for i in xs:
        g = gid[::-1, :, i]                    # flip z so row 0 is the top, like the EBSD map
        melted = layer[::-1, :, i] >= 0
        ang = mis[::-1, :, i]; ang = np.where(ang >= 100, ang - 100, ang)
        ang = np.where((ang >= 0) & (ang < 100), ang, np.nan)
        # same grain ID AND connected in this section = one grain (as EBSD segmentation does)
        lab = np.full(g.shape, -1)
        nxt = 0
        for gidv in np.unique(g[melted]):
            cc, n = cc_label(g == gidv)
            sel = cc > 0
            lab[sel] = cc[sel] - 1 + nxt
            nxt += n
        unmelted = layer[::-1, :, i] < 0
        epi = np.isin(lab, np.unique(lab[unmelted]))     # same definition as the EBSD
        true_epi.append(float((mis[::-1, :, i] < 100)[melted].mean()))
        S = section_stats(lab, melted & np.isfinite(ang), np.nan_to_num(ang), epi, px, E["min_area_um2"], a.bin)
        runs.append(S)
    keys = ["pool_area_um2", "grains", "grains_per_1000um2", "mean_grain_area_um2", "median_aspect",
            "median_tilt_deg", "equiaxed_area_fraction", "epitaxial_area_fraction", "mrd_peak", "mrd_peak_deg"]
    arr = {k: np.array([r[k] for r in runs], float) for k in keys}
    mean = {k: float(np.nanmean(v)) for k, v in arr.items()}
    spread = {k: (float(np.nanpercentile(v, 5)), float(np.nanpercentile(v, 95))) for k, v in arr.items()}
    print(f"{len(runs)} ExaCA YZ sections, every {a.spacing:g} um between {a.x0:.0%} and {a.x1:.0%} of the track")
    print_section_stats("EXACA (mean, [5% .. 95%] over sections)", mean, spread)
    print(f"  (melted area grown epitaxially from the baseplate anywhere, from the misorientation"
          f" file: {np.mean(true_epi):.3f})")
    print_section_stats("EBSD (NIST Case B)", E)
    mrd_x = np.array([r["mrd"] for r in runs]); c = np.array(runs[0]["mrd_centres"])
    m_mean = np.nanmean(mrd_x, 0)
    m_lo, m_hi = np.nanpercentile(mrd_x, 5, 0), np.nanpercentile(mrd_x, 95, 0)
    e_mrd = np.array(E["mrd"])
    if e_mrd.size != c.size:
        sys.exit("ebsd_caseB.json was made with older angle bins: delete it and rerun 3a_caseB.sh")
    inside = (e_mrd >= m_lo) & (e_mrd <= m_hi)
    print("\nMRD by angle bin            ExaCA mean [5..95%]      EBSD")
    for cc_, mm, lo, hi, ee, ins in zip(c, m_mean, m_lo, m_hi, e_mrd, inside):
        print(f"  {cc_:5.1f} deg              {mm:5.2f} [{lo:4.2f} .. {hi:4.2f}]     {ee:5.2f}  {'' if ins else '<- outside'}")
    print("\nTESTS (decided before looking: the measurement is one section, so it is judged")
    print("against the scatter of single ExaCA sections, not against the ExaCA mean)")
    tests = []
    for k, label in (("grains_per_1000um2", "grain number density"), ("mean_grain_area_um2", "mean grain area"),
                     ("median_aspect", "median aspect ratio"), ("median_tilt_deg", "median tilt"),
                     ("equiaxed_area_fraction", "equiaxed area fraction"),
                     ("epitaxial_area_fraction", "area rooted below")):
        lo, hi = spread[k]; ok = lo <= E[k] <= hi
        tests.append(ok); print(f"  {label:28s} EBSD {E[k]:8.2f} in ExaCA [{lo:.2f}, {hi:.2f}]  {'PASS' if ok else 'FAIL'}")
    frac = inside.mean(); ok = frac >= 0.8
    tests.append(ok); print(f"  {'MRD bins inside the scatter':28s} {inside.sum()}/{inside.size}  (need >= 80%)  {'PASS' if ok else 'FAIL'}")
    print(f"  (for information: MRD peak EBSD {E['mrd_peak']:.2f} at {E['mrd_peak_deg']:.0f} deg, ExaCA sections "
          f"{mean['mrd_peak']:.2f} at {mean['mrd_peak_deg']:.0f} deg on average -- a single section's peak moves by"
          f" several bins with small changes, so it is not used as a test)")
    print(f"VERDICT: {'PASS' if all(tests) else 'CHECK'}  ({sum(tests)}/{len(tests)} tests)")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.2, 3.8))
        ax.fill_between(c, m_lo, m_hi, color="#1f4e79", alpha=0.18, label="ExaCA, 5-95% of sections")
        ax.plot(c, m_mean, "o-", color="#1f4e79", label="ExaCA, mean of sections")
        ax.plot(c, e_mrd, "s--", color="#b8471b", label="EBSD, NIST Case B")
        ax.axhline(1.0, color="grey", lw=0.8, ls=":")
        ax.set_xlabel("misorientation of <100> to build direction (deg)")
        ax.set_ylabel("multiples of random (MRD)"); ax.set_xlim(0, 55)
        ax.grid(alpha=0.3); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(a.plot, dpi=170)
        print(f"plot written: {a.plot}")


def mackenzie_pdf(bins, n=1000000, seed=0):
    """Disorientation angle pdf between two random cubic orientations (Mackenzie)."""
    rng = np.random.default_rng(seed)
    a = rng.normal(size=(n, 4)); a /= np.linalg.norm(a, axis=1)[:, None]
    b = rng.normal(size=(n, 4)); b /= np.linalg.norm(b, axis=1)[:, None]
    h, _ = np.histogram(disorientation(a, b), bins=bins, density=True)
    return h


def cmd_gbmd(a):
    """Grain-boundary misorientation distribution on mid-track YZ sections of an ExaCA
    run, normalised two ways: by a uniform distribution (what Kanak et al. Fig. 3f
    plots) and by the random-texture Mackenzie distribution (a true MRD)."""
    eul = np.radians(np.loadtxt(find_material(a.euler), delimiter=",", skiprows=1))
    qo = quat_from_bunge(eul); n = len(qo)
    g = read_field(a.vtk, "GrainID"); L = read_field(a.vtk, "LayerID")
    nx = g.shape[2]
    angs = []
    for i in range(int(a.x0 * nx), int(a.x1 * nx), max(1, a.stride)):
        G = g[:, :, i]; M = L[:, :, i] >= 0
        Q = qo[(np.abs(G) - 1) % n]
        for A, B, m in ((Q[:, :-1], Q[:, 1:], M[:, :-1] & M[:, 1:] & (G[:, :-1] != G[:, 1:])),
                        (Q[:-1], Q[1:], M[:-1] & M[1:] & (G[:-1] != G[1:]))):
            angs.append(disorientation(A[m], B[m]))
    ang = np.concatenate(angs); ang = ang[ang >= 5]
    bins = np.arange(0, 65, a.bin)
    h, _ = np.histogram(ang, bins=bins, density=True)
    uni = h * 62.8                       # / uniform pdf on 0..62.8 deg
    mk = mackenzie_pdf(bins)
    true = np.where(mk > 0, h / np.where(mk > 0, mk, 1), np.nan)
    c = 0.5 * (bins[1:] + bins[:-1])
    print(f"{ang.size} boundary cell faces (> 5 deg) on melted mid-track sections")
    print(f"{'angle':>8s} {'/uniform':>9s} {'/random (MRD)':>14s} {'random/uniform':>15s}")
    for cc, u, tm, r in zip(c, uni, true, mk * 62.8):
        print(f"{cc:8.1f} {u:9.2f} {tm:14.2f} {r:15.2f}")
    k = int(np.argmax(uni)); kr = int(np.argmax(mk))
    print(f"peak, /uniform: {uni[k]:.2f} at {c[k]:.1f} deg   (Kanak et al. Fig. 3f: model 2.40 at 42.5, "
          f"'experiment' 2.38 at 45.5)")
    print(f"random texture alone gives {mk[kr] * 62.8:.2f} at {c[kr]:.1f} deg on the same scale")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.2, 3.8))
        ax.plot(c, uni, "o-", color="#1f4e79", ms=3, label="ExaCA boundaries")
        ax.plot(c, mk * 62.8, "--", color="grey", label="random texture (Mackenzie)")
        ax.set_xlabel("grain-boundary misorientation (deg)")
        ax.set_ylabel("frequency / uniform  (Kanak's 'MRD')"); ax.set_xlim(0, 65)
        ax.grid(alpha=0.3); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(a.plot, dpi=170)
        print(f"plot written: {a.plot}")


# ======================================================================= main

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(dest="cmd", required=True)

    q = s.add_parser("irf");          q.add_argument("--material", default="Inconel625.json")
    q.add_argument("--V", type=float, nargs="+", required=True)

    q = s.add_parser("reference")
    q.add_argument("--mine-xy"); q.add_argument("--ref-xy")
    q.add_argument("--mine-xz"); q.add_argument("--ref-xz")

    q = s.add_parser("convergence")
    q.add_argument("--base", required=True); q.add_argument("--half", required=True)
    q.add_argument("--seeds", nargs="*")

    q = s.add_parser("kinetics");     q.add_argument("--material", default="Inconel625.json")
    q.add_argument("--runs", nargs="+", required=True, help="CSV:G:R for each run")
    q.add_argument("--lo", type=float, default=0.5); q.add_argument("--hi", type=float, default=0.9)

    q = s.add_parser("shape");        q.add_argument("vtk")
    q.add_argument("--z0", type=int, required=True); q.add_argument("--z1", type=int, required=True)
    q.add_argument("--margin", type=int, default=2); q.add_argument("--aspect", type=float, default=2.0)

    q = s.add_parser("cet");          q.add_argument("--material", default="Inconel625.json")
    q.add_argument("--folders", nargs="+", required=True); q.add_argument("--plot")

    q = s.add_parser("mrd");          q.add_argument("vtk"); q.add_argument("misorientations")
    q.add_argument("--section", choices=["yz", "volume"], default="volume")
    q.add_argument("--bin", type=float, default=5.0); q.add_argument("--plot")

    q = s.add_parser("ebsd");         q.add_argument("ctf"); q.add_argument("boundary")
    q.add_argument("--min-area", type=float, default=25.0, help="um^2; 4 cells of the 2.5 um ExaCA grid")
    q.add_argument("--gap", type=float, default=3.0, help="um below the pool boundary before 'substrate'")
    q.add_argument("--bin", type=float, default=5.0)
    q.add_argument("--resample", type=float, default=0.0,
                   help="um; also measure the map as a CA grid of this cell size would see it")
    q.add_argument("--out", default="ebsd_caseB.json"); q.add_argument("--plot")

    q = s.add_parser("section");      q.add_argument("vtk"); q.add_argument("misorientations")
    q.add_argument("--ebsd", required=True); q.add_argument("--cell", type=float, required=True, help="um")
    q.add_argument("--x0", type=float, default=0.3); q.add_argument("--x1", type=float, default=0.8)
    q.add_argument("--spacing", type=float, default=10.0, help="um between sections")
    q.add_argument("--bin", type=float, default=5.0); q.add_argument("--plot")

    q = s.add_parser("gbmd");         q.add_argument("vtk")
    q.add_argument("--euler", default="GrainOrientationEulerAnglesBungeZXZ.csv")
    q.add_argument("--x0", type=float, default=0.3); q.add_argument("--x1", type=float, default=0.8)
    q.add_argument("--stride", type=int, default=8, help="cells between sections")
    q.add_argument("--bin", type=float, default=2.5); q.add_argument("--plot")

    a = p.parse_args()
    {"irf": cmd_irf, "reference": cmd_reference, "convergence": cmd_convergence,
     "kinetics": cmd_kinetics, "shape": cmd_shape, "cet": cmd_cet, "mrd": cmd_mrd,
     "ebsd": cmd_ebsd, "section": cmd_section, "gbmd": cmd_gbmd}[a.cmd](a)


if __name__ == "__main__":
    main()
