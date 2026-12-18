#!/usr/bin/env python3
"""
thermal_field.py -- Stage 3: analytical temperature history for a single laser
track on a bare plate, written in the format ExaCA's FromFile mode reads.

Replaces CFD for the NIST AMB2018-02 benchmark. The temperature around a heat
source moving at constant speed V along +x is steady in the source's frame, so
it is computed once as T(xi, y, z) with xi = x - V t, and every point's history
is the same curve shifted in time.

Models
  rosenthal   point source (closed form). One free parameter: absorptivity.
  eagar-tsai  Gaussian surface source (one integral per point). Two free
              parameters: absorptivity and beam radius. Rosenthal is its
              zero-radius limit, which the 'selftest' command checks.

Assumptions to state in the thesis: conduction only (no Marangoni flow, no
keyhole), constant material properties, semi-infinite plate, no latent heat.
Calibrating to NIST's measured melt-pool width and depth is what keeps this
defensible for a low-power conduction-mode track.

ExaCA conventions followed (checked against the ExaCA source):
  tm  time the point rises through the LIQUIDUS
  tl  time it falls back through the LIQUIDUS
  cr  cooling rate AT the liquidus, K/s (instantaneous, = V * dT/dxi there)
  coordinates in metres, z = 0 is the plate top, melt pool below it

Commands
  pool       melt-pool width, depth, length, cooling rate for given settings
  calibrate  find absorptivity (and beam radius, eagar-tsai) to match a
             measured width (and depth)
  write      write the x,y,z,tm,tl,cr file on the ExaCA grid
  selftest   check Eagar-Tsai -> Rosenthal and the crossing finder
"""
import argparse, json, math, sys

import numpy as np


# ======================================================================= physics

class Source:
    def __init__(self, props, power, speed, absorptivity, beam_radius, model):
        self.k = props["conductivity_W_mK"]
        self.rho = props["density_kg_m3"]
        self.cp = props["specific_heat_J_kgK"]
        self.alpha = self.k / (self.rho * self.cp)
        self.T0 = props["ambient_K"]
        self.TL = props["liquidus_K"]
        self.P = power
        self.V = speed
        self.eta = absorptivity
        self.r0 = beam_radius            # 1/e^2 radius of the Gaussian
        self.sigma = beam_radius / 2.0   # its standard deviation
        self.model = model
        # quadrature for Eagar-Tsai, in s = sqrt(t'): smooth near t' = 0
        tmax = 400.0 * self.alpha / self.V**2 + 50.0 * (self.sigma**2 + 1e-12) / self.alpha
        smax = math.sqrt(tmax)
        u = np.linspace(0.0, 1.0, 1201)
        self.s = smax * u**2                      # dense near 0
        self.ds_du = 2.0 * smax * u

    def T(self, xi, y, z):
        xi, y, z = np.broadcast_arrays(np.asarray(xi, float), np.asarray(y, float), np.asarray(z, float))
        if self.model == "rosenthal":
            R = np.sqrt(xi**2 + y**2 + z**2)
            R = np.maximum(R, 1e-9)
            return self.T0 + self.eta * self.P / (2 * math.pi * self.k * R) * \
                np.exp(-self.V * (xi + R) / (2 * self.alpha))
        return self._eagar_tsai(xi, y, z)

    def _eagar_tsai(self, xi, y, z, chunk=4000):
        """Eagar & Tsai (1983), Gaussian surface source, depth z <= 0."""
        a, V, sig2 = self.alpha, self.V, self.sigma**2
        pref = self.eta * self.P / (math.pi * self.rho * self.cp * math.sqrt(4 * math.pi * a))
        flat = [v.ravel() for v in (xi, y, z)]
        out = np.empty(flat[0].size)
        s = self.s[None, :]
        t = s**2
        w = self.ds_du[None, :]
        du = 1.0 / (self.s.size - 1)
        for i in range(0, out.size, chunk):
            X = flat[0][i:i + chunk, None]; Y = flat[1][i:i + chunk, None]; Z = flat[2][i:i + chunk, None]
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                zz = np.where(t > 0, Z**2 / (4 * a * t), np.where(Z == 0, 0.0, np.inf))
                expo = -((X + V * t)**2 + Y**2) / (4 * a * t + 2 * sig2) - zz
                # t'^(-1/2) dt' = 2 ds
                f = 2.0 / (2 * a * t + sig2) * np.exp(expo) * w
            f = np.nan_to_num(f, nan=0.0, posinf=0.0)
            out[i:i + chunk] = np.trapezoid(f, dx=du, axis=1)
        return (self.T0 + pref * out).reshape(xi.shape)


def crossings(src, y, z, xi_lo, xi_hi, dxi):
    """For each (y, z) row: front and back xi where T crosses the liquidus,
    and dT/dxi at the back crossing. NaN where the point never melts."""
    xi = np.arange(xi_hi, xi_lo - dxi / 2, -dxi)          # front to back
    Y, Z, XI = np.meshgrid(y, z, xi, indexing="ij")        # (ny, nz, nxi)
    Tf = src.T(XI, Y, Z)
    above = Tf >= src.TL
    melted = above.any(axis=2)
    n = xi.size
    first = np.argmax(above, axis=2)                       # first index above (front)
    last = n - 1 - np.argmax(above[:, :, ::-1], axis=2)    # last index above (back)
    front = np.full(melted.shape, np.nan); back = np.full(melted.shape, np.nan)
    grad = np.full(melted.shape, np.nan)
    idx = np.argwhere(melted)
    for (i, j) in idx:
        f, l = first[i, j], last[i, j]
        if f == 0 or l == n - 1:
            raise SystemExit("melt pool reaches the edge of the search window; widen it")
        T1, T2 = Tf[i, j, f - 1], Tf[i, j, f]               # below -> above, moving back in xi
        front[i, j] = xi[f - 1] + (src.TL - T1) / (T2 - T1) * (xi[f] - xi[f - 1])
        T1, T2 = Tf[i, j, l], Tf[i, j, l + 1]               # above -> below
        back[i, j] = xi[l] + (T1 - src.TL) / (T1 - T2) * (xi[l + 1] - xi[l])
        grad[i, j] = (T1 - T2) / dxi                        # dT/dxi > 0 behind the source
    return front, back, grad


def search_window(src):
    """xi range that safely contains the melt pool, from the centre line."""
    def t_axis(xi):
        return src.T(np.array([xi]), 0.0, 0.0)[0]
    # front: march forward from just behind the source
    step = 2e-6
    xi = 0.0
    while t_axis(xi) > src.TL and xi < 5e-3:
        xi += step
    front = xi
    xi = -step
    while t_axis(xi) > src.TL and xi > -2e-2:
        xi -= step * 4
    back = xi
    if t_axis(-step) < src.TL:
        raise SystemExit("surface never reaches the liquidus: absorbed power too low")
    return back - 20e-6, front + 20e-6


def pool_size(src, dxi=1e-6):
    lo, hi = search_window(src)
    # depth along the axis below the deepest point: scan z under the centre line
    zs = -np.arange(0.0, 3e-3, dxi)
    ys = np.arange(0.0, 3e-3, dxi)
    # coarse first
    xi = np.arange(lo, hi, 2 * dxi)
    peak_z = []
    for z in zs:
        if src.T(xi, 0.0, z).max() < src.TL:
            break
        peak_z.append(z)
    depth = -peak_z[-1] if peak_z else 0.0
    half = 0.0
    for y in ys:
        if src.T(xi, y, 0.0).max() < src.TL:
            break
        half = y
    length = hi - lo - 40e-6
    f, b, g = crossings(src, np.array([0.0]), np.array([0.0]), lo, hi, dxi)
    return dict(width=2 * half, depth=depth, length=float(f[0, 0] - b[0, 0]),
                cr_centre=float(src.V * g[0, 0]), window=(lo, hi))


# ======================================================================= I/O

def load_props(path):
    p = json.load(open(path))
    for k in ("conductivity_W_mK", "density_kg_m3", "specific_heat_J_kgK", "ambient_K", "liquidus_K"):
        if k not in p:
            sys.exit(f"{path}: missing '{k}'")
    return p


def make_source(a, eta=None, r0=None):
    props = load_props(a.props)
    return Source(props, a.power, a.speed,
                  a.absorptivity if eta is None else eta,
                  (a.beam_radius if r0 is None else r0) * 1e-6, a.model)


def report(src, ps):
    print(f"model {src.model}, P = {src.P} W, V = {src.V} m/s, absorptivity {src.eta:.4f}, "
          f"beam radius {src.r0 * 1e6:.1f} um, alpha {src.alpha:.3e} m2/s, liquidus {src.TL} K")
    print(f"  melt pool width   {ps['width'] * 1e6:8.1f} um")
    print(f"  melt pool depth   {ps['depth'] * 1e6:8.1f} um")
    print(f"  melt pool length  {ps['length'] * 1e6:8.1f} um   (surface centre line)")
    print(f"  cooling rate at liquidus, centre line tail   {ps['cr_centre']:.3e} K/s")


# ======================================================================= commands

def cmd_pool(a):
    src = make_source(a)
    report(src, pool_size(src))


def cmd_calibrate(a):
    W = a.target_width * 1e-6
    D = a.target_depth * 1e-6 if a.target_depth else None

    def eta_for_width(r0):
        lo, hi = 0.01, 1.0
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            w = pool_size(make_source(a, mid, r0), dxi=a.resolution * 1e-6)["width"]
            if abs(w - W) <= 0.005 * W:
                return mid
            lo, hi = (mid, hi) if w < W else (lo, mid)
        return 0.5 * (lo + hi)

    if a.model == "rosenthal" or D is None:
        eta = eta_for_width(a.beam_radius)
        src = make_source(a, eta)
        ps = pool_size(src)
        report(src, ps)
        print(f"CALIBRATED absorptivity {eta:.5f} beam_radius_um {a.beam_radius:.3f}")
        if D is not None:
            print(f"  depth error vs target {100 * (ps['depth'] - D) / D:+.1f}%"
                  "   (Rosenthal cannot fit depth and width together; try --model eagar-tsai)")
        return
    # Eagar-Tsai: depth falls as the beam widens at fixed width -> bisect radius
    lo, hi = 1.0, a.max_radius
    best = None
    for _ in range(16):
        r0 = 0.5 * (lo + hi)
        eta = eta_for_width(r0)
        d = pool_size(make_source(a, eta, r0), dxi=a.resolution * 1e-6)["depth"]
        best = (r0, eta, d)
        print(f"  trying beam radius {r0:6.1f} um -> absorptivity {eta:.3f}, depth {d*1e6:.1f} um", flush=True)
        if abs(d - D) <= 0.01 * D:
            break
        lo, hi = (r0, hi) if d > D else (lo, r0)
    r0, eta, d = best
    src = make_source(a, eta, r0)
    ps = pool_size(src)
    report(src, ps)
    print(f"  width error {100 * (ps['width'] - W) / W:+.1f}%, depth error {100 * (ps['depth'] - D) / D:+.1f}%")
    print(f"CALIBRATED absorptivity {eta:.5f} beam_radius_um {r0:.3f}")


def cmd_write(a):
    src = make_source(a)
    dx = a.cell * 1e-6
    lo, hi = search_window(src)
    ps = pool_size(src)
    ny = int(math.ceil(ps["width"] / 2 / dx)) + 2
    nz = int(math.ceil(ps["depth"] / dx)) + 2
    y = np.arange(-ny, ny + 1) * dx
    z = -np.arange(0, nz + 1) * dx
    yp = np.arange(0, ny + 1) * dx              # field is symmetric in y
    print(f"computing T on {yp.size} x {z.size} cross-section points x "
          f"{int((hi - lo) / dx)} positions along the track ...", flush=True)
    f, b, g = crossings(src, yp, z, lo, hi, dx)
    # mirror y >= 0 to the full cross-section
    F = np.concatenate([f[:0:-1], f]); B = np.concatenate([b[:0:-1], b]); Gd = np.concatenate([g[:0:-1], g])
    melted = np.isfinite(F)
    # track segment: x from x0, long enough that every listed time is >= 0
    nx = int(round(a.length * 1e-6 / dx))
    x0 = (math.ceil(np.nanmax(F) / dx) + 1) * dx
    xs = x0 + np.arange(nx) * dx
    jj, kk = np.nonzero(melted)
    n_cells = jj.size
    rows = np.empty((nx * n_cells, 6))
    for i, x in enumerate(xs):
        s = slice(i * n_cells, (i + 1) * n_cells)
        rows[s, 0] = x
        rows[s, 1] = y[jj]
        rows[s, 2] = z[kk]
        rows[s, 3] = (x - F[jj, kk]) / src.V            # rises through liquidus
        rows[s, 4] = (x - B[jj, kk]) / src.V            # falls through liquidus
        rows[s, 5] = src.V * Gd[jj, kk]                 # cooling rate at liquidus
    if (rows[:, 3] < 0).any() or (rows[:, 4] <= rows[:, 3]).any() or (rows[:, 5] <= 0).any():
        sys.exit("internal check failed: negative time, tl <= tm, or cr <= 0")
    out = a.out
    if out.endswith(".catemp"):
        rows.astype("<f8").tofile(out)
    else:
        with open(out, "w") as fh:
            fh.write("x,y,z,tm,tl,cr\n")
            np.savetxt(fh, rows, delimiter=",", fmt="%.9e")
    report(src, ps)
    print(f"wrote {out}: {rows.shape[0]:,} records "
          f"({nx} x-positions x {n_cells} melted cells per cross-section, cell {a.cell} um)")
    dom = [int(round((rows[:, c].max() - rows[:, c].min()) / dx)) + 1 for c in range(3)]
    print(f"  ExaCA domain {dom[0]} x {dom[1]} x {dom[2]} cells; last liquidus crossing at "
          f"{rows[:, 4].max() * 1e3:.3f} ms")
    # unmelted margin around the pool (ExaCA otherwise ends its domain at the last melted
    # cell), snapped to the cell lattice: needed to see grains rooted in the base metal
    m = int(math.ceil(a.margin * 1e-6 / dx))
    ylo, yhi = rows[:, 1].min() - m * dx, rows[:, 1].max() + m * dx
    zbot = rows[:, 2].min() - m * dx
    print(f"DOMAIN_YREGION_M {ylo:.6e} {yhi:.6e}")
    print(f"DOMAIN_ZBOTTOM_M {zbot:.6e}")
    dt = min(0.02 * dx / src.V, 0.1 / rows[:, 5].max())
    print(f"SUGGESTED_TIMESTEP_US {dt * 1e6:.4g}")
    print(f"  cooling rate at liquidus: min {rows[:, 5].min():.3g}, median "
          f"{np.median(rows[:, 5]):.3g}, max {rows[:, 5].max():.3g} K/s")


def cmd_selftest(a):
    props = {"conductivity_W_mK": 25.0, "density_kg_m3": 8000.0, "specific_heat_J_kgK": 650.0,
             "ambient_K": 300.0, "liquidus_K": 1623.0}
    ok = True
    ros = Source(props, 140.0, 0.4, 0.4, 1e-6, "rosenthal")
    et = Source(props, 140.0, 0.4, 0.4, 0.2e-6, "eagar-tsai")
    pts = [(-200e-6, 0.0, -30e-6), (-60e-6, 20e-6, -10e-6), (20e-6, 0.0, -25e-6), (-400e-6, 40e-6, 0.0)]
    print("Eagar-Tsai with a 0.2 um beam vs Rosenthal:")
    for p in pts:
        r = float(ros.T(*p)); e = float(et.T(*p))
        err = abs(e - r) / (r - 300.0)
        ok &= err < 0.01
        print(f"  xi={p[0]*1e6:7.1f} y={p[1]*1e6:5.1f} z={p[2]*1e6:6.1f} um   "
              f"Rosenthal {r:8.1f} K   Eagar-Tsai {e:8.1f} K   rise differs {100*err:.2f}%")
    # crossing finder vs a fine brute-force scan on the centre line
    lo, hi = search_window(ros)
    f, b, g = crossings(ros, np.array([0.0]), np.array([-10e-6]), lo, hi, 1e-6)
    xi = np.linspace(lo, hi, 200001)
    T = ros.T(xi, 0.0, -10e-6)
    idx = np.nonzero(T >= ros.TL)[0]
    # xi runs back -> front here, so the last point above the liquidus is the front
    print(f"crossings: front {f[0,0]*1e6:.3f} vs {xi[idx[-1]]*1e6:.3f} um, "
          f"back {b[0,0]*1e6:.3f} vs {xi[idx[0]]*1e6:.3f} um (fine scan)")
    ok &= abs(f[0, 0] - xi[idx[-1]]) < 0.2e-6 and abs(b[0, 0] - xi[idx[0]]) < 0.2e-6
    print("SELFTEST:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(dest="cmd", required=True)

    def common(q):
        q.add_argument("--props", default="IN625_props.json", help="material property file")
        q.add_argument("--power", type=float, default=137.9, help="laser power, W")
        q.add_argument("--speed", type=float, default=0.4, help="scan speed, m/s")
        q.add_argument("--absorptivity", type=float, default=0.4)
        q.add_argument("--beam-radius", type=float, default=50.0, help="1/e^2 radius, um")
        q.add_argument("--model", choices=["rosenthal", "eagar-tsai"], default="eagar-tsai")

    q = s.add_parser("pool"); common(q)
    q = s.add_parser("calibrate"); common(q)
    q.add_argument("--target-width", type=float, required=True, help="um")
    q.add_argument("--target-depth", type=float, help="um")
    q.add_argument("--max-radius", type=float, default=150.0, help="um, upper bound for the beam radius")
    q.add_argument("--resolution", type=float, default=1.0, help="um, search step while fitting")
    q = s.add_parser("write"); common(q)
    q.add_argument("--cell", type=float, default=2.5, help="ExaCA cell size, um")
    q.add_argument("--length", type=float, default=500.0, help="track segment length, um")
    q.add_argument("--margin", type=float, default=15.0, help="unmelted base metal kept around the pool, um")
    q.add_argument("-o", "--out", default="ambench_thermal.csv")
    s.add_parser("selftest")
    a = p.parse_args()
    {"pool": cmd_pool, "calibrate": cmd_calibrate, "write": cmd_write, "selftest": cmd_selftest}[a.cmd](a)


if __name__ == "__main__":
    main()
