"""A textbook-normal adult thoracic column, T6-T11, from the extended RADO set.

    src/extend/.venv/bin/python src/extend/normal_spine.py [--src DIR] [--out DIR] [--only STEM ...]

The extended model is too kyphotic. Use the values of Cramer & Darby
(Clinical Anatomy of the Spine, Spinal Cord, and ANS, 3rd ed., 2014); RADO's
three vertebrae are the paper's T9-T11 (Khadka et al. 2020), not the disc
filenames' T10-T12; model T6-T11 only.

WHAT THE TEXTBOOK FIXES (page numbers are the book's)
  - Normal thoracic kyphosis averages 25 deg, range 10-40, over T2-T12
    (p. 211, Lemire et al. 1996).
  - The curve comes from wedge-shaped vertebral BODIES; thoracic discs are of
    about equal thickness in front and behind (p. 17, 211, 233).
  - Body wedging increases from T1 to T7, then decreases incrementally until
    L2 (p. 212, Masharawi et al. 2008); more than 5 deg in one vertebra is
    abnormal (p. 211).
  - Thoracic bodies grow from T3 to T12 (p. 211, 218).
The extended set had 34 deg over its six thoracic steps, put most of each
step into wedged discs (5.4 mm in front, 7.1 mm behind), and used one vertebra
at every level.

WHERE THE TEXTBOOK GIVES NO NUMBER, THE LITERATURE DOES
  - Body and disc heights: Busscher et al. 2010, Eur Spine J 19:1104, Table 3
    (CT, 6 male cadavers, mean 72 y): central body height VBHc and disc
    height IDH (IDH of Tk taken as the Tk-Tk+1 disc).
  - Body width: Singh et al. 2011, Asian Spine J 5:20, Table 3, as ratios to
    T10 (RADO's middle vertebra), as on cad-dev.
  - Body depth: no per-level table found; unchanged.

THE WEDGE PROFILE
The textbook gives the total (25 deg, T2-T12) and the shape (rising to T7,
falling to L2), not per-level numbers. Here the shape is triangular: w(k)
proportional to (k - 0.5)/6.5 up to T7 (k = 7) and to (14 - k)/7 after it
(L2 = 14 is zero), scaled so T2..T12 sum to 25 deg. T6..T11 get 3.23, 3.82,
3.27, 2.73, 2.18 and 1.64 deg (16.9 deg in all); none exceeds 5.

HOW THE MAP IS BUILT
Every body of the set is moved by one smooth map, so whatever fits together
now still fits afterwards (roots in their foramina, vessels on the bodies):
  1. Straighten: a point is (s, u, v) about the cord centerline
     (centreline.json, Gaussian-smoothed), u to the patient's left, v
     posterior.
  2. Re-slab: the endplate planes, fitted where each vertebra touches its
     discs and expressed in (s, u, v), split every column of fixed (u, v)
     into body and disc slabs. They map monotonically (PCHIP, C1) onto new
     slabs perpendicular to the cord: discs of height IDH, bodies of height
     VBHc + w|v_c| (the bend below shortens the body centre by w|v_c|).
     So the new discs are parallel and the old disc wedge is gone.
  3. Re-bend: (s', u, v) is placed on a new planar centerline whose
     curvature is w_k spread over body k (Gaussian-smoothed), zero in the
     discs. The bodies take the textbook wedge; the discs stay parallel.
  4. Widen: inside the body region u scales with Singh's ratio, fading to
     zero across the posterior body wall (canal, pedicles, roots and
     ganglia stay put) and, for vessels, in front of the body (aorta).
The column is anchored at the T8-T9 disc: its centre and direction do not
move.

Then the top is cut flat at the upper surface of the T5-T6 disc (T6-T11
only) and everything above it, including the whole T5 level unit (__up4),
is dropped. RADO's own lead hardware is not copied.
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

SRC = os.path.join(ROOT, "fem", "out", "geometry", "rado_up4")
OUT = os.path.join(ROOT, "fem", "out", "geometry", "normal_t6_t11")
PREFIX = "T8-10 - "

# ---------------------------------------------------------------- the spec
KYPHOSIS_T2_T12_DEG = 25.0
BUSSCHER_2010 = {   # level: (VBHa, VBHc, VBHp, IDH of the disc below), mm
    "T6": (19.1, 18.1, 21.7, 5.3), "T7": (19.8, 19.3, 22.4, 5.2),
    "T8": (20.1, 19.8, 22.7, 4.9), "T9": (21.4, 21.3, 23.7, 4.8),
    "T10": (23.3, 22.2, 25.3, 5.9), "T11": (24.2, 24.2, 27.1, 6.1),
    "T12": (25.6, 25.5, 28.5, 9.3)}
T5_T6_DISC_MM = 5.3          # not in the table we have; taken equal to T6-T7
SINGH_2011_WIDTH = {"T6": 24.69, "T7": 25.85, "T8": 26.65, "T9": 27.39,
                    "T10": 29.07, "T11": 32.07, "T12": 34.31}
WIDTH_ANCHOR = "T10"
LEVELS = ["T11", "T10", "T9", "T8", "T7", "T6"]          # inferior to superior
VERTEBRA = {"T11": "V1-2", "T10": "V1-3", "T9": "V1-4", "T8": "V1-4__up1",
            "T7": "V1-4__up2", "T6": "V1-4__up3"}
DISC_BELOW = {"T11": "T_disk_12_Lx-1", "T10": "T_disk_11_12x-1", "T9": "T_disk_10_11x-1",
              "T8": "T_disk_9_10x-1", "T7": "T_disk_8_9x-1__up1", "T6": "T_disk_7_8x-1__up2"}
TOP_DISC = "T_disk_6_7x-1__up3"                           # T5-T6
DROP_SUFFIX = "__up4"                                     # the T5 unit and the T4-T5 disc
SKIP_PREFIX = ("SCS Lead",)
EXACT_PIPES = ("vertebra", "disc")
AORTA_TOP_MM = 12.0                     # the aorta ends this far above the top plane: its topmost branch joins it ~9 mm up      # mapped exactly; every other body that is not a canal sweep gets SpineMap.smooth
T5_NERVE_SUFFIX = "__up3"
T5_NERVE_PARTS = ("AprilRoot", "smallRoot", "SmallRoot", "additional_menginges", "AprilDorsalRootsBloodParallel")

# ---------------------------------------------------------------- the map's knobs
SMOOTH_OLD_MM = 3.0          # Gaussian on the old cord centerline
SMOOTH_KAPPA_MM = 1.5        # Gaussian on the new curvature (no kinks at body edges)
TILT_V = (-42.0, 12.0)       # endplate tilts act over the column; held constant outside
WALL_V = (-15.0, -5.0)       # width fades out across the posterior body wall
VESSEL_FRONT_V = (-37.0, -25.0)
HALF_WIDTH_MM, SAT_BLEND_MM = 22.0, 4.0
MAP_TOL_MM = 0.02            # split edges until straight triangles follow the map to 20 um
                             # (conform.py drops slivers under 50 um)
CONTACT_MM = 0.6             # vertebra triangles this close to a disc are endplate


def textbook_wedges():
    """deg per vertebra T1..L2 (k = 1..14), triangular, T2..T12 summing to 25."""
    k = np.arange(1, 15, dtype=float)
    raw = np.where(k <= 7, (k - 0.5)/6.5, (14 - k)/7.0)
    raw = np.clip(raw, 0, None)
    scale = KYPHOSIS_T2_T12_DEG / raw[1:12].sum()
    return {("T%d" % int(i) if i <= 12 else "L%d" % int(i - 12)): float(r*scale) for i, r in zip(k, raw)}


WEDGE_DEG = textbook_wedges()


def smootherstep(t):
    t = np.clip(t, 0, 1)
    return t**3*(t*(6*t - 15) + 10)


def sat(x, b=HALF_WIDTH_MM, a=SAT_BLEND_MM):
    """x up to |x| = b - a, then a C2 roll-off to +-b (cad-dev level_shape.sat)."""
    t = np.clip((np.abs(x) - (b - a))/(2*a), 0, 1)
    integral = t**6 - 3*t**5 + 2.5*t**4
    return np.sign(x)*np.where(np.abs(x) <= b - a, np.abs(x), b - a + 2*a*(t - integral))


def clamp_smooth(v, lo, hi, a=4.0):
    """v inside [lo, hi], rolling off (C2) to constants beyond; for the tilt terms."""
    mid, half = (lo + hi)/2, (hi - lo)/2
    return mid + sat(v - mid, b=half, a=a)


# ---------------------------------------------------------------- curves
class OldFrame:
    """(s, u, v) about the smoothed cord centerline; s extended straight past both ends."""

    def __init__(self, path, step=0.05, pad=120.0):
        """The curve is a C2 cubic spline through the Gaussian-smoothed samples,
        evaluated exactly. Interpolating the samples linearly (a 0.5 mm
        polyline) made the foot of the perpendicular jump at every vertex by
        distance x vertex angle: 0.06 mm for the aorta 54 mm in front."""
        from scipy.interpolate import CubicSpline
        cl = json.load(open(path))
        self.x0 = float(cl["x0_mm"])
        s = np.asarray(cl["s_mm"], float)
        P = np.asarray(cl["points_mm"], float)
        ds = float(np.median(np.diff(s)))
        n = int(np.ceil(4*SMOOTH_OLD_MM/ds))
        Q = np.vstack([2*P[0] - P[n:0:-1], P, 2*P[-1] - P[-2:-n - 2:-1]])
        Q = gaussian_filter1d(Q, SMOOTH_OLD_MM/ds, axis=0)[n:n + len(P)]
        Q[:, 0] = self.x0
        self.spline = CubicSpline(s, Q, axis=0)
        self.lo, self.hi = float(s[0]), float(s[-1])
        self.p_lo, self.p_hi = self.spline(self.lo), self.spline(self.hi)
        t = self.spline(np.array([self.lo, self.hi]), 1)
        self.t_lo, self.t_hi = t[0]/np.linalg.norm(t[0]), t[1]/np.linalg.norm(t[1])
        # dense samples only to start the foot-point search
        self.s = np.arange(self.lo - pad, self.hi + pad + step/2, step)
        self.P = self._points(self.s)
        self.tree = cKDTree(self.P[:, 1:])

    def _points(self, s):
        s = np.atleast_1d(np.asarray(s, float))
        out = self.spline(np.clip(s, self.lo, self.hi))
        lo, hi = s < self.lo, s > self.hi
        out[lo] = self.p_lo + (s[lo] - self.lo)[:, None]*self.t_lo
        out[hi] = self.p_hi + (s[hi] - self.hi)[:, None]*self.t_hi
        return out

    def _tangents(self, s):
        s = np.atleast_1d(np.asarray(s, float))
        T = self.spline(np.clip(s, self.lo, self.hi), 1)
        T[s < self.lo] = self.t_lo
        T[s > self.hi] = self.t_hi
        return T/np.linalg.norm(T, axis=1)[:, None]

    def suv(self, xyz):
        """(s, u, v), s the foot of the perpendicular from the point to the
        curve. One tangent step from the nearest sample is not enough: for a
        point 20 mm off the curve it jumps by ~10 um when the nearest sample
        changes, which the adaptive mapping then chases. A few fixed-point
        steps (contraction ~ curvature x distance, ~0.07 here) make it
        continuous."""
        xyz = np.atleast_2d(np.asarray(xyz, float))
        _, i = self.tree.query(xyz[:, 1:])
        s = self.s[i]
        for _ in range(6):
            P, _U, V, T = self.at(s)
            s = s + ((xyz - P)*T).sum(1)
        P, _U, V, _T = self.at(s)
        d = xyz - P
        return s, d[:, 0], (d*V).sum(1)

    def at(self, s):
        s = np.atleast_1d(np.asarray(s, float))
        P = self._points(s)
        T = self._tangents(s)
        U = np.tile([1.0, 0.0, 0.0], (len(s), 1))
        V = np.cross(T, U)
        return P, U, V/np.linalg.norm(V, axis=1)[:, None], T


class NewCurve:
    """A planar curve in x = x0 with given curvature kappa(s'), through point p
    with tangent t at s' = s_anchor."""

    def __init__(self, x0, s_grid, kappa, s_anchor, p_anchor, t_anchor):
        self.s = s_grid
        ds = np.diff(s_grid)
        theta = np.r_[0, np.cumsum(0.5*(kappa[1:] + kappa[:-1])*ds)]
        theta -= np.interp(s_anchor, s_grid, theta)
        a0 = np.arctan2(t_anchor[1], t_anchor[2])           # angle of the tangent in (y, z) from +z
        ang = a0 + theta
        ty, tz = np.sin(ang), np.cos(ang)
        y = np.r_[0, np.cumsum(0.5*(ty[1:] + ty[:-1])*ds)]
        z = np.r_[0, np.cumsum(0.5*(tz[1:] + tz[:-1])*ds)]
        y += p_anchor[1] - np.interp(s_anchor, s_grid, y)
        z += p_anchor[2] - np.interp(s_anchor, s_grid, z)
        self.P = np.column_stack([np.full_like(y, x0), y, z])
        self.T = np.column_stack([np.zeros_like(ty), ty, tz])

    def at(self, s):
        s = np.atleast_1d(np.asarray(s, float))
        P = np.column_stack([np.interp(s, self.s, self.P[:, d]) for d in range(3)])
        T = np.column_stack([np.interp(s, self.s, self.T[:, d]) for d in range(3)])
        T /= np.linalg.norm(T, axis=1)[:, None]
        U = np.tile([1.0, 0.0, 0.0], (len(s), 1))
        V = np.cross(T, U)
        return P, U, V/np.linalg.norm(V, axis=1)[:, None], T


# ---------------------------------------------------------------- monotone C1 interpolation, per point
def pchip_rows(X, Y, x):
    """Evaluate, for every row i, the PCHIP through (X[i], Y) at x[i]. X rows
    increasing, Y increasing. Vectorised Fritsch-Carlson."""
    n, m = X.shape
    h = np.diff(X, axis=1)
    if (h <= 0).any():
        raise ValueError("knots not increasing in some column (%d rows)" % int((h <= 0).any(1).sum()))
    D = np.diff(Y)[None, :]/h
    d = np.empty_like(X)
    w1 = 2*h[:, 1:] + h[:, :-1]
    w2 = h[:, 1:] + 2*h[:, :-1]
    d[:, 1:-1] = (w1 + w2)/(w1/D[:, :-1] + w2/D[:, 1:])
    d[:, 0], d[:, -1] = D[:, 0], D[:, -1]
    j = np.clip((X <= x[:, None]).sum(1) - 1, 0, m - 2)
    r = np.arange(n)
    x0, x1, hj = X[r, j], X[r, j + 1], h[r, j]
    t = (x - x0)/hj
    y0, y1 = Y[j], Y[j + 1]
    d0, d1 = d[r, j], d[r, j + 1]
    h00, h10, h01, h11 = 2*t**3 - 3*t**2 + 1, t**3 - 2*t**2 + t, -2*t**3 + 3*t**2, t**3 - t**2
    out = h00*y0 + h10*hj*d0 + h01*y1 + h11*hj*d1
    below, above = x < X[:, 0], x > X[:, -1]
    out = np.where(below, Y[0] + (x - X[:, 0]), out)
    out = np.where(above, Y[-1] + (x - X[:, -1]), out)
    return out


# ---------------------------------------------------------------- the column
def contact_points(vert_tri, disc_tri, tol=CONTACT_MM):
    """Centroids (and areas) of the vertebra triangles that touch the disc."""
    c = vert_tri.mean(1)
    a = 0.5*np.linalg.norm(np.cross(vert_tri[:, 1] - vert_tri[:, 0], vert_tri[:, 2] - vert_tri[:, 0]), axis=1)
    dc = disc_tri.mean(1)
    d, _ = cKDTree(dc).query(c)
    m = d < tol
    return c[m], a[m]


def free_face_points(disc_tri, sign, frame):
    """Centroids of a disc's triangles facing up (+1) or down (-1) along the cord."""
    c = disc_tri.mean(1)
    n = np.cross(disc_tri[:, 1] - disc_tri[:, 0], disc_tri[:, 2] - disc_tri[:, 0])
    a = 0.5*np.linalg.norm(n, axis=1)
    n /= np.maximum(2*a, 1e-12)[:, None]
    s, _, _ = frame.suv(c)
    _P, _U, _V, T = frame.at(s)
    m = sign*(n*T).sum(1) > 0.8
    return c[m], a[m]


def fit_knot(points, weights, frame):
    """s = a + b*v (+ c*u) over a set of endplate points, in the straightened frame."""
    s, u, v = frame.suv(points)
    A = np.column_stack([np.ones_like(v), v, u])
    w = np.sqrt(weights)
    coef, *_ = np.linalg.lstsq(A*w[:, None], s*w, rcond=None)
    res = s - A @ coef
    return dict(a=float(coef[0]), b=float(coef[1]), c=float(coef[2]), rms=float(np.sqrt((res**2*weights).sum()/weights.sum())),
                n=int(len(s)), v_mean=float(np.average(v, weights=weights)), u_mean=float(np.average(u, weights=weights)))


def build_column(src, frame):
    tri = lambda stem: mk.read_tri(os.path.join(src, PREFIX + stem + ".STL"))
    V = {L: tri(VERTEBRA[L]) for L in LEVELS}
    D = {L: tri(DISC_BELOW[L]) for L in LEVELS}
    D["top"] = tri(TOP_DISC)
    knots, names = [], []
    knots.append(fit_knot(*free_face_points(D["T11"], -1, frame), frame)); names.append("T11-T12 disc, lower surface")
    for i, L in enumerate(LEVELS):
        below = D[L]
        above = D[LEVELS[i + 1]] if i + 1 < len(LEVELS) else D["top"]
        knots.append(fit_knot(*contact_points(V[L], below), frame)); names.append("%s inferior endplate" % L)
        knots.append(fit_knot(*contact_points(V[L], above), frame)); names.append("%s superior endplate" % L)
    knots.append(fit_knot(*free_face_points(D["top"], +1, frame), frame)); names.append("T5-T6 disc, upper surface")
    # Body centre line: where the endplate contacts sit (v), measured on T10 (RADO's middle).
    pts = np.vstack([contact_points(V["T10"], D["T10"])[0], contact_points(V["T10"], D["T9"])[0]])
    _s, u_c, v_c = frame.suv(pts)
    v_body = (float(np.percentile(v_c, 2)), float(np.median(v_c)), float(np.percentile(v_c, 98)))
    return knots, names, v_body


def slab_table(v_c):
    """[(kind, level, height_along_cord, height_at_body_centre, wedge_deg)], inferior to superior."""
    rows = [("disc", "T11-T12", BUSSCHER_2010["T11"][3], BUSSCHER_2010["T11"][3], 0.0)]
    for i, L in enumerate(LEVELS):
        w = WEDGE_DEG[L]
        rows.append(("body", L, BUSSCHER_2010[L][1] + np.radians(w)*abs(v_c), BUSSCHER_2010[L][1], w))
        if i + 1 < len(LEVELS):
            up = LEVELS[i + 1]
            rows.append(("disc", "%s-%s" % (up, L), BUSSCHER_2010[up][3], BUSSCHER_2010[up][3], 0.0))
        else:
            rows.append(("disc", "T5-T6", T5_T6_DISC_MM, T5_T6_DISC_MM, 0.0))
    return rows


class SpineMap:
    def __init__(self, src):
        self.frame = OldFrame(os.path.join(src, "centreline.json"))
        self.knots, self.knot_names, self.v_body = build_column(src, self.frame)
        # the body's middle front to back (the contacts' median sits 4 mm behind it)
        self.v_c = 0.5*(self.v_body[0] + self.v_body[2])
        self.rows = slab_table(self.v_c)
        heights = np.array([r[2] for r in self.rows])
        # new knots: anchored so the T8-T9 disc's middle stays where it was (at v_c)
        old_at_vc = np.array([k["a"] + k["b"]*clamp_smooth(self.v_c, *TILT_V) for k in self.knots])
        new = np.r_[0, np.cumsum(heights)]
        j = [i for i, r in enumerate(self.rows) if r[0] == "disc" and r[1] == "T8-T9"][0]
        shift = 0.5*(old_at_vc[j] + old_at_vc[j + 1]) - 0.5*(new[j] + new[j + 1])
        self.new_knots = new + shift
        self.old_at_vc = old_at_vc
        self.s_anchor = 0.5*(old_at_vc[j] + old_at_vc[j + 1])
        # pad with slope-1 knots so the map leaves the column smoothly
        pad = 12.0
        self.Y = np.r_[self.new_knots[0] - pad, self.new_knots, self.new_knots[-1] + pad]
        # new curvature: w_k spread over body k, smoothed
        lo, hi = self.Y[0] - 150, self.Y[-1] + 150
        s_grid = np.arange(lo, hi, 0.02)
        kappa = np.zeros_like(s_grid)
        for i, r in enumerate(self.rows):
            if r[0] == "body":
                m = (s_grid >= self.new_knots[i]) & (s_grid < self.new_knots[i + 1])
                kappa[m] = np.radians(r[4])/(self.new_knots[i + 1] - self.new_knots[i])
        kappa = gaussian_filter1d(kappa, SMOOTH_KAPPA_MM/0.02)
        # sign: the old curve's kyphosis direction (tangent angle change rostrally)
        s_chk = np.array([20.0, 220.0])
        Tc = self.frame._tangents(s_chk)
        a = np.arctan2(Tc[:, 1], Tc[:, 2])
        sgn = np.sign(a[1] - a[0])
        P0, _U, _V, T0 = self.frame.at(np.array([self.s_anchor]))
        self.curve = NewCurve(self.frame.x0, s_grid, sgn*kappa, self.s_anchor, P0[0], T0[0])
        self.kappa_sign = float(sgn)
        # width ratio along old s: at each body's middle
        centres = [0.5*(old_at_vc[i] + old_at_vc[i + 1]) for i, r in enumerate(self.rows) if r[0] == "body"]
        ratios = [SINGH_2011_WIDTH[r[1]]/SINGH_2011_WIDTH[WIDTH_ANCHOR] for r in self.rows if r[0] == "body"]
        from scipy.interpolate import PchipInterpolator
        self._w = PchipInterpolator(np.array(centres), np.array(ratios), extrapolate=False)
        self.w_range = (min(centres), max(centres))

    def width_ratio(self, s):
        return self._w(np.clip(s, *self.w_range))

    def old_knots(self, u, v):
        tv = clamp_smooth(v, *TILT_V)
        K = np.column_stack([k["a"] + k["b"]*tv for k in self.knots])
        pad = 12.0
        return np.column_stack([K[:, 0] - pad, K, K[:, -1] + pad])

    def __call__(self, xyz, pipe=None):
        s, u, v = self.frame.suv(xyz)
        # 4. width (in old coordinates, before the re-slab)
        h = 1 - smootherstep((v - WALL_V[0])/(WALL_V[1] - WALL_V[0]))
        if pipe == "blood":
            h = h*smootherstep((v - VESSEL_FRONT_V[0])/(VESSEL_FRONT_V[1] - VESSEL_FRONT_V[0]))
        u2 = u + (self.width_ratio(s) - 1)*sat(u)*h
        # 2. re-slab
        s2 = pchip_rows(self.old_knots(u, v), self.Y, s)
        # 3. re-bend
        P, U, V, _T = self.curve.at(s2)
        return P + u2[:, None]*U + v[:, None]*V, s2

    def smooth(self, xyz, ref=None, pipe=None):
        """The column map without the disc/body height alternation, for small soft
        bodies (roots, DRG, vessels, sympathetic chain): the re-slab runs through the
        vertebral body centres only, so it is smooth along the cord. With ref None
        (the default) it is one map for every vertex of every small body, so bodies
        that touch keep touching (a per-body reference, ref = that body's old s, u, v,
        opened gaps of up to 1.4 mm between RADO's arteries and the pieces joining
        them to the aorta, growing with distance from the anchor)."""
        s, u, v = self.frame.suv(xyz)
        uu, vv = (u, v) if ref is None else (np.full_like(u, ref[1]), np.full_like(v, ref[2]))
        h = 1 - smootherstep((vv - WALL_V[0])/(WALL_V[1] - WALL_V[0]))
        if pipe == "blood":
            h = h*smootherstep((vv - VESSEL_FRONT_V[0])/(VESSEL_FRONT_V[1] - VESSEL_FRONT_V[0]))
        u2 = u + (self.width_ratio(s) - 1)*sat(u)*h
        K = self.old_knots(uu, vv)
        body = [i + 1 for i, r in enumerate(self.rows) if r[0] == "body"]           # +1: the pad knot
        old_c = np.column_stack([K[:, 0]] + [0.5*(K[:, i] + K[:, i + 1]) for i in body] + [K[:, -1]])
        new_c = np.r_[self.Y[0], [0.5*(self.Y[i] + self.Y[i + 1]) for i in body], self.Y[-1]]
        s2 = pchip_rows(old_c, new_c, s)
        P, U, V, _T = self.curve.at(s2)
        return P + u2[:, None]*U + v[:, None]*V, s2

    def top_plane(self):
        P, _U, _V, T = self.curve.at(np.array([self.new_knots[-1]]))
        return P[0], T[0]


# ---------------------------------------------------------------- mesh plumbing
def map_adaptive(Vt, T, fmap, tol=MAP_TOL_MM, max_rounds=24):
    """Map a mesh, splitting an edge at its midpoint wherever the mapped
    midpoint strays more than tol from the straight mapped edge (so the
    straight triangles follow the curved map). Splits are keyed by vertex
    pair, so triangles sharing an edge split it the same way and closed
    bodies stay closed. A triangle with any edge to split also splits its
    longest edge: otherwise a long thin triangle gets a new long edge from
    the split point to its far corner every round and never converges.
    Returns (old vertices, mapped vertices, triangles)."""
    V = np.asarray(Vt, float)
    T = np.asarray(T, np.int64)
    W = fmap(V)
    for _ in range(max_rounds):
        E = np.sort(np.stack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], 1).reshape(-1, 2), axis=1)
        key = E[:, 0]*np.int64(len(V)) + E[:, 1]
        ukey, first, inv = np.unique(key, return_index=True, return_inverse=True)
        Eu = E[first]
        inv = inv.ravel().reshape(-1, 3)
        mids = 0.5*(V[Eu[:, 0]] + V[Eu[:, 1]])
        mids_mapped = fmap(mids)
        err = np.linalg.norm(mids_mapped - 0.5*(W[Eu[:, 0]] + W[Eu[:, 1]]), axis=1)
        long = err > tol
        if not long.any():
            break
        # also the longest edge of every triangle that splits
        Lk = np.linalg.norm(V[Eu[:, 0]] - V[Eu[:, 1]], axis=1)
        hit = long[inv].any(1)
        longest = inv[np.arange(len(inv)), np.argmax(Lk[inv], axis=1)]
        long[longest[hit]] = True
        mid = -np.ones(len(Eu), np.int64)
        mid[long] = np.arange(len(V), len(V) + long.sum())
        V = np.vstack([V, mids[long]])
        W = np.vstack([W, mids_mapped[long]])
        m = mid[inv]                       # (nT, 3): midpoint of edge 01, 12, 20 or -1
        a, b, c = T[:, 0], T[:, 1], T[:, 2]
        out = []
        k = (m >= 0).sum(1)
        # no split
        out.append(T[k == 0])
        # one split: rotate so the split edge is 01
        for e, (p, q, r) in enumerate([(0, 1, 2), (1, 2, 0), (2, 0, 1)]):
            sel = (k == 1) & (m[:, e] >= 0)
            if sel.any():
                P, Q, R, M = T[sel, p], T[sel, q], T[sel, r], m[sel, e]
                out += [np.column_stack([P, M, R]), np.column_stack([M, Q, R])]
        # two splits: the unsplit edge decides the pattern
        for e, (p, q, r) in enumerate([(0, 1, 2), (1, 2, 0), (2, 0, 1)]):
            sel = (k == 2) & (m[:, e] < 0)      # edge pq unsplit; qr and rp split
            if sel.any():
                P, Q, R = T[sel, p], T[sel, q], T[sel, r]
                Mqr, Mrp = m[sel, (e + 1) % 3], m[sel, (e + 2) % 3]
                out += [np.column_stack([P, Q, Mqr]), np.column_stack([P, Mqr, Mrp]), np.column_stack([Mrp, Mqr, R])]
        sel = k == 3
        if sel.any():
            A, B, Cc = a[sel], b[sel], c[sel]
            Mab, Mbc, Mca = m[sel, 0], m[sel, 1], m[sel, 2]
            out += [np.column_stack([A, Mab, Mca]), np.column_stack([Mab, B, Mbc]),
                    np.column_stack([Mca, Mbc, Cc]), np.column_stack([Mab, Mbc, Mca])]
        T = np.vstack(out)
    return V, W, T


def boundary_edges(T):
    E = np.sort(np.stack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], 1).reshape(-1, 2), axis=1)
    _u, cnt = np.unique(E, axis=0, return_counts=True)
    return int((cnt == 1).sum()), int((cnt > 2).sum())


def trim_below(V, T, p, n):
    """Keep the part of a closed body below the plane (p, n) (n points up)."""
    import manifold3d as m3
    for tol in (0, 1e-5, 1e-4, 1e-3):
        Vw, Tw = mk.weld(V[T], tol)
        M = mk.manifold(Vw, Tw)
        if M.status() == m3.Error.NoError:
            down = -np.asarray(n, float)
            cut = M.trim_by_plane(down.tolist(), float(down @ p))
            return mk.manifold_tri(cut), tol
    return None, None

_SMAP = _TOP = _OUTDIR = None


def map_body(path):
    """Map one body (in a forked worker; the map is inherited, not rebuilt)."""
    smap, (p_top, n_top), out_dir = _SMAP, _TOP, _OUTDIR
    name = os.path.basename(path)
    stem = name.rsplit(".", 1)[0]
    t0 = time.time()
    tri = mk.read_tri(path)
    V, T = mk.weld(tri, 0)
    b0 = boundary_edges(T)
    pipe = mk.pipe_of(stem)
    small = pipe not in EXACT_PIPES and "__extended_up4" not in stem
    if small:
        _V, V2, T = map_adaptive(V, T, lambda X: smap.smooth(X, None, pipe=pipe)[0])   # one shared smooth map
    else:
        _V, V2, T = map_adaptive(V, T, lambda X: smap(X, pipe=pipe)[0])
    above = ((V2 - p_top) @ n_top) > 0
    entry = dict(file=name, pipe=pipe, map="smooth" if small else "exact", triangles_in=int(len(tri)),
                 triangles_out=int(len(T)), boundary_in=b0)
    if above.all():
        entry["dropped"] = True
        return entry
    # small bodies, vertebrae and discs stay whole past the top plane (the top vertebra keeps its superior articular
    # processes, like the one underneath); the aorta is cut
    keep_whole = small or pipe in ("vertebra", "disc")
    if "aorta" in stem.lower() and "thoracic" in stem.lower():  # 12 mm above it, past its topmost branch
        p_top, above = p_top + AORTA_TOP_MM * n_top, ((V2 - (p_top + AORTA_TOP_MM * n_top)) @ n_top) > 0
    if above.any() and not keep_whole:
        out_tri, tol = trim_below(V2, T, p_top, n_top)
        if out_tri is None or len(out_tri) == 0:
            entry["trim"] = "failed: kept the part below by dropping triangles"
            keep = ~above[T].all(1)
            out_tri = V2[T[keep]]
        else:
            entry["trim"] = "manifold3d, weld %g" % tol
    else:
        out_tri = V2[T]
    _Vo, To = mk.weld(out_tri, 0)
    entry["boundary_out"] = boundary_edges(To)
    entry["seconds"] = round(time.time() - t0, 1)
    mk.write_stl(os.path.join(out_dir, name), out_tri, header=b"src/extend/normal_spine.py")
    return entry


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--src", default=SRC)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--only", nargs="*", help="map only these stems (rehearsal)")
    ap.add_argument("--plan", action="store_true", help="print the column plan and stop")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    t0 = time.time()
    smap = SpineMap(args.src)
    plan = dict(
        rows=[dict(kind=r[0], level=r[1], height_along_cord_mm=round(r[2], 3), height_at_body_centre_mm=r[3],
                   wedge_deg=round(r[4], 3)) for r in smap.rows],
        wedges_deg={k: round(v, 3) for k, v in WEDGE_DEG.items()},
        body_v_mm=smap.v_body, kappa_sign=smap.kappa_sign,
        old_knots=[dict(name=nm, **k) for nm, k in zip(smap.knot_names, smap.knots)],
        old_at_body_centre=smap.old_at_vc.round(3).tolist(), new_knots=smap.new_knots.round(3).tolist())
    if args.plan:
        print(json.dumps(plan, indent=1))
        return
    os.makedirs(args.out, exist_ok=True)
    p_top, n_top = smap.top_plane()
    paths = sorted(glob.glob(os.path.join(args.src, "*.STL")) + glob.glob(os.path.join(args.src, "*.stl")))
    report, dropped, jobs = [], [], []
    for path in paths:
        name = os.path.basename(path)
        stem = name.rsplit(".", 1)[0]
        short = stem.split(" - ", 1)[-1]
        if short.startswith(SKIP_PREFIX) or stem.endswith(DROP_SUFFIX):
            dropped.append(name)
            continue
        # the T5 nerve (its root complex sits at the T5-T6 foramen, cut by the top plane): dropped whole
        if stem.endswith(T5_NERVE_SUFFIX) and any(k in short for k in T5_NERVE_PARTS):
            dropped.append(name)
            continue
        if args.only and not any(o in stem for o in args.only):
            continue
        jobs.append(path)
    global _SMAP, _TOP, _OUTDIR
    _SMAP, _TOP, _OUTDIR = smap, (p_top, n_top), args.out
    # biggest first, so the long ones do not finish last
    jobs.sort(key=os.path.getsize, reverse=True)
    import multiprocessing as mp
    with mp.get_context("fork").Pool(args.workers) as pool:
        for k, entry in enumerate(pool.imap_unordered(map_body, jobs)):
            if entry.get("dropped"):
                dropped.append(entry["file"])
            else:
                report.append(entry)
            if (k + 1) % 50 == 0:
                print("  %d/%d bodies, %.0f s" % (k + 1, len(jobs), time.time() - t0), flush=True)
    report.sort(key=lambda e: e["file"])
    # the new centerline, same format as rado_up4's
    s_lo = smap.new_knots[0] - 20.0
    s_hi = smap.new_knots[-1]
    ss = np.arange(s_lo, s_hi + 1e-9, 0.5)
    P, _U, _V, Tn = smap.curve.at(ss)
    json.dump(dict(frame="RADO STL mm, LPS: +x patient left, +y posterior, +z superior",
                   definition="normal_spine.py: planar curve x = x0 with the textbook wedge curvature; s from 20 mm "
                              "below the T11-T12 disc's lower surface to the T5-T6 disc's upper surface",
                   x0_mm=smap.frame.x0, ds_mm=0.5, s_mm=(ss - s_lo).round(4).tolist(),
                   points_mm=P.round(5).tolist(), tangents=Tn.round(7).tolist()),
              open(os.path.join(args.out, "centreline.json"), "w"))
    json.dump(dict(tool="src/extend/normal_spine.py", created=time.strftime("%Y-%m-%d %H:%M"), source=args.src,
                   naming="paper (Khadka 2020): RADO's vertebrae are T9-T11", levels="T6-T11 (+ T5-T6 and T11-T12 discs)",
                   spec=dict(kyphosis_T2_T12_deg=KYPHOSIS_T2_T12_DEG, busscher_2010=BUSSCHER_2010,
                             t5_t6_disc_mm=T5_T6_DISC_MM, singh_2011_width=SINGH_2011_WIDTH, width_anchor=WIDTH_ANCHOR),
                   plan=plan, top_plane=dict(point=p_top.tolist(), normal=n_top.tolist()),
                   bodies=report, dropped=dropped, elapsed_s=round(time.time() - t0, 1)),
              open(os.path.join(args.out, "manifest.json"), "w"), indent=1)
    print("wrote %d bodies, dropped %d, %.0f s -> %s" % (len(report), len(dropped), time.time() - t0, args.out))


if __name__ == "__main__":
    main()
