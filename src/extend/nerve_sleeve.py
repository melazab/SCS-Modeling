"""Each spinal nerve's dural root sleeve, built from Cramer, and the re-routed ventral root it holds.

Cramer & Darby, Clinical Anatomy of the Spine, Spinal Cord, and ANS, 3rd ed. (printed pages):
  p. 77   "the dura and arachnoid also extend laterally and invest the nerve roots in a manner similar to a coat
          sleeve, as the roots travel distally toward the IVF to form their spinal nerve"
  p. 151  "the dorsal and ventral roots and dorsal root ganglion are surrounded by a dural root sleeve"
  p. 269  the sleeve "surrounds the neural elements and their accompanying radicular arteries and veins until they
          leave the confines of the IVF"; "the dorsal and ventral roots combine to form the spinal nerve while
          within the distal aspect of the funnel-shaped dural root sleeve"; the largest lumbar sleeve proximal to
          the ganglion is L5, 5.6 mm across, the smallest L1, 3.5 mm (Torun et al.). No thoracic value is given;
          thoracic roots are thinner, so SLEEVE_D_MM is L1's 3.5 mm.
  p. 51   "The arachnoid blends with the perineurium proximal to the dorsal root ganglion and at an equivalent
          region of the ventral root (Hewitt, 1970)": the sleeve's CSF ends just before the ganglion. "The dural
          root sleeve becomes continuous with the epineurium of the spinal nerve at the lateral border of the IVF."

Per nerve (12: T6-T11, left and right):
  ventral root  RADO's runs 3.1-7.9 mm (axis to axis) from the dorsal root between the sac and the ganglion, so no
                3.5 mm sleeve holds both. It is re-routed beside
                the dorsal root (surfaces ROOT_GAP_MM apart) on the side RADO put it, out around the ganglion
                (DRG_GAP_MM clear of it), and into the spinal nerve MERGE_PAST_DRG_MM past the ganglion; RADO's
                radius. RADO's dorsal root, ganglion and spinal nerve are not moved.
  sleeve        one dural sheath: a funnel SLEEVE_D_MM across around both roots from inside the sac to the
                ganglion; the ganglion and the ventral root beside it wrapped by WALL_MM; the spinal nerve wrapped
                by WALL_MM to its end (the epineurium), cut flat and open at the nerve's own end face, as RADO's
                right covers end. WALL_MM is RADO's right cover wall (0.84 to 1.07 mm about a 0.60 mm core).
  CSF           the funnel's lumen (inside the wall), from inside the sac to CSF_END_MM before the ganglion.
Both are one smooth surface each, contoured (marching cubes, H_MM grid aligned with the nerve) from exact
distance functions: tubes about the roots' own centrelines and the ganglion's fitted ellipsoid (RADO's ganglia
are ellipsoids to 1.3% median, 6.3% max; scaled by DRG_SCALE to contain it), blended by SMOOTH_MM. The partition
cuts roots and ganglion out of the CSF, and roots, ganglion and CSF out of the sheath (by tissue priority).
"""
import json
import os
import sys

import manifold3d as m3
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
DORSAL_CORE = "AprilDorsalRootsInside"
VENTRAL_CORE = "AprilDorsolBranchInside"
DRG_KEY = "football_in_mid"
R_DORSAL, R_VENTRAL = 0.58, 0.46          # RADO's root cores (as build_roots.ROOT_R)
ROOT_GAP_MM = 0.15
DRG_GAP_MM = 0.15
SLEEVE_D_MM = 3.5
WALL_MM = 0.23
CSF_END_MM = 0.5
MERGE_PAST_DRG_MM = 3.0                   # RADO joins its two roots 3-7 mm past the ganglion
DRG_SCALE = 1.065
SMOOTH_MM = 0.5
H_MM = 0.07


# ---------------------------------------------------------------------------------------------- geometry helpers
def tube_centre(M, frame, r, step=0.25, sigma=2.0):
    """Centreline of a constant-radius tube, ordered from the cord outward, and each point's |u|: its side
    faces' centroids moved inward by r, area-weighted per |u| bin (a nerve runs outward monotonically), smoothed.
    Two passes: the second drops the end caps (normals along the local axis)."""
    tri = mk.manifold_tri(M.refine_to_length(0.25))
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    a = 0.5 * np.linalg.norm(n, axis=1)
    ok = a > 1e-10
    tri, n, a = tri[ok], n[ok] / (2 * a[ok, None]), a[ok]
    c = tri.mean(1)
    q = c - r * n
    p, t, eu, ev = frame.at(frame.s_of(q))
    u = np.abs(((q - p) * eu).sum(1))
    side = np.ones(len(q), bool)
    for _ in range(2):
        edges = np.arange(u[side].min(), u[side].max() + step, step)
        pts, us = [], []
        for lo_, hi_ in zip(edges[:-1], edges[1:]):
            m = side & (u >= lo_) & (u < hi_)
            if a[m].sum() > 0:
                pts.append((q[m] * a[m, None]).sum(0) / a[m].sum())
                us.append(0.5 * (lo_ + hi_))
        P = gaussian_filter1d(np.array(pts), sigma, axis=0, mode="nearest")
        T = np.gradient(P, axis=0)
        T /= np.linalg.norm(T, axis=1, keepdims=True)
        k = cKDTree(P).query(c)[1]
        side = np.abs((n * T[k]).sum(1)) < 0.7
    return P, np.array(us)


def resample(P, step=0.05):
    """A polyline resampled at `step` along its length."""
    L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    s = np.arange(0, L[-1], step)
    return np.stack([np.interp(s, L, P[:, i]) for i in range(3)], 1)


class Ellipsoid:
    def __init__(self, X, scale=DRG_SCALE):
        self.c = X.mean(0)
        self.R = np.linalg.svd(X - self.c, full_matrices=False)[2]     # rows: principal axes
        Y = (X - self.c) @ self.R.T
        self.r = np.abs(Y).max(0) * scale

    def local(self, X):
        return (X - self.c) @ self.R.T

    def sdf(self, X):
        """Signed distance (approximate away from the surface, exact on it): Quilez's ellipsoid bound."""
        Y = self.local(X)
        k0 = np.linalg.norm(Y / self.r, axis=1)
        k1 = np.linalg.norm(Y / self.r ** 2, axis=1)
        return k0 * (k0 - 1.0) / np.maximum(k1, 1e-12)

    def exit_along(self, P, w):
        """Distance from P along unit w to where the ray leaves the ellipsoid (0 if it misses)."""
        o, d = self.local(P[None])[0] / self.r, (w @ self.R.T) / self.r
        A, B, C = d @ d, 2 * o @ d, o @ o - 1.0
        disc = B * B - 4 * A * C
        if disc <= 0:
            return 0.0
        t1 = (-B + np.sqrt(disc)) / (2 * A)
        return float(max(t1, 0.0))


def smin(a, b, k):
    h = np.clip(0.5 + 0.5 * (b - a) / k, 0.0, 1.0)
    return b * (1 - h) + a * h - k * h * (1 - h)


def smax(a, b, k):
    return -smin(-a, -b, k)


def smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


# -------------------------------------------------------------------------------------------------- the nerves
def nerves(set_dir, frame, labels=None):
    """Pairs of RADO's dorsal core, ventral core and ganglion per nerve (side and level by position)."""
    import glob
    files = sorted(glob.glob(os.path.join(set_dir, PREFIX + "*.STL")))
    def info(f):
        X = mk.read_tri(f).reshape(-1, 3)
        s = frame.s_of(X); p, t, eu, ev = frame.at(s); u = ((X - p) * eu).sum(1)
        return np.sign(np.median(u)), float(np.median(s[np.abs(u) > 10])) if (np.abs(u) > 10).any() else float(np.median(s))
    drgs = [(f, *info(f)) for f in files if DRG_KEY in f]
    dors = [(f, *info(f)) for f in files if (" " + DORSAL_CORE) in f]
    vens = [(f, *info(f)) for f in files if (" " + VENTRAL_CORE) in f]
    out = []
    for fg, side, sg in drgs:
        fd = min((x for x in dors if x[1] == side), key=lambda x: abs(x[2] - sg))[0]
        fv = min((x for x in vens if x[1] == side), key=lambda x: abs(x[2] - sg))[0]
        out.append(dict(drg=fg, dorsal=fd, ventral=fv, side="left" if side > 0 else "right", s=sg))
    return sorted(out, key=lambda d: (d["side"], -d["s"]))


def ventral_path(D, uD, drg, V0, uV0):
    """The re-routed ventral root's axis: beside the dorsal root on RADO's side, around the ganglion, into the nerve."""
    tD = np.gradient(D, axis=0)
    tD /= np.linalg.norm(tD, axis=1, keepdims=True)
    gl = drg.local(D)
    inside = np.linalg.norm(gl / drg.r, axis=1) < 1.0
    u_lo, u_hi = uD[inside].min(), uD[inside].max()               # the ganglion along the dorsal root
    m = (uV0 >= uD[0]) & (uV0 <= u_lo)
    Dm = np.stack([np.interp(uV0[m], uD, D[:, i]) for i in range(3)], 1)
    side = V0[m] - Dm
    w0 = side.mean(0)
    w = w0[None] - (tD @ w0)[:, None] * tD
    w /= np.linalg.norm(w, axis=1, keepdims=True)
    g_side = R_DORSAL + R_VENTRAL + ROOT_GAP_MM
    req = np.array([drg.exit_along(D[i], w[i]) for i in range(len(D))])
    req = np.where(req > 0, req + R_VENTRAL + DRG_GAP_MM, 0.0)
    u_merge = u_hi + MERGE_PAST_DRG_MM
    fade = 1.0 - smoothstep((uD - u_hi) / (u_merge - u_hi))
    g = smax(req, g_side * fade, 0.5)
    g = np.maximum(gaussian_filter1d(g, 3.0, mode="nearest"), req)  # C1, and never closer than required
    keep = (uD >= max(uD[0], uV0[0])) & (uD <= u_merge + 0.2)
    V = D + g[:, None] * w
    return V[keep], uD[keep], dict(u_drg=(float(u_lo), float(u_hi)), u_merge=float(u_merge), side_gap=float(g_side),
                                   bypass=float(g.max()), w=w0 / np.linalg.norm(w0))


def end_plane(core_M, D):
    """Point and outward normal of the dorsal core's lateral end face (its cap triangles), else the centreline end."""
    tri = mk.manifold_tri(core_M)
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]); a = 0.5 * np.linalg.norm(n, axis=1)
    ok = a > 1e-12
    tri, n, a = tri[ok], n[ok] / (2 * a[ok, None]), a[ok]
    t_end = D[-1] - D[-6]
    t_end /= np.linalg.norm(t_end)
    c = tri.mean(1)
    cap = (n @ t_end > 0.95) & (np.abs((c - D[-1]) @ t_end) < 1.5)
    if a[cap].sum() < 0.3:
        return D[-1], t_end
    p = (c[cap] * a[cap, None]).sum(0) / a[cap].sum()
    m = (n[cap] * a[cap, None]).sum(0)
    return p, m / np.linalg.norm(m)


def contour(F, origin, axes, h):
    """Marching cubes of field F (on origin + i h e1 + j h e2 + k h e3) at 0, as a manifold in world coordinates."""
    F = np.pad(F, 1, constant_values=float(F.max()) + 1.0)
    verts, faces, _, _ = marching_cubes(F, 0.0, spacing=(h, h, h), method="lewiner")
    verts -= h
    P = origin + verts @ axes
    det = np.linalg.det(axes)
    T = faces if det < 0 else faces[:, ::-1]
    M = mk.manifold(P, T)
    if M.status() != m3.Error.NoError:
        M = mk.manifold(*mk.weld(P[T], 1e-6))
    if M.volume() < 0:
        M = mk.manifold(P, T[:, ::-1])
    return M


def sleeve(D, uD, V, drg, u_start, core_end, h=H_MM, simplify=0.005):
    """(sheath, csf) manifolds of one nerve. D: the dorsal axis (cord outward) at |u| uD; V: the ventral axis;
    u_start: |u| where the funnel starts (inside the sac); core_end: (point, normal) of the nerve's end face."""
    Dd = resample(D[uD >= u_start])
    Vd = resample(V)
    gl = drg.local(Dd)
    ud = np.interp(np.r_[0, np.cumsum(np.linalg.norm(np.diff(Dd, axis=0), axis=1))],
                   np.r_[0, np.cumsum(np.linalg.norm(np.diff(D[uD >= u_start], axis=0), axis=1))], uD[uD >= u_start])
    inside = np.linalg.norm(gl / drg.r, axis=1) < 1.0
    u_lo = ud[inside].min()
    # funnel axis: between the two roots so the CSF margin is the same on both sides
    kV = cKDTree(Vd).query(Dd)[1]
    side = Vd[kV] - Dd
    gap = np.linalg.norm(side, axis=1, keepdims=True)
    delta = 0.5 * (gap + R_VENTRAL - R_DORSAL)
    A = Dd + side / np.maximum(gap, 1e-9) * delta
    fun = ud <= u_lo
    A_out = A[fun]
    R_out = 0.5 * SLEEVE_D_MM
    R_in = R_out - WALL_MM
    A_csf = A[ud <= u_lo - CSF_END_MM - R_in]                       # the lumen's dome ends CSF_END_MM before the ganglion
    nerve_ax = Dd[ud >= u_lo - 1.0]
    vent_ax = Vd[cKDTree(Dd).query(Vd)[1] >= np.searchsorted(ud, u_lo - 1.0)]
    # a grid aligned with the nerve
    keyp = np.vstack([Dd, Vd, drg.c + (np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0], [0, -1, 0], [0, 0, -1]]) * drg.r) @ drg.R])
    c0 = keyp.mean(0)
    axes = np.linalg.svd(keyp - c0, full_matrices=False)[2]
    Y = (keyp - c0) @ axes.T
    margin = R_out + SMOOTH_MM + 4 * h
    lo, hi = Y.min(0) - margin, Y.max(0) + margin
    shape = np.ceil((hi - lo) / h).astype(int) + 1
    gi = [np.arange(n_) * h + lo[i] for i, n_ in enumerate(shape)]
    G = np.stack(np.meshgrid(*gi, indexing="ij"), -1).reshape(-1, 3)
    X = c0 + G @ axes
    origin = c0 + lo @ axes
    def tube(ax, r):
        return cKDTree(ax).query(X, workers=-1)[0] - r
    f = tube(A_out, R_out)
    f = smin(f, drg.sdf(X) - WALL_MM, SMOOTH_MM)
    f = smin(f, tube(vent_ax, R_VENTRAL + WALL_MM), SMOOTH_MM)
    f = smin(f, tube(nerve_ax, R_DORSAL + WALL_MM), SMOOTH_MM)
    pe, ne = core_end
    f = np.maximum(f, (X - pe) @ ne)                               # flush, open at the nerve's own end face
    sheath = contour(f.reshape(shape), origin, axes, h)
    g = tube(A_csf, R_in)
    csf = contour(g.reshape(shape), origin, axes, h)
    if simplify:
        sheath, csf = sheath.simplify(simplify), csf.simplify(simplify)
    return sheath, csf, dict(u_drg_lo=float(u_lo), grid=[int(x) for x in shape], csf_len_mm=float(len(A_csf) * 0.05))
