"""Build the cord and canal of the normal T6-T11 set from the anatomy spec.

    src/extend/.venv/bin/python src/extend/build_canal.py [--set DIR] [--out DIR] [--ds 1.0] [--workers 12]
        [--s-range S0 S1]          # rehearsal on a short stretch

Sections come from cord_section.py at every --ds mm along the set's cord
centreline (normal_spine.py's centreline.json). Each interface -- gray matter,
cord surface, dural sac (CSF outer), dura outer, epidural outer -- is swept
into a closed tube that runs 1 mm past both end planes. The tissues are
differences of those solids (white = cord - gray, CSF = sac - cord, dura =
dura outer - sac, epidural = (epidural outer + RADO's canal) - dura outer),
trimmed at the end planes. Neighbouring tissues therefore share the same
triangles along their walls, cut by the same planes at the ends.

The two vessel layers that RADO sweeps through the canal (blood in the
epidural fat, blood next to the white matter) are re-placed in the new layers:
each vessel keeps its cross-section and its angle about the cord; an epidural
vessel keeps its depth fraction across the epidural layer, a vessel on the cord
keeps its gap to the cord surface.

Writes STLs named like the set's own canal bodies (so the tissue map classifies
them) plus build_canal.json with the per-level numbers.
"""
import argparse
import glob
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import manifold3d as m3
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import cord_section as cs  # noqa: E402
from extend_rado import slice_loops  # noqa: E402

PREFIX = "T8-10 - "
NAMES = {"gray": "neuro_GreyMater-1__extended_up4", "white": "neuro_whitemater-1__extended_up4",
         "csf": "neuro_CSF-1__extended_up4", "dura": "neuro_Meninges-1__extended_up4",
         "epidural": "neuro_EpiduralSpace-1__extended_up4"}
VESSELS = {"blood_in_fat": "neuro_blood_in_fat-1__extended_up4", "blood_next_to_WM": "neuro_blood_next_to_WM-1__extended_up4"}
DISC_BELOW = {"T11": "T_disk_12_Lx-1", "T10": "T_disk_11_12x-1", "T9": "T_disk_10_11x-1", "T8": "T_disk_9_10x-1",
              "T7": "T_disk_8_9x-1__up1", "T6": "T_disk_7_8x-1__up2", "T5": "T_disk_6_7x-1__up3"}
EXTEND_MM = 1.0
END_INSET_MM = 0.0                # the canal ends flush with the bone (an inset left 0.05 mm bone/disc crescents in the canal)
STRIP_R_IN_MM, STRIP_R_OUT_MM, STRIP_DEPTH_MM = 0.12, 0.40, 0.7   # dorsal horn tip funnel (gray band at the pia ~0.72 mm wide)


# ------------------------------------------------------------------ geometry helpers
def ear_clip(P):
    """Triangulate a simple counter-clockwise polygon (n x 2). O(n^2), robust to
    nearly collinear points: a vertex blocks an ear only if it lies strictly
    inside it, and a collinear vertex is clipped as a (zero-area) ear."""
    P = np.asarray(P, float)
    scale = max(np.ptp(P[:, 0]), np.ptp(P[:, 1]), 1e-9)
    eps = 1e-12 * scale * scale
    idx = list(range(len(P)))
    tris = []

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    while len(idx) > 3:
        n = len(idx)
        Q = P[idx]
        clipped = False
        # collinear vertices first: clip them as zero-area ears
        for k in range(n):
            a, b, c = Q[k - 1], Q[k], Q[(k + 1) % n]
            if abs(cross(a, b, c)) <= eps and (b - a) @ (c - b) >= 0:
                tris.append((idx[k - 1], idx[k], idx[(k + 1) % n]))
                idx.pop(k)
                clipped = True
                break
        if clipped:
            continue
        for k in range(n):
            a, b, c = Q[k - 1], Q[k], Q[(k + 1) % n]
            if cross(a, b, c) <= eps:
                continue
            others = np.delete(Q, [(k - 1) % n, k, (k + 1) % n], axis=0)
            if len(others):
                c1 = (b[0] - a[0]) * (others[:, 1] - a[1]) - (b[1] - a[1]) * (others[:, 0] - a[0])
                c2 = (c[0] - b[0]) * (others[:, 1] - b[1]) - (c[1] - b[1]) * (others[:, 0] - b[0])
                c3 = (a[0] - c[0]) * (others[:, 1] - c[1]) - (a[1] - c[1]) * (others[:, 0] - c[0])
                if np.any((c1 > eps) & (c2 > eps) & (c3 > eps)):
                    continue
            tris.append((idx[k - 1], idx[k], idx[(k + 1) % n]))
            idx.pop(k)
            clipped = True
            break
        if not clipped:
            raise RuntimeError("ear clipping stalled (polygon not simple?) with %d vertices left" % len(idx))
    tris.append(tuple(idx))
    return np.array(tris)


def tube(rings):
    """Closed, outward-oriented triangle mesh from rings (m x n x 3): ring points
    counter-clockwise about +t, rings ordered along +t; planar-ish end caps."""
    m, n, _ = rings.shape
    V = rings.reshape(-1, 3)
    F = []
    for j in range(m - 1):
        a = j * n + np.arange(n)
        b = j * n + (np.arange(n) + 1) % n
        c = (j + 1) * n + (np.arange(n) + 1) % n
        d = (j + 1) * n + np.arange(n)
        F.append(np.c_[a, b, c])
        F.append(np.c_[a, c, d])
    F = np.vstack(F)
    return V, F


def cap(V, F, ring2d_first, ring2d_last, n, m):
    tri = ear_clip(ring2d_first)
    bottom = tri[:, ::-1]                              # facing -t
    top = ear_clip(ring2d_last) + (m - 1) * n          # facing +t
    return np.vstack([F, bottom, top])


def manifold(V, F):
    M = m3.Manifold(m3.Mesh(vert_properties=np.asarray(V, np.float32), tri_verts=np.asarray(F, np.uint32)))
    if M.status() != m3.Error.NoError or M.is_empty():
        raise RuntimeError("bad manifold: %s" % M.status())
    return M


# ------------------------------------------------------------------ the set's frame and levels
class Frame:
    def __init__(self, cl):
        s = np.array(cl["s_mm"]); P = np.array(cl["points_mm"])
        self.s0, self.s1 = s[0], s[-1]
        self.sp = CubicSpline(s, P, extrapolate=True)

    def at(self, s):
        p = self.sp(s); t = self.sp(s, 1)
        t = t / np.linalg.norm(t, axis=-1, keepdims=True)
        eu = np.broadcast_to(np.array([1.0, 0, 0]), t.shape).copy()
        eu -= (eu * t).sum(-1, keepdims=True) * t
        eu /= np.linalg.norm(eu, axis=-1, keepdims=True)
        ev = np.cross(t, eu)
        return p, t, eu, ev

    def s_of(self, X, iters=8):
        """Foot of the perpendicular from points X onto the centreline."""
        from scipy.spatial import cKDTree
        s = np.linspace(self.s0 - 25, self.s1 + 25, 4000)
        sx = s[cKDTree(self.sp(s)).query(np.asarray(X, float))[1]]
        for _ in range(iters):
            p, t, _, _ = self.at(sx)
            sx = sx + ((X - p) * t).sum(-1)
        return sx


def disc_plane_s(frame, tri):
    """s where the disc's mid-plane crosses the centreline."""
    X = tri.reshape(-1, 3)
    c = X.mean(0)
    n = np.linalg.svd(X - c, full_matrices=False)[2][2]
    s = np.linspace(frame.s0 - 30, frame.s1 + 30, 4000)
    f = (frame.sp(s) - c) @ n
    k = np.nonzero(np.sign(f[:-1]) != np.sign(f[1:]))[0]
    if not len(k):
        return float(frame.s_of(c[None])[0])
    k = k[np.argmin(np.abs(s[k] - frame.s_of(c[None])[0]))]
    return float(s[k] - f[k] * (s[k + 1] - s[k]) / (f[k + 1] - f[k]))


def vertebral_position(set_dir, frame):
    """x(s), the caudally growing vertebral position of cord_section.Rulers:
    the disc below vertebra n sits at x = index(n) + 1. Linear between discs,
    extrapolated with the end spans."""
    names = ["T11", "T10", "T9", "T8", "T7", "T6", "T5"]
    s_disc = {}
    for nm in names:
        f = os.path.join(set_dir, PREFIX + DISC_BELOW[nm] + ".STL")
        if os.path.exists(f):
            s_disc[nm] = disc_plane_s(frame, mk.read_tri(f))
    ss = np.array([s_disc[n] for n in names if n in s_disc])
    xs = np.array([cs.VERT_ORDER.index(n) + 1.0 for n in names if n in s_disc])
    o = np.argsort(ss)
    ss, xs = ss[o], xs[o]

    def x_of(s):
        s = np.asarray(s, float)
        x = np.interp(s, ss, xs)
        x = np.where(s < ss[0], xs[0] + (s - ss[0]) * (xs[1] - xs[0]) / (ss[1] - ss[0]), x)
        x = np.where(s > ss[-1], xs[-1] + (s - ss[-1]) * (xs[-1] - xs[-2]) / (ss[-1] - ss[-2]), x)
        return x
    return x_of, s_disc


END_BEYOND_BONE_MM = 2.0


def bone_end_planes(set_dir, bone_dir, frame):
    """The model's two end planes: square to the cord, END_BEYOND_BONE_MM beyond the lowest and the highest point of
    any vertebra or disc, so every vertebra and disc stays whole and only the canal (and other bodies running along
    the column) is cut."""
    files = sorted(glob.glob(os.path.join(bone_dir, PREFIX + "V1-*.STL"))) + sorted(glob.glob(os.path.join(set_dir, PREFIX + "T_disk*.STL")))
    smin, smax = np.inf, -np.inf
    for f in files:
        sx = frame.s_of(mk.read_tri(f).reshape(-1, 3))
        smin, smax = min(smin, sx.min()), max(smax, sx.max())
    lo, hi = smin - END_BEYOND_BONE_MM, smax + END_BEYOND_BONE_MM
    pl, tl, _, _ = frame.at(np.array([lo, hi]))
    return dict(top=(pl[1], tl[1]), bottom=(pl[0], -tl[0])), (float(smin), float(smax))


def end_planes(set_dir, frame, manifest):
    tp = manifest["top_plane"]
    top_n = np.array(tp["normal"]); top_p = np.array(tp["point"])
    tri = mk.read_tri(os.path.join(set_dir, PREFIX + NAMES["csf"] + ".STL"))
    X = tri.reshape(-1, 3)
    sx = frame.s_of(X)
    low = X[sx < sx.min() + 0.3]
    c = low.mean(0)
    n = np.linalg.svd(low - c, full_matrices=False)[2][2]
    p, t, _, _ = frame.at(np.array([sx.min()]))
    if n @ t[0] > 0:
        n = -n                                         # outward = down the cord
    return dict(top=(top_p - END_INSET_MM * top_n, top_n), bottom=(c + END_INSET_MM * (-n), n))


def ray_r(C, th):
    """Farthest crossing of the ray from (0, 0) at angle th with closed contour C."""
    d = np.array([np.cos(th), np.sin(th)])
    A, B = C, np.roll(C, -1, axis=0)
    E = B - A
    den = E[:, 0] * d[1] - E[:, 1] * d[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (A[:, 0] * d[1] - A[:, 1] * d[0]) / -den
        r = (A[:, 0] * E[:, 1] - A[:, 1] * E[:, 0]) / -den
    ok = (t >= 0) & (t <= 1) & (r > 0) & np.isfinite(r)
    return float(r[ok].max()) if ok.any() else np.nan


def reference_vessels(set_dir, frame, s_ref):
    """RADO's canal vessel loops and its canal layers at s_ref, in (u, v)."""
    p, t, eu, ev = [a[0] for a in frame.at(np.array([s_ref]))]

    def cut(stem):
        tri = mk.read_tri(os.path.join(set_dir, PREFIX + stem + ".STL"))
        V, T = mk.weld(tri, 0)
        return [np.c_[(L - p) @ eu, (L - p) @ ev] for L in slice_loops(V, T, p, t) if len(L) > 4]

    outer = lambda loops: max(loops, key=lambda l: np.ptp(l[:, 0]) * np.ptp(l[:, 1]))  # noqa: E731
    layers = {k: outer(cut(NAMES[k])) for k in ("white", "csf", "dura", "epidural")}
    vessels = {k: cut(stem) for k, stem in VESSELS.items()}
    return layers, vessels


def replace_vessel(loop, old, new):
    """Move a vessel loop (u, v) into the new layers: same angle about the cord;
    epidural vessels keep their depth fraction across the epidural layer,
    vessels inside the sac keep their gap to the cord surface."""
    q = loop.mean(0)
    th, r = np.arctan2(q[1], q[0]), np.hypot(*q)
    R = {k: ray_r(C, th) for k, C in old.items()}
    N = {k: ray_r(C, th) for k, C in new.items()}
    if R["dura"] <= r:
        f = (r - R["dura"]) / max(R["epidural"] - R["dura"], 1e-6)
        r2 = N["dura"] + f * (N["epidural"] - N["dura"])
    else:
        r2 = N["white"] + (r - R["white"])
    return loop + (r2 - r) * np.array([np.cos(th), np.sin(th)])


# ------------------------------------------------------------------ sections (parallel)
_G = {}


def _init():
    spec = cs.load_spec()
    _G.update(spec=spec, R=cs.rulers(spec), H=cs.histology(spec),
              T=cs.textbook(spec) if spec["cord"]["shape"].get("source") == "textbook" else None)


def _section(args):
    s, x, vw, bp = args
    spec, R, H = _G["spec"], _G["R"], _G["H"]
    c, k = cs.section(spec, R, H, x, ventral_wall=vw, bone_polar=None if bp is None else (POLAR_TH, bp), tpl=_G["T"])
    return s, x, c, k


POLAR_TH = np.radians(np.arange(-180.0, 180.0, 2.0) + 1.0)


def bone_rays(set_dir, bone_dir, frame, ss, r_max=16.0, front_only=True, files=None):
    """Per section and per 2-degree direction about the cord axis: the distance to the nearest bone or disc (or to
    `files` when given), from the triangles the section plane cuts (inf where none within r_max). Raw: no smoothing."""
    if files is None:
        files = sorted(glob.glob(os.path.join(set_dir, PREFIX + "T_disk*.STL"))) + sorted(glob.glob(os.path.join(bone_dir, PREFIX + "V1-*.STL")))
    tris = []
    for f in files:
        T = mk.read_tri(f)
        st = frame.s_of(T.reshape(-1, 3)).reshape(-1, 3)
        tris.append((T, st.min(1), st.max(1)))
    p, t, eu, ev = frame.at(np.asarray(ss))
    P = np.full((len(ss), len(POLAR_TH)), np.inf)
    for i in range(len(ss)):
        for T, smin, smax in tris:
            m = (smin <= ss[i] + 0.3) & (smax >= ss[i] - 0.3)
            if not m.any():
                continue
            W = T[m] - p[i]
            d = W @ t[i]
            cross = (d.min(1) < 0) & (d.max(1) > 0)
            if not cross.any():
                continue
            Wc, dc_ = W[cross], d[cross]
            pts = []
            for a_, b_ in ((0, 1), (1, 2), (2, 0)):
                cut = (dc_[:, a_] < 0) != (dc_[:, b_] < 0)
                f_ = dc_[:, a_] / np.where(cut, dc_[:, a_] - dc_[:, b_], 1.0)
                X = Wc[:, a_] + f_[:, None] * (Wc[:, b_] - Wc[:, a_])
                pts.append(np.where(cut[:, None], X, np.nan))
            Pt = np.stack(pts, 1)
            ok = ~np.isnan(Pt[..., 0])
            two = ok.sum(1) == 2
            Pt, ok = Pt[two], ok[two]
            idx = np.argsort(~ok, axis=1, kind="stable")[:, :2]
            A = np.take_along_axis(Pt, idx[:, :1, None], 1)[:, 0]
            B_ = np.take_along_axis(Pt, idx[:, 1:2, None], 1)[:, 0]
            f = np.linspace(0.0, 1.0, 32)
            Q = (A[:, None, :] + f[None, :, None] * (B_ - A)[:, None, :]).reshape(-1, 3)
            u, v = Q @ eu[i], Q @ ev[i]
            r, th = np.hypot(u, v), np.arctan2(v, u)
            keep = (r < r_max) & ((v < 0) if front_only else np.ones_like(r, bool))
            if keep.any():
                kb = np.clip(((th[keep] + np.pi) / np.radians(2.0)).astype(int), 0, len(POLAR_TH) - 1)
                np.minimum.at(P[i], kb, r[keep])
    return P


def bone_polar(set_dir, bone_dir, frame, ss):
    """Per section: the distance from the cord axis to the nearest bone or disc in each 2-degree direction (front
    half only; NaN elsewhere), from the triangles the section plane cuts (RADO's discs are long thin triangles: a
    vertex estimate left 2-degree bins empty at the disc corners). Smoothed only downward (never farther)."""
    from scipy.ndimage import gaussian_filter, minimum_filter1d
    P = bone_rays(set_dir, bone_dir, frame, ss, r_max=16.0, front_only=True)
    P[~np.isfinite(P)] = 16.0
    P = minimum_filter1d(P, 5, axis=0)                          # conservative along the cord ...
    P = np.minimum(P, gaussian_filter(P, sigma=(2.0, 1.0), mode=("nearest", "wrap")))   # ... smoothed, never farther
    P[:, POLAR_TH > 0] = np.nan                                 # front half only
    return P


def ventral_wall(set_dir, bone_dir, frame, ss):
    """v of the bony front wall of the canal (backs of bodies and discs) on the cord's midline, per s:
    the nearest bone in front of the cord within 1.5 mm of the midline, smoothed along s."""
    from scipy.ndimage import gaussian_filter1d
    files = sorted(glob.glob(os.path.join(set_dir, PREFIX + "T_disk*.STL"))) + sorted(glob.glob(os.path.join(bone_dir, PREFIX + "V1-*.STL")))
    P = []
    for f in files:
        V, _ = mk.weld(mk.read_tri(f), 0)
        s_ = frame.s_of(V)
        p, t, eu, ev = frame.at(s_)
        u, v = ((V - p) * eu).sum(1), ((V - p) * ev).sum(1)
        m = (np.abs(u) < 1.5) & (v < -2) & (v > -15)
        P.append(np.c_[s_[m], v[m]])
    P = np.vstack(P)
    w = np.full(len(ss), np.nan)
    for i, s0 in enumerate(ss):
        m = np.abs(P[:, 0] - s0) < 1.5
        if m.any():
            w[i] = P[m, 1].max()
    ok = ~np.isnan(w)
    w = np.interp(ss, ss[ok], w[ok])
    return gaussian_filter1d(w, 2.0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(mk.C.OUT, "geometry", "normal_t6_t11"))
    ap.add_argument("--out", default=os.path.join(mk.C.OUT, "geometry", "normal_t6_t11_canal"))
    ap.add_argument("--bone", default=os.path.join(mk.C.OUT, "geometry", "normal_t6_t11_bone"), help="fill_channels.py vertebrae")
    ap.add_argument("--ds", type=float, default=0.5)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--s-range", type=float, nargs=2, default=None)
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    cl = json.load(open(os.path.join(a.set, "centreline.json")))
    manifest = json.load(open(os.path.join(a.set, "manifest.json")))
    frame = Frame(cl)
    xfun, s_disc = vertebral_position(a.set, frame)
    planes, bone_s = bone_end_planes(a.set, a.bone, frame)
    # s range of the canal: between the end planes along the centreline
    s_grid = np.linspace(frame.s0 - 20, frame.s1 + 20, 4001)
    P = frame.sp(s_grid)
    s_top = s_grid[np.argmin(np.abs((P - planes["top"][0]) @ planes["top"][1]))]
    s_bot = s_grid[np.argmin(np.abs((P - planes["bottom"][0]) @ planes["bottom"][1]))]
    lo, hi = min(s_bot, s_top), max(s_bot, s_top)
    if a.s_range:
        lo, hi = a.s_range
        # rehearsal: trim at planes across the cord at the stretch's ends, and keep RADO's canal out of it
        pl, tl, _, _ = frame.at(np.array([lo, hi]))
        planes = dict(top=(pl[1], tl[1]), bottom=(pl[0], -tl[0]))
    ss = np.arange(lo - EXTEND_MM - 2 * a.ds, hi + EXTEND_MM + 2 * a.ds + 1e-9, a.ds)
    print("disc planes along the cord (s, mm): %s" % {k: round(v, 1) for k, v in s_disc.items() if v is not None})
    print("canal from s %.1f to %.1f; %d sections every %.2f mm" % (lo, hi, len(ss), a.ds), flush=True)
    vwall = None if a.s_range else ventral_wall(a.set, a.bone, frame, ss)
    bpol = None if a.s_range else bone_polar(a.set, a.bone, frame, ss)
    jobs = [(float(s), float(xfun(s)), None if vwall is None else float(vwall[i]), None if bpol is None else bpol[i])
            for i, s in enumerate(ss)]
    with Pool(a.workers, initializer=_init) as pool:
        res = sorted(pool.map(_section, jobs, chunksize=2), key=lambda r: r[0])
    print("sections: %.0f s" % (time.time() - t0), flush=True)
    # smooth along the cord: horn tips and rootlet lines are placed section by section on a fine grid
    # and zigzag otherwise. Corresponding contour points match (same start, same count).
    from scipy.ndimage import gaussian_filter1d
    sig = cs.load_spec()["cord"]["dorsal_horn"]["smoothing_along_cord_mm"]["value"] / a.ds
    G = gaussian_filter1d(np.stack([r[2]["gray"] for r in res]), sig, axis=0, mode="nearest")
    for kk in ("dorsal_entry", "ventral_exit"):
        P_ = gaussian_filter1d(np.array([[t[{"dorsal_entry": "entry", "ventral_exit": "exit"}[kk]] for t in sorted(r[2][kk], key=lambda t: t["side"])] for r in res], float),
                               sig, axis=0, mode="nearest")
        for j_, r in enumerate(res):
            for t_, q_ in zip(sorted(r[2][kk], key=lambda t: t["side"]), P_[j_]):
                t_[{"dorsal_entry": "entry", "ventral_exit": "exit"}[kk]] = q_.tolist()
    for j_, r in enumerate(res):
        r[2]["gray"] = G[j_]
    for key in ("sac", "dura_outer", "epidural_outer"):                   # the canal layers too
        K_ = gaussian_filter1d(np.stack([r[3][key] for r in res]), sig, axis=0, mode="nearest")
        for j_, r in enumerate(res):
            r[3][key] = K_[j_]
    # every section, for build_roots.py and plots: contours (m x n x 2) and the rootlet lines
    np.savez_compressed(os.path.join(a.out, "sections.npz"), s=np.array([r[0] for r in res]), x=np.array([r[1] for r in res]),
                        **{key: np.stack([(r[2] if key in ("cord", "gray") else r[3])[key] for r in res])
                           for key in ("cord", "gray", "sac", "dura_outer", "epidural_outer")},
                        dorsal_entry=np.array([[t["entry"] for t in sorted(r[2]["dorsal_entry"], key=lambda t: t["side"])] for r in res]),
                        ventral_exit=np.array([[t["exit"] for t in sorted(r[2]["ventral_exit"], key=lambda t: t["side"])] for r in res]),
                        segment=np.array([r[2]["segment_index"] for r in res]))
    p, t, eu, ev = frame.at(np.array([r[0] for r in res]))

    def rings(key, from_cord=True):
        R2 = np.stack([(r[2] if from_cord else r[3])[key] for r in res])        # m x n x 2
        return p[:, None, :] + R2[..., :1] * eu[:, None, :] + R2[..., 1:] * ev[:, None, :], R2

    solids = {}
    for name, key, from_cord in (("gray", "gray", True), ("cord", "cord", True), ("sac", "sac", False),
                                 ("dura_outer", "dura_outer", False), ("epidural_outer", "epidural_outer", False)):
        R3, R2 = rings(key, from_cord)
        V, F = tube(R3)
        F = cap(V, F, R2[0], R2[-1], R3.shape[1], R3.shape[0])
        solids[name] = manifold(V, F)
        print("  %-15s %d rings x %d points: volume %.1f mm3" % (name, R3.shape[0], R3.shape[1], solids[name].volume()), flush=True)
    # The epidural space is one smooth layer between the dura and its corridor, as RADO's hollow cylinder (Cramer
    # printed p. 46: "the region immediately beneath the bony and ligamentous elements forming the vertebral canal").
    # It is not cut by bone: fat outranks vertebra, so the partition trims bone reaching into it to its smooth
    # surface. (v14-v15 also filled the gaps toward the bone, fit_bone_canal.py, and each foramen around the
    # sleeve, build_foramen_fat.py; neither runs since v16.) The fill toward bone used through v13 pushed 3.5 mm
    # into every gap between bones.
    bone = []

    # trim by the two end planes (normals point out of the domain)
    def trim(M):
        for key in ("top", "bottom"):
            pt, n = planes[key]
            M = M.trim_by_plane((-n).tolist(), float(-(n @ pt)))
        return M
    bodies = {}
    # each dorsal horn tip as one continuous strip along the cord (section-by-section tips can fall short)
    strips = None
    textbook_cord = cs.load_spec()["cord"]["shape"].get("source") == "textbook"   # its drawn caps reach the pia already
    for j_side in (() if textbook_cord else (0, 1)):
        ring2 = []
        for r in res:
            e = np.array(sorted(r[2]["dorsal_entry"], key=lambda t: t["side"])[j_side]["entry"])
            n_ = e / np.linalg.norm(e)
            tng = np.array([-n_[1], n_[0]])
            # a funnel: the horn's tip (STRIP_R_IN, STRIP_DEPTH under the pia) widening to STRIP_R_OUT just past it,
            # so the band of gray at the pia is wider than a rootlet's foot and the rootlets meet gray only
            a_, b_ = e - STRIP_DEPTH_MM * n_, e + 0.15 * n_
            pts = [b_ + STRIP_R_OUT_MM * (np.cos(q) * (-tng) + np.sin(q) * n_) for q in np.linspace(-np.pi / 2, np.pi / 2, 13)]
            pts += [a_ + STRIP_R_IN_MM * (np.cos(q) * (-tng) + np.sin(q) * n_) for q in np.linspace(np.pi / 2, 3 * np.pi / 2, 9)]
            ring2.append(cs.canonical(np.array(pts), 40))
        R2s = np.stack(ring2)
        R3s = p[:, None, :] + R2s[..., :1] * eu[:, None, :] + R2s[..., 1:] * ev[:, None, :]
        Vs, Fs = tube(R3s)
        Ms = manifold(Vs, cap(Vs, Fs, R2s[0], R2s[-1], R3s.shape[1], R3s.shape[0]))
        strips = Ms if strips is None else strips + Ms
    if strips is not None:
        solids["gray"] = solids["gray"] + strips
    bodies["gray"] = trim(solids["gray"] ^ solids["cord"])          # the horn tips run past the pia; cut them back
    bodies["white"] = trim(solids["cord"]) - solids["gray"]
    bodies["csf"] = trim(solids["sac"]) - solids["cord"]
    bodies["dura"] = trim(solids["dura_outer"]) - solids["sac"]
    bodies["epidural"] = trim(solids["epidural_outer"]) - solids["dura_outer"]
    # vertebrae and discs stay whole (the end planes lie beyond them): nothing is written for them here
    for fn, M in ([] if True else bone):
        Mt = trim(M)
        Mt = m3.Manifold.compose([c for c in Mt.decompose() if c.volume() > 1.0])   # no crumbs off the trimmed processes
        if abs(Mt.volume() - M.volume()) > 1e-3:
            print("  trimmed %s at the canal ends: %.1f -> %.1f mm3" % (fn[len(PREFIX):], M.volume(), Mt.volume()), flush=True)
        mk.write_stl(os.path.join(a.out, fn), mk.manifold_tri(Mt), b"src/extend/build_canal.py (trimmed at the canal ends)")
    report = dict(set=a.set, ds_mm=a.ds, s_range=[lo, hi], disc_s=s_disc, bodies={}, levels=[])

    def clean(M):
        """Fill voids under 1 mm3 (micron gaps between RADO's own canal layers
        survive the union with its canal) and drop pieces under 0.1 mm3."""
        comps = M.decompose()
        keep = [c for c in comps if c.volume() > 0.1 or c.volume() < -1.0]
        return m3.Manifold.compose(keep), len(comps) - len(keep)
    for nm in list(bodies):
        bodies[nm], dropped = clean(bodies[nm])
        if dropped:
            print("  %-9s filled/dropped %d void(s) or crumb(s)" % (nm, dropped), flush=True)
    # white matter: with both dorsal horns at the surface the dorsal funiculus is its own piece
    wp = sorted(bodies["white"].decompose(), key=lambda c: -c.volume())
    if len(wp) > 1:
        bodies["white"] = wp[0]
        for i, c in enumerate(wp[1:], start=2):
            bodies["white_%d" % i] = c
            NAMES["white_%d" % i] = NAMES["white"].replace("whitemater-1", "whitemater-%d" % i)
    for nm, M in bodies.items():
        tri = mk.manifold_tri(M)
        path = os.path.join(a.out, PREFIX + NAMES[nm] + ".STL")
        mk.write_stl(path, tri, b"src/extend/build_canal.py")
        pieces = [c.volume() for c in M.decompose()]
        report["bodies"][nm] = dict(file=os.path.basename(path), volume_mm3=round(M.volume(), 2), triangles=len(tri),
                                    pieces=len(pieces), genus=M.genus())
        print("  %-9s %.1f mm3, %d triangles, %d piece(s)" % (nm, M.volume(), len(tri), len(pieces)), flush=True)
    # canal vessels: RADO's loops at mid-T8, re-placed in every section, swept and trimmed
    s_ref = 0.5 * (s_disc["T8"] + s_disc["T7"])
    old_layers, ref = reference_vessels(a.set, frame, s_ref)
    report["vessels"] = {}
    j_ref = int(np.argmin([abs(r[0] - s_ref) for r in res]))
    by_side = lambda c_: sorted(c_["dorsal_entry"], key=lambda t: t["side"])        # noqa: E731
    drez_ref = [np.arctan2(e["entry"][1], e["entry"][0]) for e in by_side(res[j_ref][2])]
    report["vessels_moved"] = []
    for key, loops in ref.items():
        loops = [cs.canonical(L, 32) for L in loops]
        tubes = None
        for L in loops:
            # a vessel on the cord that RADO put on a dorsal root entry zone is the posterior spinal artery: it runs
            # just medial to the entry zone (Cramer Fig. 3-16 B), clear of the rootlets -- 1.05 mm along the pia
            # from the zone's middle (cap half-width + its radius + 0.3 mm), at RADO's gap to the cord
            q = L.mean(0); th0 = np.arctan2(q[1], q[0])
            psa = None
            if key == "blood_next_to_WM":
                d_ = [abs((th0 - t_ + np.pi) % (2 * np.pi) - np.pi) for t_ in drez_ref]
                if min(d_) < np.radians(25):
                    psa = int(np.argmin(d_))
                    gap = np.hypot(*q) - ray_r(old_layers["white"], th0)
                    report["vessels_moved"].append(dict(vessel=key, rado_angle_deg=round(float(np.degrees(th0)), 1),
                                                        rule="posterior spinal artery: 1.05 mm medial of the dorsal root entry zone"))

            def place(j):
                c_, k_ = res[j][2], res[j][3]
                if psa is None:
                    new = dict(white=c_["cord"], csf=k_["sac"], dura=k_["dura_outer"], epidural=k_["epidural_outer"])
                    return replace_vessel(L, old_layers, new)
                e = np.array(by_side(c_)[psa]["entry"]); th_d = np.arctan2(e[1], e[0])
                toward = 1.0 if np.cos(th_d) * 1.0 > 0 else -1.0           # rotate toward the dorsal midline (+v)
                th_t = th_d + toward * 1.05 / max(ray_r(c_["cord"], th_d), 1e-6)
                c = (ray_r(c_["cord"], th_t) + gap) * np.array([np.cos(th_t), np.sin(th_t)])
                return L - q + c

            rings3 = []
            for j in range(len(res)):
                L2 = place(j)
                rings3.append(p[j] + L2[:, :1] * eu[j] + L2[:, 1:] * ev[j])
            R3 = np.stack(rings3)
            V, F = tube(R3)
            L0, L1 = place(0), place(len(res) - 1)
            F = cap(V, F, L0, L1, R3.shape[1], R3.shape[0])
            Mv = trim(manifold(V, F))
            tubes = Mv if tubes is None else tubes + Mv
        if tubes is None:
            continue
        path = os.path.join(a.out, PREFIX + VESSELS[key] + ".STL")
        mk.write_stl(path, mk.manifold_tri(tubes), b"src/extend/build_canal.py")
        report["vessels"][key] = dict(file=os.path.basename(path), vessels=len(loops), volume_mm3=round(tubes.volume(), 2),
                                      pieces=len(tubes.decompose()))
        print("  %-17s %d vessels re-placed, %.1f mm3, %d piece(s)" % (key, len(loops), tubes.volume(), len(tubes.decompose())), flush=True)
    for s_, x_, c_, k_ in res[:: max(1, int(round(5.0 / a.ds)))]:
        report["levels"].append(dict(s=round(s_, 1), x=round(x_, 3), segment=cs.SEG_ORDER[int(round(c_["segment_index"]))],
                                     cord=[round(c_["width_mm"], 2), round(c_["depth_mm"], 2)], area=round(c_["area_mm2"], 1),
                                     gray=round(c_["gray_fraction"], 3), fissure=round(c_["fissure_depth_mm"], 2),
                                     dcsf=round(k_["dorsal_csf_mm"], 2), vcsf=round(k_["ventral_csf_mm"], 2),
                                     sac=[round(k_["sac_width_mm"], 2), round(float(k_["sac_depth_mm"]), 2)]))
    json.dump(report, open(os.path.join(a.out, "build_canal.json"), "w"), indent=1, default=float)
    print("done in %.0f s -> %s" % (time.time() - t0, a.out))


if __name__ == "__main__":
    main()
