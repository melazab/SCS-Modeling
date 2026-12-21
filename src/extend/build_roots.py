"""Rebuild the intradural roots of the normal T6-T11 set; keep RADO's foramen parts.

    src/extend/.venv/bin/python src/extend/build_roots.py [--set DIR] [--canal DIR] [--out DIR]

Per nerve (T6-T11, both sides), following anatomy_spec.toml [roots]:
  - rootlets: dorsal ones along the dorsolateral sulcus, ventral ones along the
    ventrolateral sulcus (the lines build_canal.py saved with its sections),
    spread over the nerve's own segment (PAM50 spinal levels). Each starts
    0.1 mm inside the cord, so the white matter (higher priority) trims it to
    the pia: rootlet tissue ends at the surface.
  - one trunk per root, from the junction below its rootlets, descending in
    the lateral CSF to where RADO's root leaves the new dural sac, ending
    inside RADO's root there.
  - outside the sac: RADO's root core and sheath (cut back to 0.6 mm inside the
    sac wall, so they overlap the trunk's end), DRG, its coatings and the
    sleeves (cut at the sac), as mapped by normal_spine.py.
RADO's own rootlets and the intradural parts of its roots are dropped. Its
vessels are cut back to outside the new dura (the canal's own vessels come
from build_canal.py).
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np
import manifold3d as m3
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import cord_section as cs  # noqa: E402
import build_canal as bc  # noqa: E402
import conform as CF  # noqa: E402

PREFIX = "T8-10 - "
ROOT_R = {"dorsal": 0.58, "ventral": 0.46}       # RADO's root cores (its sheath layer is a coating, not nerve)
ROOTLET_R = 0.25                                 # filaments: 7 of these carry about the root core's cross-section
N_ROOTLETS = 7                                   # Cramer p. 67: "approximately six to eight dorsal rootlets ... in a vertical row"
CONVERGE_ABOVE_EXIT_MM = 7.0                     # the rootlets unite into the root this far above its dural exit, so the root
                                                 # descends obliquely into its sleeve (Cramer Fig. 3-10) instead of turning at a right angle
OUTWARD_POWER = 2.5                              # rootlets move outward fast after leaving the cord, so fibres from higher
                                                 # attachments lie further out and neighbouring segments' fans layer
JUNCTION_OUT_MM = 1.0
ROOTLET_OUT_MM = 0.7
DESCENT_ANGLE_FRACTION = {"dorsal": 0.35, "ventral": 0.5}
# descent slots, as fractions of the rootlet line's angle from the lateral equator: a root leaving its rootlet
# zone takes slot 0, or slot 1 where an older root from above is still descending there
DESCENT_SLOTS = {"dorsal": [0.35, -0.25], "ventral": [0.5, 1.25]}   # trunk descends at this fraction of its rootlet line's angle from the lateral equator
JUNCTION_BELOW_MM = 0.5
ROOTLET_ZONE_MM = (0.5, 3.5)            # rootlets keep this far from the segment's lower and upper ends (the root above gathers there)
EXIT_OVERLAP_MM = 0.6
EXIT_COAXIAL_MM = 1.2                   # the root is on RADO's root axis from this far inside the sac wall, so it is concentric
                                        # with RADO's CSF sleeve (0.24 mm wall) wherever its oblique tube crosses the sac
AXIS_STEP_MM = 0.15
JOIN_BEFORE_MM, JOIN_AFTER_MM = 3.5, 1.5   # a ventral root bends onto its nerve's axis from here before to here after their crossing
JOIN_TAPER = 0.15                       # and narrows by this fraction, so its end is inside the nerve
TRUNK_TAPER_MM = 1.0                    # the root starts at rootlet size and is full size where its rootlets end (no flat shoulder,
                                        # and their blunt ends stay inside it)
ROOT_GAP_MM = 0.25                      # least surface gap between two different roots in the CSF; the k = 0.25 mm smooth
                                        # union (conform.py) closes gaps below k/2 and would fuse neighbors into one body
TRUNK_TOP_R = 0.5                                # the root starts thin beside its first rootlets, full size after the last
TRUNK_TOP_OUT_MM = 1.0                           # where it starts: this far out from the cord surface, beside its rootlet row
ROOTLET_FLARE = 0.2                              # rootlet radius x (1 + flare) at the pia: the foot (0.30 mm) fits inside the
                                                 # dorsal horn's gray band at the pia (build_canal.STRIP_R_OUT_MM), so rootlets meet gray only
ROOTLET_LIFT_MM = 0.8                            # path length over which a rootlet lifts off the pia to ROOTLET_CLEAR
ROOTLET_CLEAR_MM = 0.45                          # clearance of a rootlet's axis from the pia after the lift (> its radius)
ROOTLET_JOIN_BELOW_MM = 3.0                      # each rootlet joins the trunk this far below its own attachment
BLEND = dict(k=0.25, h=0.04, tile=2.0)           # conform.py smooth union: rootlet-cord and rootlet-trunk fillets
CORE = {"dorsal": "AprilDorsalRootsInside", "ventral": "AprilDorsolBranchInside"}
SHEATH = {"dorsal": "AprilDorsalRootsMiddle", "ventral": "AprilDorsolBranchMiddle"}
ROOTLETS = ("smallRoot",)                                                     # RADO's rootlets: dropped
CUT_AT_SAC = ("OutsidMenging", "OutsideMenginges", "additional_menginges", "football_csf_coating", "football_menging_coating")
# RADO's radicular vessels run from the segmental artery along each dorsal root, through its sleeve, to a vessel on
# the cord (Cramer p. 49 and 87-89: the spinal branch's neural branch and the radiculomedullary arteries). Through v15
# they were cut at the new dura, which removed the half inside the canal and left every canal vessel unconnected
# (the vasculature must be one closed tree). Kept whole now.
RADICULAR = ("AprilDorsalRootsBloodParallel",)
# RADO's short arcs between the canal vessels: placed for RADO's canal, they miss the re-placed vessels and cross the
# new rootlets; connect_vessels.py rebuilds them as rings on the new canal.
CANAL_ARCS = ("Blood_in_Fat_bri", "blood_bri_a")


def bezier(P, m):
    t = np.linspace(0, 1, m)[:, None]
    P0, P1, P2, P3 = P
    return (1 - t) ** 3 * P0 + 3 * (1 - t) ** 2 * t * P1 + 3 * (1 - t) * t ** 2 * P2 + t ** 3 * P3


def tube_along(path, r, n=16):
    """Closed tube along a polyline (rotation-minimizing frames); r is one
    radius or one per path point."""
    T = np.gradient(path, axis=0)
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    a = np.array([1.0, 0, 0]) if abs(T[0, 0]) < 0.9 else np.array([0, 1.0, 0])
    N = [np.cross(T[0], a)]
    N[0] /= np.linalg.norm(N[0])
    for i in range(1, len(path)):
        v = N[-1] - (N[-1] @ T[i]) * T[i]
        N.append(v / np.linalg.norm(v))
    N = np.array(N)
    B = np.cross(T, N)
    ph = np.linspace(0, 2 * np.pi, n, endpoint=False)
    unit = np.c_[np.cos(ph), np.sin(ph)]
    rr = np.broadcast_to(np.asarray(r, float), (len(path),))
    R3 = path[:, None, :] + rr[:, None, None] * (unit[None, :, :1] * N[:, None, :] + unit[None, :, 1:] * B[:, None, :])
    V, F = bc.tube(R3)
    F = bc.cap(V, F, unit * rr[0], unit * rr[-1], n, len(path))
    return bc.manifold(V, F)


def polyline_len(P):
    return float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())


class Canal:
    """The saved sections of build_canal.py, as functions of s."""

    def __init__(self, path, frame):
        z = np.load(path)
        self.s = z["s"]
        self.z = {k: z[k] for k in z.files}
        self.frame = frame

    def interp(self, key, s):
        A = self.z[key]
        s = float(np.clip(s, self.s[0], self.s[-1]))
        j = int(np.clip(np.searchsorted(self.s, s) - 1, 0, len(self.s) - 2))
        f = (s - self.s[j]) / (self.s[j + 1] - self.s[j])
        return (1 - f) * A[j] + f * A[j + 1]

    def to3d(self, s, uv):
        p, t, eu, ev = [a[0] for a in self.frame.at(np.array([s]))]
        uv = np.atleast_2d(uv)
        return p + uv[:, :1] * eu + uv[:, 1:] * ev

    def suv(self, X):
        s = self.frame.s_of(X)
        p, t, eu, ev = self.frame.at(s)
        return s, ((X - p) * eu).sum(1), ((X - p) * ev).sum(1)

    def radius(self, key, s, th):
        return bc.ray_r(self.interp(key, s), th)


def section_centroid(M, p, t):
    """Area centroid and area of M's section through p normal to t (the loop nearest p), or None."""
    a = np.array([1.0, 0, 0]) if abs(t[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(t, a)
    e1 /= np.linalg.norm(e1)
    B = np.stack([e1, np.cross(t, e1), t])
    best = None
    for q in M.transform(np.c_[B, -B @ p]).slice(0.0).to_polygons():
        q = np.asarray(q)
        q1 = np.roll(q, -1, 0)
        c = q[:, 0] * q1[:, 1] - q1[:, 0] * q[:, 1]
        A = 0.5 * c.sum()
        if A < 0.05:
            continue
        m = ((q + q1) * c[:, None]).sum(0) / (6 * A)
        if best is None or m @ m < best[0] @ best[0]:
            best = (m, A)
    return None if best is None else (p + best[0] @ B[:2], best[1])


def core_axis(M, canal, E, dE):
    """RADO's root axis through the sac wall, from section centroids marched both ways from a point outside it.
    Returns (points running outward, arc length from the crossing, crossing, unit tangent there, core radius there).
    A single chord direction is up to 17 deg off where RADO's root curves."""
    c0 = section_centroid(M, E + 1.5 * dE, dE)
    assert c0 is not None, "no root section outside the sac"
    arms = []
    for sg in (1.0, -1.0):
        p, t, arm = c0[0], sg * dE, []
        for _ in range(int(4.0 / AXIS_STEP_MM)):
            c = section_centroid(M, p + AXIS_STEP_MM * t, t)
            if c is None or not 0.6 < c[1] / c0[1] < 1.6 or np.linalg.norm(c[0] - p) > 2.5 * AXIS_STEP_MM:
                break
            n = (c[0] - p) / np.linalg.norm(c[0] - p)
            t = 0.6 * t + 0.4 * n
            t /= np.linalg.norm(t)
            p = c[0]
            arm.append((p, c[1]))
        arms.append(arm)
    P = np.array([q for q, _ in arms[1][::-1]] + [c0[0]] + [q for q, _ in arms[0]])
    A = np.array([x for _, x in arms[1][::-1]] + [c0[1]] + [x for _, x in arms[0]])
    for c in range(3):
        P[:, c] = gaussian_filter1d(P[:, c], 1.5, mode="nearest")
    s, u, v = canal.suv(P)
    d = np.array([np.hypot(u_, v_) - canal.radius("sac", s_, np.arctan2(v_, u_)) for s_, u_, v_ in zip(s, u, v)])
    i = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0))
    assert len(i), "root axis does not cross the sac"
    i = int(i[-1])
    L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    l0 = L[i] - d[i] / (d[i + 1] - d[i]) * (L[i + 1] - L[i])
    X = np.array([np.interp(l0, L, P[:, c]) for c in range(3)])
    t = np.array([np.interp(l0 + 0.4, L, P[:, c]) - np.interp(l0 - 0.4, L, P[:, c]) for c in range(3)])
    return P, L - l0, X, t / np.linalg.norm(t), float(np.sqrt(np.interp(l0, L, A) / np.pi))


def march_axis(M, p, t, n, step=AXIS_STEP_MM):
    """Section centroids and equivalent radii along a tube from p in direction t, until it ends (or n steps)."""
    c = section_centroid(M, p, t)
    p, A0 = c
    P, r = [p], [np.sqrt(A0 / np.pi)]
    for _ in range(n):
        c = section_centroid(M, p + step * t, t)
        if c is None or not 0.75 < c[1] / A0 < 1.33 or np.linalg.norm(c[0] - p) > 2.5 * step:
            break
        d = (c[0] - p) / np.linalg.norm(c[0] - p)
        t = 0.7 * t + 0.3 * d
        t /= np.linalg.norm(t)
        p = c[0]
        P.append(p)
        r.append(np.sqrt(c[1] / np.pi))
    return np.array(P), np.array(r)


def tube_seed(M, x, halfwidth=1.5):
    """A point on a tube's axis and its direction, from the vertices around the given x (a window longer than it is wide)."""
    V = np.asarray(M.to_mesh().vert_properties)[:, :3]
    P = V[np.abs(V[:, 0] - x) < halfwidth]
    return P.mean(0), np.linalg.svd(P - P.mean(0), full_matrices=False)[2][0]


def join_branches(roots_dir):
    """Bend the lateral end of each ventral root onto its spinal nerve's axis, with its sheath layers.

    RADO's ventral branches pass beside the nerve axis (as little as 38 % of the end section lies in the nerve) and stop
    in a blunt cut end, a lump on the nerve once its sheath is epineurium. Here the last JOIN_BEFORE_MM of each layer is
    replaced by a tube that leaves the branch along its own direction and arrives along the nerve, inside it."""
    cores = {k: [(f, mk.load_manifold(f)[0]) for f in sorted(glob.glob(os.path.join(roots_dir, PREFIX + "*%s*.STL" % CORE[k])))]
             for k in CORE}
    out = {}
    for f, M in cores["ventral"]:
        near = [N for _, N in cores["dorsal"] if (M ^ N).volume() > 0.01]
        assert len(near) == 1, "%s meets %d nerves" % (os.path.basename(f), len(near))
        N = near[0]
        VM = np.asarray(M.to_mesh().vert_properties)[:, :3]
        VX = np.asarray((M ^ N).to_mesh().vert_properties)[:, :3]
        lat = 1.0 if VX[:, 0].mean() > VM[:, 0].mean() else -1.0
        end_x = lat * (lat * VM[:, 0]).max()
        p, t = tube_seed(M, end_x - lat * 5.0)
        B, rb = march_axis(M, p, t if t[0] * lat > 0 else -t, 60)
        p, t = tube_seed(N, end_x - lat * 4.0)
        A, rn = march_axis(N, p, t if t[0] * lat > 0 else -t, 70)
        D = np.linalg.norm(B[:, None] - A[None], axis=2)
        ib, ia = np.unravel_index(D.argmin(), D.shape)
        i1 = max(ib - int(JOIN_BEFORE_MM / AXIS_STEP_MM), 1)
        i2 = min(ia + int(JOIN_AFTER_MM / AXIS_STEP_MM), len(A) - 2)
        P1, Q = B[i1], A[i2]
        t1 = B[min(i1 + 2, len(B) - 1)] - B[i1 - 1]
        t1 /= np.linalg.norm(t1)
        t2 = A[i2 + 1] - A[i2 - 1]
        t2 /= np.linalg.norm(t2)
        L = np.linalg.norm(Q - P1)
        path = CubicHermiteSpline([0.0, 1.0], np.array([P1, Q]), np.array([t1 * L, t2 * L]))(np.linspace(0, 1, 60))
        q = np.linspace(0, 1, 60)
        for layer in ("Inside", "Middle"):                 # fit_covers.py rebuilds the outer cover around these
            g = f.replace("BranchInside", "Branch" + layer)
            G = mk.load_manifold(g)[0]
            r = np.sqrt(section_centroid(G, P1, t1)[1] / np.pi)
            keep = G.trim_by_plane(list(-t1), float(-(t1 @ P1) - 0.2))
            tube = tube_along(path, (r - 0.01 * (q < 0.05)) * (1 - JOIN_TAPER * q), n=40)
            U = keep + tube
            assert len([c for c in U.decompose() if c.volume() > 0.01]) == 1, g
            mk.write_stl(g, mk.manifold_tri(U), b"src/extend/build_roots.py: join_branches")
            if layer == "Inside":
                tip = tube.trim_by_plane(list(t2), float(t2 @ Q) - 0.1)
                out[os.path.basename(f)[len(PREFIX):-4]] = rec = dict(
                    axis_miss_mm=round(float(D.min()), 3), end_inside_nerve=round(float((tip ^ N).volume() / tip.volume()), 3),
                    bent_mm=round(polyline_len(path), 2), moved_mm=round(float(cKDTree(B).query(path)[0].max()), 2))
                assert rec["end_inside_nerve"] > 0.999, (g, rec)
                print("  %-52s joins its nerve: %s" % (os.path.basename(f)[len(PREFIX):-4], rec), flush=True)
    return out


def separate_roots(jobs, canal):
    """Move the free middles of curves of different roots apart until every pair clears ROOT_GAP_MM. Each curve's ends
    (pia attachment, confluence, coaxial exit) stay; a moved point keeps its share of the cord-to-sac gap."""
    curves = []
    for n, jb in enumerate(jobs):
        for k, (P, r) in enumerate([(jb["trunk"], ROOT_R[jb["kind"]])] + [(q, ROOTLET_R) for q in jb["rootlets"]]):
            n_free = jb["n_free"] if k == 0 else len(P)
            q = np.clip(np.arange(len(P)) / (n_free - 1.0), 0, 1)
            w = np.clip(np.minimum(q, 1 - q) / 0.25, 0, 1)
            curves.append(dict(root=n, k=k, P=P, r=r, w=w * w * (3 - 2 * w)))

    def worst():
        out = []
        trees = [cKDTree(c["P"]) for c in curves]
        for i, a in enumerate(curves):
            for j in range(i):
                b = curves[j]
                if a["root"] == b["root"] or (a["P"].min(0) > b["P"].max(0) + 2).any() or (b["P"].min(0) > a["P"].max(0) + 2).any():
                    continue
                d, m = trees[j].query(a["P"])
                ia = int(d.argmin())
                g = d[ia] - a["r"] - b["r"]
                if g < ROOT_GAP_MM:
                    out.append((g, i, j, ia, int(m[ia])))
        return sorted(out)

    first = worst()
    bad = first
    for _ in range(200):
        if not bad:
            break
        for g, i, j, ia, ib in bad:
            a, b = curves[i], curves[j]
            s, u, v = canal.suv(np.array([a["P"][ia], b["P"][ib]]))
            _, _, eu, ev = canal.frame.at(s)
            th = np.arctan2(v, u)
            dth = (th[0] - th[1] + np.pi) % (2 * np.pi) - np.pi
            sg = 1.0 if dth >= 0 else -1.0
            wa, wb = a["w"][ia], b["w"][ib]
            if wa + wb < 1e-3:
                continue
            need = min(ROOT_GAP_MM + 0.03 - g, 0.1)
            for c, at, w, sgn in ((a, ia, wa, sg), (b, ib, wb, -sg)):
                P = c["P"]
                arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
                amp = sgn * need * w / (wa + wb) * np.exp(-0.5 * ((arc - arc[at]) / 2.5) ** 2) * c["w"]
                m = np.abs(amp) > 1e-5
                if not m.any():
                    continue
                s_, u_, v_ = canal.suv(P[m])
                Q = []
                for s1, u1, v1, da in zip(s_, u_, v_, amp[m]):
                    r1, t1 = np.hypot(u1, v1), np.arctan2(v1, u1)
                    rc, rs = canal.radius("cord", s1, t1), canal.radius("sac", s1, t1)
                    f = (r1 - rc) / (rs - rc)
                    t2 = t1 + da / r1
                    rc, rs = canal.radius("cord", s1, t2), canal.radius("sac", s1, t2)
                    r2 = rc + f * (rs - rc)
                    Q.append(canal.to3d(s1, np.array([r2 * np.cos(t2), r2 * np.sin(t2)]))[0])
                P[m] = np.array(Q)
        bad = worst()
    name = lambda i: "%s%s %s %s" % (jobs[curves[i]["root"]]["nerve"], jobs[curves[i]["root"]]["side"][0].upper(),  # noqa: E731
                                     jobs[curves[i]["root"]]["kind"], "trunk" if curves[i]["k"] == 0 else "rootlet %d" % curves[i]["k"])
    print("root clearance: %d pair(s) closer than %.2f mm before, %d after" % (len(first), ROOT_GAP_MM, len(bad)), flush=True)
    for g, i, j, _, _ in first:
        print("  %s / %s: %.2f mm" % (name(i), name(j), g))
    assert not bad, "roots still closer than ROOT_GAP_MM: %s" % [(name(i), name(j), round(g, 2)) for g, i, j, _, _ in bad]
    return [dict(a=name(i), b=name(j), gap_before_mm=round(float(g), 3)) for g, i, j, _, _ in first]


def solid_from_contours(canal, key, offset=0.0):
    """Closed tube through the saved contours of `key` (offset outward by `offset` mm)."""
    rings2 = canal.z[key]
    if offset:
        rings2 = np.stack([cs.offset_contour(C, offset, h=0.04, n=C.shape[0]) for C in rings2])
    p, t, eu, ev = canal.frame.at(canal.s)
    R3 = p[:, None, :] + rings2[..., :1] * eu[:, None, :] + rings2[..., 1:] * ev[:, None, :]
    V, F = bc.tube(R3)
    F = bc.cap(V, F, rings2[0], rings2[-1], R3.shape[1], R3.shape[0])
    return bc.manifold(V, F)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(mk.C.OUT, "geometry", "normal_t6_t11"))
    ap.add_argument("--canal", default=os.path.join(mk.C.OUT, "geometry", "normal_t6_t11_canal"))
    ap.add_argument("--out", default=os.path.join(mk.C.OUT, "geometry", "normal_t6_t11_roots"))
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--spec-only", action="store_true", help="stop after the spec roots (skip cutting RADO's bodies)")
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    xfun, s_disc = bc.vertebral_position(a.set, frame)
    canal = Canal(os.path.join(a.canal, "sections.npz"), frame)
    spec = cs.load_spec()
    R = cs.rulers(spec)
    # x -> s (x falls as s rises)
    sg = np.linspace(canal.s[0] - 40, canal.s[-1] + 40, 8001)
    xg = xfun(sg)

    def s_of_x(x):
        return float(np.interp(-x, -xg, sg))
    # segment extents: halfway between neighbouring segment centres (vertebral position)
    seg_x, seg_i = R.seg_x, R.seg_i
    bounds = np.r_[seg_x[0] - 0.5 * (seg_x[1] - seg_x[0]), 0.5 * (seg_x[1:] + seg_x[:-1]), seg_x[-1] + 0.5 * (seg_x[-1] - seg_x[-2])]
    seg_range = {cs.SEG_ORDER[int(i)]: (s_of_x(bounds[k + 1]), s_of_x(bounds[k])) for k, i in enumerate(seg_i)}
    sac = solid_from_contours(canal, "sac")
    sac_in = solid_from_contours(canal, "sac", offset=-EXIT_OVERLAP_MM)
    dura_out = solid_from_contours(canal, "dura_outer")
    report = dict(roots=[], rado_cut={}, dropped=[])
    # RADO's root cores -> nerve, side, exit point and direction
    # pre-pass: every root's exit along the cord, so each can take a descent slot no older root still uses
    exits = {}
    for kind in ("dorsal", "ventral"):
        for f in sorted(glob.glob(os.path.join(a.set, PREFIX + "*%s*.STL" % CORE[kind]))):
            X = mk.read_tri(f).reshape(-1, 3)
            s, u, v = canal.suv(X)
            r = np.hypot(u, v)
            far = r > 10
            s_for = float(np.median(s[far])) if far.any() else float(np.median(s))
            nerve = min(s_disc, key=lambda n: abs((s_disc[n] or 1e9) - s_for))
            side = "left" if np.median(u) > 0 else "right"
            ring = (r > 3) & (r < 14)
            exits[(kind, side, nerve)] = float(np.median(s[ring][np.argsort(np.abs(r[ring] - 7.0))[:20]]))
    slots = {}
    for (kind, side, nerve), sE_ in exits.items():
        z0_ = seg_range[nerve][0] + ROOTLET_ZONE_MM[0]
        older = [e2 + 3.0 for (k2, s2, n), e2 in exits.items() if k2 == kind and s2 == side and seg_range[n][0] > seg_range[nerve][0]
                 and e2 + 3.0 < z0_]
        # an older root still descending below this one's zone: wait beside the rootlet line until it has left
        slots[(kind, side, nerve)] = (1, min(older)) if older else (0, None)
    report["slots"] = {"%s %s %s" % k: v[0] for k, v in slots.items()}
    print("waiting roots:", {"%s%s %s" % (k[2], k[1][0].upper(), k[0][0]): round(v[1], 1) for k, v in slots.items() if v[0]}, flush=True)
    jobs = []
    for kind in ("dorsal", "ventral"):
        for f in sorted(glob.glob(os.path.join(a.set, PREFIX + "*%s*.STL" % CORE[kind]))):
            X = mk.read_tri(f).reshape(-1, 3)
            s, u, v = canal.suv(X)
            r, th = np.hypot(u, v), np.arctan2(v, u)
            far = r > 10
            s_for = float(np.median(s[far])) if far.any() else float(np.median(s))
            nerve = min(s_disc, key=lambda n: abs((s_disc[n] or 1e9) - s_for))
            side = "left" if np.median(u) > 0 else "right"
            near = (r > 3) & (r < 14)
            d = np.array([r_ - canal.radius("sac", s_, th_) for r_, s_, th_ in zip(r[near], s[near], th[near])])
            Xn = X[near]
            ring = np.abs(d) < 0.35
            if ring.sum() < 6:
                ring = np.argsort(np.abs(d))[:12]
            E = Xn[ring].mean(0)
            out = (d > 0) & (d < 4)
            Y = Xn[out] - Xn[out].mean(0)
            dE = np.linalg.svd(Y, full_matrices=False)[2][0]
            if dE @ (Xn[out].mean(0) - E) < 0:
                dE = -dE
            axis, arc, E, dE, r_core = core_axis(mk.load_manifold(f)[0], canal, E, dE)
            seg = nerve                                       # spinal nerve n leaves through the foramen below vertebra n
            s_lo, s_hi = seg_range[seg]
            j = 0 if side == "left" else 1
            slot, wait_s = slots.get((kind, side, nerve), (0, None))
            line = "dorsal_entry" if kind == "dorsal" else "ventral_exit"
            sJ = s_lo - JUNCTION_BELOW_MM
            Juv = canal.interp(line, sJ)[j]
            Juv = Juv + JUNCTION_OUT_MM * Juv / np.linalg.norm(Juv)
            J = canal.to3d(sJ, Juv)[0]
            tJ = frame.at(np.array([sJ]))[1][0]
            # trunk: one smooth (C2) spline: from beside its rootlet row at the top of the
            # segment, drifting out to mid-CSF and to its descent angle along the rootlets,
            # down through the CSF, and arriving at the sac wall along RADO's root (dE)
            sE, uE, vE = [w[0] for w in canal.suv(E[None])]
            thJ = np.arctan2(Juv[1], Juv[0])
            thE = np.arctan2(vE, uE)
            thE = thJ + (thE - thJ + np.pi) % (2 * np.pi) - np.pi
            z0, z1 = s_lo + ROOTLET_ZONE_MM[0], min(s_hi - ROOTLET_ZONE_MM[1], canal.s[-1] - 3.0)
            rc = lambda s_, th_: canal.radius("cord", s_, th_)  # noqa: E731
            rs = lambda s_, th_: canal.radius("sac", s_, th_)   # noqa: E731
            cp = lambda s_, th_, r_: canal.to3d(s_, np.array([r_ * np.cos(th_), r_ * np.sin(th_)]))[0]  # noqa: E731
            # Cramer Figs. 3-6, 3-10, 3-12: a vertical row of rootlets along the sulcus, each descending
            # obliquely to unite with the others into a short root just above its dural sleeve
            sC = sE + CONVERGE_ABOVE_EXIT_MM
            thC = thE
            rC = 0.5 * (rc(sC, thC) + rs(sC, thC))                # mid-CSF: the root then runs down and out to the sac wall
            C = cp(sC, thC, rC)
            rootlet_paths, rootlet_rad = [], []
            for k in range(N_ROOTLETS):
                sk = z0 + k / (N_ROOTLETS - 1) * (z1 - z0)
                Auv = canal.interp(line, sk)[j]
                thk = np.arctan2(Auv[1], Auv[0])
                thCk = thk + (thC - thk + np.pi) % (2 * np.pi) - np.pi
                pts, rad_ = [], []
                L_est = float(np.hypot(sk - sC, rC - rc(sk, thk)))
                q_lift = min(ROOTLET_LIFT_MM / max(L_est, 1e-6), 0.3)
                for q in np.linspace(0.0, 1.0, max(60, int((sk - sC) / 0.15))):
                    s_q = sk + (sC - sk) * q
                    th_q = thk + (thCk - thk) * (q * q * (3 - 2 * q))
                    r_c = rc(s_q, th_q)
                    gap_q = rs(s_q, th_q) - r_c
                    # position across the local CSF gap: just off the pia after the lift, mid-gap at the confluence,
                    # so a rootlet stays between cord and dura even where the CSF is ~1 mm (in front of the cord)
                    f0 = min(ROOTLET_CLEAR_MM / max(gap_q, 1e-6), 0.5)
                    w = 1.0 - (1.0 - q) ** OUTWARD_POWER
                    d_target = (f0 + (0.5 - f0) * w) * gap_q
                    ql = min(q / q_lift, 1.0)
                    r_q = r_c - 0.15 + (d_target + 0.15) * ql * ql * (3 - 2 * ql)
                    pts.append(cp(s_q, th_q, r_q))
                    rad_.append(ROOTLET_R * (1 + ROOTLET_FLARE * np.exp(-max(r_q - r_c, 0.0) / 0.35)))
                rootlet_rad.append(np.array(rad_))
                rootlet_paths.append(np.array(pts))
            # the short root: from the confluence onto RADO's root axis inside the sac, then along that axis through the wall
            on_axis = lambda l: np.array([np.interp(l, arc, axis[:, c]) for c in range(3)]).T  # noqa: E731
            l_in = max(-EXIT_COAXIAL_MM, float(arc[0]) + 0.1)
            P_in = on_axis(l_in)
            d_in = on_axis(l_in + 0.3) - P_in
            d_in /= np.linalg.norm(d_in)
            tin = C - cp(sC + 1.0, thC, rC)
            tin /= np.linalg.norm(tin)
            Lr = np.linalg.norm(P_in - C)
            herm = CubicHermiteSpline([0.0, 1.0], np.array([C - 1.0 * tin, P_in]), np.array([tin * (Lr + 1.0), d_in * (Lr + 1.0)]))
            free = herm(np.linspace(0, 1, max(12, int((Lr + 1.0) / 0.15))))
            l_ax = np.linspace(l_in, EXIT_OVERLAP_MM, max(10, int((EXIT_OVERLAP_MM - l_in) / 0.15)))[1:]
            trunk = np.vstack([free, on_axis(l_ax)])
            # the spec radius in the sac, RADO's own at the wall, just inside RADO's core past it
            rad = np.r_[np.interp(np.r_[0, np.cumsum(np.linalg.norm(np.diff(free, axis=0), axis=1))], [0.0, TRUNK_TAPER_MM], [ROOTLET_R, ROOT_R[kind]]),
                        np.interp(l_ax, [l_in, 0.0, EXIT_OVERLAP_MM], [ROOT_R[kind], r_core, r_core - 0.05])]
            jobs.append(dict(kind=kind, side=side, nerve=nerve, f=f, s_lo=s_lo, s_hi=s_hi, sJ=sJ, slot=slot, E=E, dE=dE, r_core=r_core,
                             trunk=trunk, rad=rad, n_free=len(free), rootlets=rootlet_paths, rootlet_rad=rootlet_rad))
    report["root_clearance"] = separate_roots(jobs, canal)
    for jb in jobs:
        kind, side, nerve, f, s_lo, s_hi, sJ, slot, E, dE, trunk, rad, rootlet_paths = [jb[k] for k in (
            "kind", "side", "nerve", "f", "s_lo", "s_hi", "sJ", "slot", "E", "dE", "trunk", "rad", "rootlets")]
        pieces = [("rootlet%d" % k, tube_along(q, r_, n=20)) for k, (q, r_) in enumerate(zip(rootlet_paths, jb["rootlet_rad"]))]
        clear = []
        for q in rootlet_paths:
            q = q[int(0.05 * len(q)) + 1:int(0.97 * len(q))]
            for s_, u_, v_ in zip(*canal.suv(q)):
                r_, th_ = np.hypot(u_, v_), np.arctan2(v_, u_)
                clear.append((r_ - canal.radius("cord", s_, th_) - ROOTLET_R, canal.radius("sac", s_, th_) - r_ - ROOTLET_R))
        pieces.append(("root", tube_along(trunk, rad, n=28)))
        blist = [CF.Body("%s_%s" % (kind, nm), mk.manifold_tri(M_), M_) for nm, M_ in pieces]
        U, _rep = CF.fuse_and_blend("root", blist, BLEND["k"], BLEND["h"], BLEND["tile"], a.workers)
        body = m3.Manifold.compose([c for c in U.decompose() if c.volume() > 0.05])
        L = polyline_len(trunk)
        clear = np.array(clear) + ROOT_R[kind]          # the report subtracts ROOT_R again (rootlet clearances)
        name = "%s-%s%s spec_%s_root" % ("AprilRootMainRoot" if kind == "dorsal" else "AprilRootBranchRoot", nerve,
                                        "L" if side == "left" else "R", kind)
        mk.write_stl(os.path.join(a.out, PREFIX + name + ".STL"), mk.manifold_tri(body), b"src/extend/build_roots.py")
        rec = dict(file=PREFIX + name + ".STL", nerve=nerve, side=side, kind=kind, segment_s=[round(s_lo, 1), round(s_hi, 1)],
                   junction_s=round(sJ, 1), exit_s=round(float(canal.suv(E[None])[0][0]), 1),
                   descent_mm=round(sJ - float(canal.suv(E[None])[0][0]), 1), trunk_mm=round(polyline_len(trunk), 1),
                   min_gap_to_cord_mm=round(float(clear[:, 0].min() - ROOT_R[kind]), 2),
                   min_gap_to_sac_mm=round(float(clear[:, 1].min() - ROOT_R[kind]), 2),
                   volume_mm3=round(body.volume(), 2), pieces=len(body.decompose()), rado_core=os.path.basename(f), slot=slot,
                   # centrelines for build_radicular.py (the radicular artery runs along the root, Cramer Fig. 2-4)
                   paths=dict(trunk=np.round(trunk, 4).tolist(), rootlets=[np.round(q, 4).tolist() for q in rootlet_paths],
                              exit=np.round(E, 4).tolist(), exit_dir=np.round(dE, 4).tolist(), radius=ROOT_R[kind],
                              rootlet_radius=ROOTLET_R))
        report["roots"].append(rec)
        print("  %-3s %-5s %-7s segment s %.0f-%.0f, exit s %.0f, trunk %.0f mm; gaps cord %.2f sac %.2f mm; %d piece(s)" % (
            nerve, side, kind, s_lo, s_hi, rec["exit_s"], rec["trunk_mm"], rec["min_gap_to_cord_mm"], rec["min_gap_to_sac_mm"], rec["pieces"]), flush=True)
    if a.spec_only:
        json.dump(report, open(os.path.join(a.out, "build_roots.json"), "w"), indent=1)
        return
    # RADO's bodies around the roots
    for f in sorted(glob.glob(os.path.join(a.set, "*.STL"))):
        stem = os.path.basename(f)[len(PREFIX):-4]
        pipe = mk.pipe_of(os.path.basename(f)[:-4])
        if any(k in stem for k in ROOTLETS):
            report["dropped"].append(stem)
            continue
        if any(k in stem for k in RADICULAR):
            continue                                       # kept whole: segmental artery to cord, through the sleeve (connect_vessels.py)
        if any(k in stem for k in CANAL_ARCS):
            report["dropped"].append(stem + ": RADO's arc between canal vessels; connect_vessels.py rebuilds it on the new canal")
            continue
        if pipe == "root" and any(k in stem for k in list(CORE.values()) + list(SHEATH.values())):
            cutter, why = sac, "root: cut at the new sac wall (the new root runs 0.6 mm past it, so they overlap outside the CSF)"
        elif any(k in stem for k in CUT_AT_SAC):
            cutter, why = sac, "coat/sleeve: cut at the new sac"
        elif pipe == "blood" and "__extended_up4" not in stem:
            cutter, why = dura_out, "vessel: cut at the new dura"
        else:
            continue
        M, _tol = mk.load_manifold(f)
        bb = np.array(M.bounding_box())
        M2 = M - cutter
        v0, v1 = M.volume(), M2.volume()
        if v1 < 1e-3:
            report["dropped"].append(stem)
            continue
        mk.write_stl(os.path.join(a.out, os.path.basename(f)), mk.manifold_tri(M2), b"src/extend/build_roots.py")
        report["rado_cut"][stem] = dict(rule=why, volume_in=round(v0, 2), volume_out=round(v1, 2), pieces=len(M2.decompose()))
    report["ventral_joins"] = join_branches(a.out)
    json.dump(report, open(os.path.join(a.out, "build_roots.json"), "w"), indent=1)
    cut = report["rado_cut"]
    print("RADO bodies cut: %d (%.1f of %.1f mm3 kept); dropped %d; %.0f s -> %s" % (
        len(cut), sum(c["volume_out"] for c in cut.values()), sum(c["volume_in"] for c in cut.values()), len(report["dropped"]),
        time.time() - t0, a.out))


if __name__ == "__main__":
    main()
