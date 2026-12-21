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
            pieces = []
            clear = []
            rootlet_paths = []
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
                    if 0.05 < q < 0.97:
                        clear.append((r_q - r_c - ROOTLET_R, rs(s_q, th_q) - r_q - ROOTLET_R))
                pieces.append(("rootlet%d" % k, tube_along(np.array(pts), np.array(rad_), n=20)))
                rootlet_paths.append(np.array(pts))
            # the short root: from the confluence to RADO's root at the sac wall, arriving coaxial with it
            # slightly inside the sac wall so the root crosses the wall straight inside its CSF sleeve
            from scipy.interpolate import CubicHermiteSpline
            P_in = E - 1.2 * dE
            P_end = E + EXIT_OVERLAP_MM * dE
            tin = C - cp(sC + 1.0, thC, rC)
            tin /= np.linalg.norm(tin)
            Lr = np.linalg.norm(P_in - C)
            herm = CubicHermiteSpline([0.0, 1.0], np.array([C - 1.0 * tin, P_in]), np.array([tin * (Lr + 1.0), dE * (Lr + 1.0)]))
            trunk_curve = herm(np.linspace(0, 1, max(12, int((Lr + 1.0) / 0.15))))
            n_exit = max(10, int(np.linalg.norm(P_end - P_in) / 0.15))
            trunk_exit = np.linspace(P_in, P_end, n_exit)[1:]
            trunk = np.vstack([trunk_curve, trunk_exit])
            trunk_in = trunk
            rad = np.full(len(trunk), ROOT_R[kind])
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
    json.dump(report, open(os.path.join(a.out, "build_roots.json"), "w"), indent=1)
    cut = report["rado_cut"]
    print("RADO bodies cut: %d (%.1f of %.1f mm3 kept); dropped %d; %.0f s -> %s" % (
        len(cut), sum(c["volume_out"] for c in cut.values()), sum(c["volume_in"] for c in cut.values()), len(report["dropped"]),
        time.time() - t0, a.out))


if __name__ == "__main__":
    main()
