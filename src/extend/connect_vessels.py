"""Close the vascular tree: every vessel in the canal joins the aorta.

    src/extend/.venv/bin/python src/extend/connect_vessels.py [--set DIR] [--canal DIR]   # DIR: assembled set, edited in place

Through v15 every vessel inside the canal floated: the 6 on the cord and the 5-7 in the epidural fat touched nothing
that led to the aorta, though the vasculature must be one closed tree. The textbook tree
(Cramer & Darby, 3rd ed.):
  - p. 48-49: each segmental (posterior intercostal) artery sends a spinal branch into the intervertebral foramen;
    its neural branch runs with the spinal nerve and divides into the radicular arteries of the roots;
  - p. 87-89: radiculomedullary arteries run along the roots to the spinal arteries on the cord; the pial plexus
    (vasa corona) is "an interconnecting plexus ... encircling the spinal cord";
  - p. 46: the internal vertebral venous plexus is about four interconnected longitudinal channels; transverse veins
    join them, and intervertebral veins leave through the foramina.
RADO models all of these as "blood" and has the pieces: segmental arteries (connection*), radicular vessels
(AprilDorsalRootsBloodParallel_*, kept whole by build_roots.py and joined to their segmental artery by
join_radicular.py), longitudinal vessels on the cord and in the fat (re-placed on the new canal by build_canal.py),
and short arcs between them, which were placed for RADO's canal and no longer meet its vessels. Here:
  1. corona: at each level one ring around the cord through the centres of all the cord vessels, at the level
     nearest RADO's own arcs where no root or rootlet lies in its way (the cord vessels run the whole canal, so one
     ring per level joins them all);
  2. epidural ring: at each level, mid-body as RADO's arcs, one ring through the centres of the epidural vessels at
     their depth in the fat;
  3. each radicular vessel's inner end is joined to the cord vessel it reaches (RADO left gaps of 0.02-0.09 mm);
  4. each radicular vessel is joined to the nearest epidural vessel by a short tube where they pass closest
     (the intervertebral vein's place), when one that the partition leaves whole exists.
Every new tube has the canal vessels' own radius. A ring or join that would be cut by a root, a ganglion or the
chain (they outrank blood) or that would cut bone is moved, or not made and reported. Decisions go to
connect_vessels.json; vessel_tree.py (studies/normal_spine/quality) checks the result.
"""
import argparse
import glob
import json
import os
import sys

import manifold3d as m3
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402
import join_radicular as jr  # noqa: E402
from build_roots import tube_along as br_tube  # noqa: E402
from scipy.interpolate import CubicHermiteSpline  # noqa: E402

PREFIX = "T8-10 - "
CORD_VESSELS = "neuro_blood_next_to_WM-1__extended_up4"
EPIDURAL_VESSELS = "neuro_blood_in_fat-1__extended_up4"
RADICULAR = "AprilDorsalRootsBloodParallel"
HIGHER = ("grey", "white", "drg", "sympathetic", "root")
CUTTERS = ("drg", "sympathetic", "root")      # a vessel they cross is cut in two; the cord only trims a vessel lying on it
# RADO's arcs between the canal vessels, centre s per level in the mapped set (rado_bridges.py): the cord arcs
# (April4Blood_in_Fat_bri) and the epidural arcs (neuro_0A_blood_bri_a). The rings go to the nearest clear level.
CORONA_S = (40.7, 68.7, 97.2, 115.1, 141.1, 166.3)
EPIDURAL_S = (42.0, 68.7, 97.2, 116.1, 142.1, 167.4)
SEARCH_S_MM = 8.0
N_RING = 240
N_ARC = 48
# new bodies take RADO's own names for these vessels, so the tissue map reads them as blood
CORONA_NAME = "April4Blood_in_Fat_bri-corona-L%d-%d"
EPIDURAL_NAME = "neuro_0A_blood_bri_a-ring-L%d-%d"
LINK_NAME = RADICULAR + "_link-%s-%s"              # a radicular vessel's foot on the cord, its join to an epidural vessel
OWN = ("April4Blood_in_Fat_bri-corona-", "neuro_0A_blood_bri_a-ring-", RADICULAR + "_link-")
N_AROUND = 16
CLEAR_MM = 0.03                  # margin to roots, ganglia, chain and bone when testing a ring
FOOT_REACH_MM = 5.0              # a radicular vessel's foot may start this far back from its tip


def frame_rows(frame, s):
    p, t, eu, ev = [w[0] for w in frame.at(np.array([s]))]
    return p, t, eu, ev


def section_loops(M, frame, s):
    """Cross-section loops of M in the canal section at s, in (u, v)."""
    p, t, eu, ev = frame_rows(frame, s)
    R = np.array([eu, ev, t])                                        # rows: new x, y, z
    A = np.c_[R, -R @ p]                                             # world -> (u, v, along)
    loops = M.transform(A.tolist()).slice(0.0).to_polygons()
    return [np.asarray(L) for L in loops if len(L) >= 3]


def ring_mesh(P, t, r, n=N_AROUND):
    """Closed tube of radius r around the closed planar loop P (N, 3) lying in the plane with normal t."""
    N = len(P)
    T = np.roll(P, -1, axis=0) - np.roll(P, 1, axis=0)
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    nrm = np.cross(T, t)
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    phi = 2 * np.pi * np.arange(n) / n
    V = (P[:, None, :] + r * (np.cos(phi)[None, :, None] * nrm[:, None, :] + np.sin(phi)[None, :, None] * t[None, None, :])).reshape(-1, 3)
    F = []
    for i in range(N):
        i2 = (i + 1) % N
        for j in range(n):
            j2 = (j + 1) % n
            a, b, c, d = i * n + j, i * n + j2, i2 * n + j2, i2 * n + j
            F += [(a, b, c), (a, c, d)]
    F = np.array(F)
    tri = V[F]
    signed = np.einsum("ij,ij->i", tri[:, 0], np.cross(tri[:, 1], tri[:, 2])).sum() / 6.0
    if signed < 0:                                                  # inward winding: flip so the normals face out
        F = F[:, ::-1]
    M = mk.manifold(V, F)
    assert M.status() == m3.Error.NoError and M.volume() > 0, "ring tube is not a closed solid"
    return M


def arc_mesh(P, t, r, n=N_AROUND):
    """Closed tube of radius r along the open planar path P (N, 3) in the plane with normal t, flat end caps."""
    N = len(P)
    T = np.gradient(P, axis=0)
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    nrm = np.cross(T, t)
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    phi = 2 * np.pi * np.arange(n) / n
    V = (P[:, None, :] + r * (np.cos(phi)[None, :, None] * nrm[:, None, :] + np.sin(phi)[None, :, None] * t[None, None, :])).reshape(-1, 3)
    c0, c1 = len(V), len(V) + 1
    V = np.vstack([V, P[0], P[-1]])
    F = []
    for i in range(N - 1):
        for j in range(n):
            j2 = (j + 1) % n
            a, b, c, d = i * n + j, i * n + j2, (i + 1) * n + j2, (i + 1) * n + j
            F += [(a, b, c), (a, c, d)]
    for j in range(n):
        j2 = (j + 1) % n
        F.append((c0, j2, j))
        F.append((c1, (N - 1) * n + j, (N - 1) * n + j2))
    F = np.array(F)
    tri = V[F]
    if np.einsum("ij,ij->i", tri[:, 0], np.cross(tri[:, 1], tri[:, 2])).sum() < 0:
        F = F[:, ::-1]
    M = mk.manifold(V, F)
    assert M.status() == m3.Error.NoError and M.volume() > 0, "arc tube is not a closed solid"
    return M


def ring_through(nodes, base_r, th):
    """Radius at angles th of a loop that passes through nodes (u, v) and between them keeps the offset from the
    base surface (base_r: callable angle -> radius) interpolated linearly in angle, periodic."""
    a = np.arctan2(nodes[:, 1], nodes[:, 0])
    off = np.hypot(nodes[:, 0], nodes[:, 1]) - np.array([base_r(x) for x in a])
    o = np.argsort(a)
    a, off = a[o], off[o]
    a2 = np.r_[a[-1] - 2 * np.pi, a, a[0] + 2 * np.pi]
    o2 = np.r_[off[-1], off, off[0]]
    return np.array([base_r(x) for x in th]) + np.interp(th, a2, o2)


def ring_through_fraction(nodes, inner_r, outer_r, th):
    """As ring_through, but between two surfaces: each node's depth fraction across the layer is interpolated."""
    a = np.arctan2(nodes[:, 1], nodes[:, 0])
    rn = np.hypot(nodes[:, 0], nodes[:, 1])
    ri, ro = np.array([inner_r(x) for x in a]), np.array([outer_r(x) for x in a])
    f = (rn - ri) / np.maximum(ro - ri, 1e-6)
    o = np.argsort(a)
    a, f = a[o], f[o]
    a2 = np.r_[a[-1] - 2 * np.pi, a, a[0] + 2 * np.pi]
    f2 = np.r_[f[-1], f, f[0]]
    RI, RO = np.array([inner_r(x) for x in th]), np.array([outer_r(x) for x in th])
    return RI + np.interp(th, a2, f2) * (RO - RI), RO - RI


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    ap.add_argument("--canal", default=os.path.join(g, "normal_t6_t11_canal"))
    ap.add_argument("--dry", action="store_true", help="report only, write nothing")
    a = ap.parse_args()
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    Z = np.load(os.path.join(a.canal, "sections.npz"))
    S = Z["s"]
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    stale = [f for f in files if os.path.basename(f)[len(PREFIX):].startswith(OWN)]
    if not a.dry:
        for f in stale:
            os.remove(f)                                            # a previous run's rings and links
    files = [f for f in files if f not in stale]
    pipe = {f: mk.pipe_of(os.path.basename(f)[:-4]) for f in files}
    H = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if pipe[f] in HIGHER], m3.OpType.Add)
    cutters = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if pipe[f] in CUTTERS], m3.OpType.Add)
    cord = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if pipe[f] in ("grey", "white")], m3.OpType.Add)
    bone = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if pipe[f] in ("vertebra", "disc")], m3.OpType.Add)
    Hb = H + bone
    block = cutters + bone
    sleeves = [mk.load_manifold(f)[0] for f in files if pipe[f] in ("dura", "csf") and "__extended_up4" not in f]
    block_epi = block + m3.Manifold.batch_boolean(sleeves, m3.OpType.Add) if sleeves else block
    cord_v = mk.load_manifold(os.path.join(a.set, PREFIX + CORD_VESSELS + ".STL"))[0]
    epi_f = os.path.join(a.set, PREFIX + EPIDURAL_VESSELS + ".STL")
    epi_v = mk.load_manifold(epi_f)[0] if os.path.exists(epi_f) else None
    r_tube = 2 * cord_v.decompose()[0].volume() / cord_v.decompose()[0].surface_area()
    report = dict(tube_radius_mm=round(r_tube, 3), corona=[], epidural_rings=[], radicular_to_cord=[], radicular_to_epidural=[])
    new = {}

    def contour_r(key, j):
        C = Z[key][j]
        return lambda th: bc.ray_r(C, th)

    def arcs_at(kind, j):
        """the arcs between angularly neighbouring vessels in section j: list of (index, P (N,3), t, layer min)"""
        s = float(S[j])
        p, t, eu, ev = frame_rows(frame, s)
        src = cord_v if kind == "corona" else epi_v
        nodes = np.array([L.mean(0) for L in section_loops(src, frame, s)])
        if len(nodes) < 2:
            return []
        ang = np.arctan2(nodes[:, 1], nodes[:, 0])
        o = np.argsort(ang)
        nodes, ang = nodes[o], ang[o]
        out = []
        for k in range(len(nodes)):
            a_, b_ = ang[k], ang[(k + 1) % len(nodes)]
            if k == len(nodes) - 1:
                b_ += 2 * np.pi
            th = np.linspace(a_, b_, N_ARC)
            thw = np.angle(np.exp(1j * th))
            if kind == "corona":
                r = ring_through(nodes, contour_r("cord", j), thw)
                thick = None
            else:
                r, thick = ring_through_fraction(nodes, contour_r("dura_outer", j), contour_r("epidural_outer", j), thw)
            P = p + (r * np.cos(thw))[:, None] * eu + (r * np.sin(thw))[:, None] * ev
            out.append((k, P, t, None if thick is None else float(thick.min()), np.degrees([a_, b_])))
        return out

    def clear(kind, P, t, thick):
        arc = arc_mesh(P, t, r_tube)
        probe = arc_mesh(P, t, r_tube + CLEAR_MM)
        lo, hi = P.min(0) - 2, P.max(0) + 2
        box = m3.Manifold.cube((hi - lo).tolist()).translate(lo.tolist())
        hit = (probe ^ ((block if kind == "corona" else block_epi) ^ box)).volume()
        ok = hit < 1e-6
        if ok and kind == "corona":
            left = [c for c in (arc - (cord ^ box)).decompose() if c.volume() > 1e-4]     # what the cord leaves of it
            ok = len(left) == 1 and left[0].volume() > 0.4 * arc.volume()
        if ok and thick is not None:
            ok = thick > 2 * r_tube
        return arc, ok, hit

    for kind, levels, key, NAME in (("corona", CORONA_S, "corona", CORONA_NAME), ("epidural", EPIDURAL_S, "epidural_rings", EPIDURAL_NAME)):
        if kind == "epidural" and epi_v is None:
            continue
        for lv, s0 in enumerate(levels):
            js = np.nonzero(np.abs(S - s0) <= SEARCH_S_MM)[0]
            js = js[np.argsort(np.abs(S[js] - s0))]
            n_arcs = len(arcs_at(kind, js[0]))
            done = {}
            for j in js:
                if len(done) == n_arcs:
                    break
                for k, P, t, thick, span in arcs_at(kind, j):
                    if k in done:
                        continue
                    arc, ok, hit = clear(kind, P, t, thick)
                    if ok:
                        done[k] = (arc, float(S[j]), span)
            for k, (arc, s_k, span) in sorted(done.items()):
                new[NAME % (lv + 1, k + 1)] = arc
            rec = dict(rado_s=s0, arcs=n_arcs, made=len(done), placed={k + 1: dict(s=round(v[1], 1), deg=[round(x) for x in v[2]]) for k, v in sorted(done.items())},
                       missing=[k + 1 for k in range(n_arcs) if k not in done])
            report[key].append(rec)
            print("  %-8s arcs near s %5.1f: %d of %d made%s" % (kind, s0, len(done), n_arcs,
                  "" if len(done) == n_arcs else ", missing %s" % rec["missing"]), flush=True)

    # radicular vessels: inner end onto the cord vessel; a join to the nearest epidural vessel
    epi_parts = epi_v.decompose() if epi_v is not None else []
    epi_cloud = [jr.cloud(c) for c in epi_parts]
    cord_parts = cord_v.decompose()
    cord_cloud = [jr.cloud(c) for c in cord_parts]
    for f in files:
        name = os.path.basename(f)[len(PREFIX):-4]
        if not name.startswith(RADICULAR) or "_link-" in name:
            continue
        tag = name.split("_", 1)[1]
        M = mk.load_manifold(f)[0]
        X = jr.cloud(M)
        r_v = 2 * M.volume() / M.surface_area()
        p, t, eu, ev = frame.at(frame.s_of(X))
        rr = np.hypot(((X - p) * eu).sum(1), ((X - p) * ev).sum(1))
        tip = X[rr.argmin()]
        d = [cKDTree(c).query(tip)[0] for c in cord_cloud]
        k = int(np.argmin(d))
        if d[k] > 0.02:                                               # not already in it
            # the shortest short tube from the vessel's last FOOT_REACH_MM to the cord vessel that no rootlet crosses
            Xa = cord_cloud[k]
            cv_ = X[np.linalg.norm(X - tip, axis=1) < FOOT_REACH_MM][::3]
            ca_ = Xa[np.linalg.norm(Xa - tip, axis=1) < FOOT_REACH_MM + 1.0][::3]
            Cvs = [jr.centre_at(X, q, jr.axis_at(X, q), 2 * r_v + 0.3) for q in cv_]
            Cas = [jr.centre_at(Xa, q, jr.axis_at(Xa, q, 2.5), 2 * r_tube + 0.3) for q in ca_]
            pairs = sorted((float(np.linalg.norm(B - A)), i, j) for i, A in enumerate(Cvs) for j, B in enumerate(Cas))
            Cl = cutters ^ m3.Manifold.cube([12.0, 12.0, 12.0], True).translate(tip.tolist())
            cap, blocked, L_ = None, None, None
            for L_, i, j in pairs[:jr.MAX_TRIES]:
                b_ = jr.capsule(Cvs[i], Cas[j], min(r_v, r_tube))
                blocked = (b_ ^ Cl).volume()
                if blocked > jr.MAX_CROSSING_MM3:
                    continue
                # a rootlet may graze it (as the vessel's own tip, trimmed by prune_vessels.py, lies against one), but
                # the partition must leave it in one piece, as join_radicular.py requires of its bridges
                left = [c for c in (b_ - Cl).decompose() if c.volume() > 1e-4]
                if len(left) == 1 and left[0].volume() > 0.85 * b_.volume():
                    cap = b_
                    break
            if cap is not None:
                new[LINK_NAME % ("foot", tag)] = cap
            report["radicular_to_cord"].append(dict(vessel=name, gap_mm=round(float(d[k]), 3), joined=cap is not None,
                                                    foot_mm=None if cap is None else round(L_, 2)))
            if cap is None:
                print("  %-40s no clear foot on the cord vessel (gap %.2f mm)" % (name, d[k]), flush=True)
        else:
            report["radicular_to_cord"].append(dict(vessel=name, gap_mm=round(float(d[k]), 3), joined=True))
        if not epi_parts:
            continue
        # nearest epidural vessel: the shortest tube between them that the partition leaves whole and that cuts
        # neither bone nor a root sleeve
        best = None
        for c, Xa in zip(epi_parts, epi_cloud):
            dd, ii = cKDTree(Xa).query(X)
            i0 = int(dd.argmin())
            if best is None or dd[i0] < best[0]:
                best = (float(dd[i0]), X[i0], Xa[ii[i0]], Xa)
        gap, Pv, Pa, Xa = best
        # a branch as Cramer draws them (Fig. 2-4, 3-15): it leaves the radicular artery at about 45 degrees in the
        # direction of flow (toward the cord), curves, and runs into the epidural vessel along that vessel's course;
        # it may cross the root sleeve's dura (the artery itself runs in it), never bone, a root or a ganglion
        Hl = block ^ m3.Manifold.cube([16.0, 16.0, 16.0], True).translate(Pv.tolist())
        cv = X[np.linalg.norm(X - Pv, axis=1) < jr.SEARCH_MM][::4]
        ca = Xa[np.linalg.norm(Xa - Pa, axis=1) < jr.SEARCH_MM][::4]
        Cvs = [(jr.centre_at(X, q, jr.axis_at(X, q), 2 * r_v + 0.3), jr.axis_at(X, q)) for q in cv]
        Cas = [(jr.centre_at(Xa, q, jr.axis_at(Xa, q, 2.5), 2 * r_tube + 0.3), jr.axis_at(Xa, q, 2.5)) for q in ca]
        flow_to = tip                                                # the artery flows toward the cord
        pairs = sorted((float(np.linalg.norm(B[0] - A[0])), i, j) for i, A in enumerate(Cvs) for j, B in enumerate(Cas))
        chosen = None
        for L_, i, j in pairs[:jr.MAX_TRIES]:
            (A, ta), (B, tb) = Cvs[i], Cas[j]
            ta = ta if ta @ (flow_to - A) > 0 else -ta
            d = (B - A) / max(np.linalg.norm(B - A), 1e-9)
            t0 = ta + d
            t0 /= max(np.linalg.norm(t0), 1e-9)                      # ~45 degrees off the parent, toward the target
            tb = tb if tb @ d > 0 else -tb
            Lh = max(L_, 1e-3)
            curve = CubicHermiteSpline([0.0, 1.0], np.array([A, B]), np.array([t0 * Lh, tb * Lh]))(np.linspace(0, 1, max(8, int(Lh / 0.15))))
            b_ = br_tube(curve, np.full(len(curve), min(r_v, r_tube)))
            if (b_ ^ Hl).volume() < 1e-6:
                chosen = (L_, b_)
                break
        if chosen is None:
            report["radicular_to_epidural"].append(dict(vessel=name, gap_mm=round(gap, 2), joined=False))
            print("  %-40s no clear join to an epidural vessel (closest %.2f mm)" % (name, gap), flush=True)
            continue
        new[LINK_NAME % ("iv", tag)] = chosen[1]
        report["radicular_to_epidural"].append(dict(vessel=name, gap_mm=round(gap, 2), join_mm=round(chosen[0], 2), joined=True))
        print("  %-40s joined to an epidural vessel: closest %.2f mm, tube %.2f mm" % (name, gap, chosen[0]), flush=True)

    if not a.dry:
        for n, Mn in new.items():
            mk.write_stl(os.path.join(a.set, PREFIX + n + ".STL"), mk.manifold_tri(Mn), b"src/extend/connect_vessels.py")
        json.dump(report, open(os.path.join(a.set, "connect_vessels.json"), "w"), indent=1)
    print("connect: corona arcs %d of %d, epidural arcs %d of %d, radicular feet %d of %d, intervertebral joins %d of %d%s"
          % (sum(r["made"] for r in report["corona"]), sum(r["arcs"] for r in report["corona"]),
             sum(r["made"] for r in report["epidural_rings"]), sum(r["arcs"] for r in report["epidural_rings"]),
             sum(r["joined"] for r in report["radicular_to_cord"]), len(report["radicular_to_cord"]),
             sum(r["joined"] for r in report["radicular_to_epidural"]), len(report["radicular_to_epidural"]), " (dry run)" if a.dry else ""))


if __name__ == "__main__":
    main()
