"""Join each radicular vessel to its segmental artery where they pass closest, and cut its tail beyond.

    src/extend/.venv/bin/python src/extend/join_radicular.py [--set DIR]     # DIR: the assembled set, edited in place

RADO's radicular vessels (AprilDorsalRootsBloodParallel_*, one along each dorsal root) run from the root entry,
5-9 mm from the cord axis, out to 38-44 mm, and touch no other vessel: their outer ends met RADO's vessels running
between levels beside the transverse processes, which prune_vessels.py drops as having no textbook counterpart.
In Cramer (p. 32, Fig. 2-4) the segmental artery's spinal branch reaches the roots at the intervertebral foramen
and the radicular arteries run from it along the roots to the cord. Each radicular vessel passes 0.4-2.0 mm from
its own segmental artery (RADO's connection* bodies, whose tips end at the spinal nerve) at |u| 31-36 mm. There it
is joined to the artery by a tube of its own radius (the shortest within SEARCH_MM of that closest approach
that the partition leaves whole: nerve, ganglion and chain outrank blood, so where the artery's tip lies against
the nerve a bridge may lose a notch, but never be cut through), and its tail beyond the junction (1.4-11.7 mm, ending in soft
tissue) is cut away, so aorta, segmental artery and radicular artery form one tree. A join longer than
MAX_GAP_MM, or one that would pass through a nerve, a ganglion or the sympathetic chain, is not made: that vessel
is left as it is and reported. Runs after prune_vessels.py; decisions go to join_radicular.json.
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

PREFIX = "T8-10 - "
RADICULAR = "AprilDorsalRootsBloodParallel"
SEGMENTAL = "connection"
HIGHER = ("grey", "white", "drg", "sympathetic", "root")
MAX_GAP_MM = 6.0                 # T10 right (R-4): a sympathetic ramus crosses RADO's vessel at |u| 30, so prune keeps it to there, 5.3 mm short
MAX_CROSSING_MM3 = 0.05          # a notch where it grazes a nerve: the partition leaves the rest of it whole
SEARCH_MM = 7.0
REFINE_MM = 0.15
MAX_TRIES = 1600


def cloud(M):
    """The surface's points at <= REFINE_MM spacing: RADO's vessel tubes have edges up to 4.4 mm along the tube, and
    a sparse ring of vertices has its widest spread across the tube, not along it."""
    return np.unique(mk.manifold_tri(M.refine_to_length(REFINE_MM)).reshape(-1, 3).round(5), axis=0)


def axis_at(X, P, reach=1.5):
    Q = X[np.linalg.norm(X - P, axis=1) < reach]
    return np.linalg.svd(Q - Q.mean(0), full_matrices=False)[2][0]


def centre_at(X, P, ax, reach):
    """Centre of a tube near its surface point P: the mean of its vertices in a thin slab across the axis."""
    m = (np.abs((X - P) @ ax) < 0.3) & (np.linalg.norm(X - P, axis=1) < reach)
    return X[m].mean(0)


def capsule(A, B, r, n=24):
    d = B - A
    L = float(np.linalg.norm(d))
    z = d / L
    x = np.cross(z, [1.0, 0, 0] if abs(z[0]) < 0.9 else [0, 1.0, 0]); x /= np.linalg.norm(x)
    y = np.cross(z, x)
    cyl = m3.Manifold.cylinder(L, r, r, n).transform(np.column_stack([x, y, z, A]).tolist())
    return cyl + m3.Manifold.sphere(r, n).translate(A.tolist()) + m3.Manifold.sphere(r, n).translate(B.tolist())


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    a = ap.parse_args()
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    H = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if mk.pipe_of(os.path.basename(f)[:-4]) in HIGHER],
                                  m3.OpType.Add)
    arteries = {}
    for f in files:
        if os.path.basename(f)[len(PREFIX):].startswith(SEGMENTAL):
            Ma = mk.load_manifold(f)[0]
            arteries[os.path.basename(f)[len(PREFIX):-4]] = (Ma, cloud(Ma))
    report = {}
    for f in files:
        name = os.path.basename(f)[len(PREFIX):-4]
        if not name.startswith(RADICULAR) or "_link-" in name:          # connect_vessels.py's feet and joins
            continue
        M = mk.load_manifold(f)[0]
        X = cloud(M)
        p, t, eu, ev = frame.at(frame.s_of(X))
        medial = X[np.abs(((X - p) * eu).sum(1)).argmin()]          # the end at the root entry
        best = None
        for an, (Ma, Xa) in arteries.items():
            d, i = cKDTree(Xa).query(X)
            k = int(d.argmin())
            if best is None or d[k] < best[0]:
                best = (float(d[k]), an, X[k], Xa[i[k]])
        gap, an, Pv, Pa = best
        if gap > MAX_GAP_MM:
            report[name] = dict(joined=False, why="nearest segmental artery %s is %.1f mm away" % (an, gap))
            print("  %-40s left as it is: %s" % (name, report[name]["why"]))
            continue
        Ma, Xa = arteries[an]
        r_v = 2 * M.volume() / M.surface_area()
        r_a = 2 * Ma.volume() / Ma.surface_area()
        # the shortest bridge near the closest approach that the partition leaves in one piece (nerve, ganglion and
        # chain outrank blood: a bridge may lose a notch where it grazes one, never be cut through). Candidates:
        # points on either vessel within SEARCH_MM of the closest approach, tried shortest first.
        Hl = H ^ m3.Manifold.cube([16.0, 16.0, 16.0], True).translate(Pv.tolist())
        cv_pts = X[np.linalg.norm(X - Pv, axis=1) < SEARCH_MM]
        ca_pts = Xa[np.linalg.norm(Xa - Pa, axis=1) < SEARCH_MM]
        cv_pts = cv_pts[::max(1, len(cv_pts) // 40)]
        ca_pts = ca_pts[::max(1, len(ca_pts) // 40)]
        Cvs = []
        for P_ in cv_pts:
            ax_ = axis_at(X, P_)
            Cvs.append((centre_at(X, P_, ax_, 2 * r_v + 0.3), ax_))
        Cas = [centre_at(Xa, P_, axis_at(Xa, P_, 2.5), 2 * r_a + 0.3) for P_ in ca_pts]
        pairs = sorted(((float(np.linalg.norm(ca - cv)), i, j) for i, (cv, _) in enumerate(Cvs) for j, ca in enumerate(Cas)))
        chosen, crossing, tried = None, None, 0
        for L_, i, j in pairs[:MAX_TRIES]:
            tried += 1
            b_ = capsule(Cvs[i][0], Cas[j], r_v)
            crossing = (b_ ^ Hl).volume()
            if crossing > MAX_CROSSING_MM3:
                continue
            left = [c for c in (b_ - Hl).decompose() if c.volume() > 1e-4]   # what the partition will leave of it
            if len(left) == 1 and left[0].volume() > 0.85 * b_.volume():      # notched at most, never cut through
                chosen = (i, j, b_)
                break
        if chosen is None:
            report[name] = dict(joined=False, why="no bridge to %s within %.0f mm of their closest approach (%.1f mm) survives the partition whole (%d tried)" % (an, SEARCH_MM, gap, tried))
            print("  %-40s left as it is: %s" % (name, report[name]["why"]))
            continue
        i, j, bridge = chosen
        Cv, tv, Ca = Cvs[i][0], Cvs[i][1], Cas[j]
        tv = tv if (Cv - medial) @ tv > 0 else -tv                    # pointing along the tail
        kept = M.trim_by_plane((-tv).tolist(), float(-(tv @ Cv)))     # the side of the junction toward the root
        pieces = kept.decompose()
        near = [c for c in pieces if cKDTree(mk.manifold_tri(c).reshape(-1, 3)).query(medial)[0] < 0.5]
        if not near:
            report[name] = dict(joined=False, why="cutting at the junction lost the root end")
            print("  %-40s left as it is: %s" % (name, report[name]["why"]))
            continue
        out = near[0] + bridge
        tail = M.volume() - near[0].volume()
        os.remove(f)                                                  # a symlink into a build directory: write a real file
        mk.write_stl(f, mk.manifold_tri(out), b"src/extend/join_radicular.py")
        report[name] = dict(joined=True, artery=an, gap_mm=round(gap, 2), bridge_mm=round(float(np.linalg.norm(Ca - Cv)), 2),
                            tail_cut_mm3=round(tail, 3), radius_mm=round(r_v, 3))
        print("  %-40s joined to %-20s across %.1f mm (bridge %.1f mm), tail of %.2f mm3 cut"
              % (name, an, gap, report[name]["bridge_mm"], tail))
    json.dump(report, open(os.path.join(a.set, "join_radicular.json"), "w"), indent=1)
    print("radicular: %d joined to their segmental artery, %d left as they are"
          % (sum(r["joined"] for r in report.values()), sum(not r["joined"] for r in report.values())))


if __name__ == "__main__":
    main()
