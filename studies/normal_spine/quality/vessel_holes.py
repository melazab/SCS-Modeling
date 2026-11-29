"""Where the vessels were, which tissue is there now: no vessel may leave a hole once the vasculature is removed.

    src/extend/.venv/bin/python studies/normal_spine/quality/vessel_holes.py REMOVED_VESSELS_DIR SET_DIR [--h 0.12]

REMOVED_VESSELS_DIR holds the vessel STLs of the last build that had them (v16b), SET_DIR the set without them (a
preview or the conformal set). Every vessel is filled with points on an h grid; each point is labelled with the tissue
body of SET_DIR that contains it (first in conform.py's priority order). A point no tissue contains is either outside
the modelled tissues (paravertebral soft tissue, which the solver supplies) or a hole: it is a hole when its empty
region does not reach the edge of a box 4 mm around the vessel (it is enclosed by tissue).
Pass: no hole voxel.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy import ndimage as ndi

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
sys.path.insert(0, os.path.join(ROOT, "fem/scripts"))
import meshkit as mk  # noqa: E402
from inside import InsideTester  # noqa: E402

PRIORITY = "grey,white,drg,sympathetic,root,blood,csf,dura,epidural,disc,vertebra".split(",")
GROUPS = (("aorta", "Thoracic_aorta"), ("segmental artery", "connection"), ("radicular artery", "AprilDorsalRootsBloodParallel_T"),
          ("radicular links", "AprilDorsalRootsBloodParallel_link"), ("cord vessel", "neuro_blood_next_to_WM"),
          ("cord arc", "April4Blood_in_Fat_bri"), ("epidural vessel", "neuro_blood_in_fat"), ("epidural arc", "neuro_0A_blood_bri_a"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("removed")
    ap.add_argument("set")
    ap.add_argument("--h", type=float, default=0.12)
    ap.add_argument("--gap", type=float, default=0.02, help="empty points with tissue this close (mm, along an axis) are interface seams")
    a = ap.parse_args()
    testers = []
    for f in sorted(glob.glob(os.path.join(a.set, "*.STL"))):
        p = mk.pipe_of(os.path.basename(f)[:-4])
        if p in PRIORITY:
            V, T = mk.weld(mk.read_tri(f), 0)
            testers.append((PRIORITY.index(p), p, InsideTester(V, T), np.r_[V.min(0), V.max(0)]))
    testers.sort(key=lambda q: q[0])
    report, holes_total = {}, 0
    allbb = np.array([q[3] for q in testers])
    lo_all, hi_all = allbb[:, :3].min(0), allbb[:, 3:].max(0)

    def tissue_at(P):
        lab = np.full(len(P), "", dtype=object)
        for pri, p, tst, bb in testers:
            m = (lab == "") & np.all(P >= bb[:3] - 1e-6, axis=1) & np.all(P <= bb[3:] + 1e-6, axis=1)
            if m.any():
                lab[np.nonzero(m)[0][tst(P[m])]] = p
        return lab

    DIRS = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    for f in sorted(glob.glob(os.path.join(a.removed, "*.STL"))):
        stem = os.path.basename(f)[8:-4]
        group = next((g for g, k in GROUPS if stem.startswith(k)), "other")
        V, T = mk.weld(mk.read_tri(f), 0)
        lo, hi = V.min(0), V.max(0)
        hh = a.h if group != "aorta" else 0.6                       # the aorta is large and outside the column
        n = np.ceil((hi - lo) / hh).astype(int) + 1
        g = np.stack(np.meshgrid(*[lo[k] + hh * (np.arange(n[k]) + 0.5) for k in range(3)], indexing="ij"), -1).reshape(-1, 3)
        g = g[InsideTester(V, T)(g)]                                # points inside the former vessel only
        if not len(g):
            continue
        label = tissue_at(g)
        empty = label == ""
        holes = 0
        if empty.any() and group not in ("aorta",):
            # enclosed when tissue lies within 4 mm in all six axis directions (no way out to the outside)
            E = g[empty]
            blocked = np.ones(len(E), bool)
            for d in DIRS:
                hit = np.zeros(len(E), bool)
                for step in np.arange(0.15, 4.0, 0.15):
                    Q = E + step * d
                    hit |= tissue_at(Q) != ""
                blocked &= hit
            # A conformal set's neighbours share each interface but keep their own triangulations, so a sample can
            # land in the micron gap between two coincident surfaces and be in neither (the boolean preview has
            # none). Such a point has tissue within GAP_MM along some axis; a real hole is empty at least that thick.
            H = E[blocked]
            seam = np.zeros(len(H), bool)
            for dv in DIRS:
                seam |= tissue_at(H + a.gap * dv) != ""
            holes = int((~seam).sum())
            seams = int(seam.sum())
            if holes:
                print("  HOLE in %-50s %.4f mm3 around %s" % (stem[:50], holes * hh ** 3, np.round(H[~seam].mean(0), 1).tolist()), flush=True)
            if seams:
                print("  interface seam points in %-34s %d (empty, tissue within %.2f mm: not a hole)" % (stem[:34], seams, a.gap), flush=True)
        holes_total += holes
        vol = len(g) * hh ** 3
        rec = report.setdefault(group, dict(bodies=0, volume_mm3=0.0, by_tissue={}, hole_mm3=0.0))
        rec["bodies"] += 1
        rec["volume_mm3"] = round(rec["volume_mm3"] + vol, 2)
        rec["hole_mm3"] = round(rec["hole_mm3"] + holes * hh ** 3, 4)
        for p in set(label):
            k = p or "outside the tissues"
            rec["by_tissue"][k] = round(rec["by_tissue"].get(k, 0.0) + float((label == p).sum()) * hh ** 3, 2)
    for gname, rec in report.items():
        tot = max(rec["volume_mm3"], 1e-9)
        parts = ", ".join("%s %.0f%%" % (k, 100 * v / tot) for k, v in sorted(rec["by_tissue"].items(), key=lambda kv: -kv[1]))
        print("%-18s %3d bodies, %8.1f mm3: now %s; holes %.4f mm3" % (gname, rec["bodies"], rec["volume_mm3"], parts, rec["hole_mm3"]))
    print("%s: %d hole voxels -> %s" % (os.path.basename(a.set.rstrip("/")), holes_total, "PASS" if holes_total == 0 else "FAIL"))
    json.dump(report, open(os.path.join(a.set, "vessel_holes.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
