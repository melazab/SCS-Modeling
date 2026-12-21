"""End the sympathetic rami communicantes on the root tissue of their spinal nerve.

    src/extend/.venv/bin/python src/extend/fit_rami.py [--set DIR] [--roots DIR] [--out DIR]

RADO's rami (neuro_sympathetic_c / _d: a pair per ganglion) run into the spinal
nerve and out of its far side (0.6-1.8 mm3 inside each nerve, stubs up to 0.4 mm3
beyond it). Cut at the nerve's root tissue only, a ramus kept a tab running
round the root inside the dural sheath and out of its far side. Cut at the
sheath's outer surface, it stopped 0.2-1.7 mm short of the root, so chain and
nerve did not touch. The rami join
the ventral ramus close to its origin (Cramer & Darby p. 243-244, Figs. 6-11,
6-12: white ramus from the ventral ramus to the ganglion, gray rami back to the
ventral rami), so each ramus is
  1. cut by the whole nerve (root tissue, its dural sheath, the ganglia), keeping
     the piece attached to its sympathetic ganglion, which ends on the sheath; then
  2. continued through the sheath along its own course (RADO's ramus inside the
     nerve, from that entry face on) and cut off PAST_ROOT_MM past the depth at
     which its course meets the root: it touches the root, and no part of it can
     run round the root to the sheath's far side. It ends SINK_MM inside the root
     (the root is subtracted moved that far along the course): the conform
     simplifies each tissue by up to 5 um and re-surfaces the root at its
     junctions, and a ramus ending exactly on the root would then leave a film of
     sheath between them; sunk, the chain (which outranks root) keeps the contact.
Rami that reach no nerve (the T5 level, whose nerve the model does not have) are
dropped. Results go to the fixes directory that assemble_set.py lets override the
set; the dropped stems are listed in its dropped.json.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import manifold3d as m3
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "../../fem/scripts"))
import meshkit as mk  # noqa: E402
from inside import InsideTester  # noqa: E402

PREFIX = "T8-10 - "
RAMI = ("neuro_sympathetic_c", "neuro_sympathetic_d")
PAST_ROOT_MM = 0.45     # the course is cut this far past the depth at which it meets the root (root outranks sympathetic in conform)
BACK_MM = 1.0           # and kept from this far before the entry face's center (an oblique entry face is not flat)
REACH_MM = 4.0          # a course that meets no root within this depth stays ended on the sheath
SINK_MM = 0.35          # the ramus extends this far into the root so root cleanly trims it flush without notching or gaps
GANGLION_STUB_MAX_MM3 = 2.0   # detached pieces of a ramus poking out the far side of its sympathetic ganglion are trimmed
SHARED_MM = 1e-3        # vertices this close belong to the face two pieces share


def to_world(p, n):
    """3x4 matrix taking a frame with z along n and origin p to world coordinates"""
    x = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    x /= np.linalg.norm(x)
    return np.c_[np.array([x, np.cross(n, x), n]).T, p]


def to_root(M, keep, N, root, in_root):
    """RADO's ramus M inside the nerve N, from keep's entry face to just past the root: (plug, depth) or (None, why)"""
    kd = cKDTree(mk.manifold_tri(keep).reshape(-1, 3))
    best = None
    for c in (M ^ N).decompose():
        if c.volume() < 1e-4:
            continue
        CV = mk.manifold_tri(c).reshape(-1, 3)
        F = CV[kd.query(CV)[0] < SHARED_MM]          # the entry face: the vertices it shares with the kept ramus
        if len(F) and (best is None or len(F) > len(best[1])):
            best = (c, F, CV)
    if best is None:
        return None, "no entry face"
    c, F, CV = best
    p = F.mean(0)
    d = CV.mean(0) - p                               # its own course into the nerve
    d /= np.linalg.norm(d)
    t = np.arange(0.0, REACH_MM, 0.02)
    hit = in_root(p + t[:, None] * d)
    if not hit.any():
        return None, "its course meets no root within %.0f mm" % REACH_MM
    depth = float(t[hit.argmax()])
    slab = m3.Manifold.cube([200.0, 200.0, BACK_MM + depth + PAST_ROOT_MM]).translate([-100.0, -100.0, -BACK_MM])
    plug = (c ^ slab.transform(to_world(p, d).tolist())) - root.translate((SINK_MM * d).tolist())
    pieces = [q for q in plug.decompose() if q.volume() > 1e-4
              and (cKDTree(mk.manifold_tri(q).reshape(-1, 3)).query(F)[0] < SHARED_MM).any()]
    if not pieces:
        return None, "nothing between its entry face and the root"
    return (pieces[0] if len(pieces) == 1 else m3.Manifold.compose(pieces)), depth


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--roots", default=os.path.join(g, "normal_t6_t11_roots"))
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_bone"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    # the nerve with its dural sleeve and ganglion: the partition gives the chain priority over dura, so a ramus
    # cut only at the nerve core kept a tab inside the sleeve
    roots = [(mk.pipe_of(os.path.basename(f)[:-4]), mk.load_manifold(f)[0]) for f in glob.glob(os.path.join(a.roots, PREFIX + "*.STL"))]
    drg = [mk.load_manifold(f)[0] for f in glob.glob(os.path.join(a.set, PREFIX + "*.STL")) if mk.pipe_of(os.path.basename(f)[:-4]) == "drg"]
    N = m3.Manifold.batch_boolean([M for p, M in roots if p in ("root", "dura")] + drg, m3.OpType.Add)
    # what a ramus must reach: the nerve's root tissue (it stops at a ganglion too, which outranks it in the partition)
    root = m3.Manifold.batch_boolean([M for p, M in roots if p == "root"] + drg, m3.OpType.Add)
    V, T = mk.weld(mk.manifold_tri(root), 0)
    in_root = InsideTester(V, T)
    ganglia = [mk.load_manifold(f)[0] for f in glob.glob(os.path.join(a.set, PREFIX + "neuro_sympathetic_ball*.STL"))]
    G = m3.Manifold.batch_boolean(ganglia, m3.OpType.Add)
    dropped, report = [], {}
    for f in sorted(glob.glob(os.path.join(a.set, PREFIX + "neuro_sympathetic_*.STL"))):
        stem = os.path.basename(f)[len(PREFIX):-4]
        if not stem.startswith(RAMI):
            continue
        M, _ = mk.load_manifold(f)
        inside = (M ^ N).volume()
        if inside < 0.01:
            dropped.append(stem)
            report[stem] = dict(action="dropped: reaches no spinal nerve", volume_mm3=round(M.volume(), 2))
            print("  %-32s dropped (reaches no spinal nerve)" % stem)
            continue
        pieces = sorted((M - N).decompose(), key=lambda c: -c.volume())
        # keep the piece attached to the ganglion (fall back to the largest)
        att = [c for c in pieces if (c ^ G).volume() > 1e-4 or (c + G).genus() >= 0 and (c ^ G).volume() > 0]
        keep = att[0] if att else pieces[0]
        cut = sum(c.volume() for c in pieces if c is not keep)
        plug, depth = to_root(M, keep, N, root, in_root)
        rec = dict(action="cut at its nerve", inside_nerve_mm3=round(inside, 3), beyond_nerve_mm3=round(cut, 3))
        if plug is None:
            rec["to_root"] = "not continued: " + depth
            how = "ends on the sheath (%s)" % depth
        else:
            joined = keep + plug
            n_pieces = len([c for c in joined.decompose() if c.volume() > 1e-4])
            if n_pieces != 1:
                raise SystemExit("%s: the ramus and its course to the root came out in %d pieces" % (stem, n_pieces))
            keep = joined
            rec.update(to_root="continued through the sheath to the root", sheath_depth_mm=round(depth, 2),
                       through_sheath_mm3=round(plug.volume(), 3))
            how = "continued %.2f mm through the sheath to the root (%.3f mm3)" % (depth, plug.volume())
        # Trim any stub of the ramus that pokes out the far side of its sympathetic ganglion.
        g_out = sorted([c for c in (keep - G).decompose() if c.volume() > 1e-4], key=lambda c: -c.volume())
        g_stubs = [c for c in g_out[1:] if c.volume() < GANGLION_STUB_MAX_MM3]
        if g_stubs:
            for st in g_stubs:
                keep = keep - st
            rec["ganglion_stubs_mm3"] = [round(c.volume(), 4) for c in g_stubs]
            how += "; trimmed %d ganglion stub(s) (%.3f mm3)" % (len(g_stubs), sum(c.volume() for c in g_stubs))
        rec["kept_mm3"] = round(keep.volume(), 2)
        mk.write_stl(os.path.join(a.out, os.path.basename(f)), mk.manifold_tri(keep), b"src/extend/fit_rami.py")
        report[stem] = rec
        print("  %-32s cut at its nerve (%.2f mm3 inside it, %.2f mm3 beyond it dropped); %s" % (stem, inside, cut, how))
    json.dump(dict(dropped=dropped, rami=report), open(os.path.join(a.out, "dropped.json"), "w"), indent=1)
    print("rami: %d cut at their nerve (%d continued to the root), %d dropped"
          % (len(report) - len(dropped), sum(1 for r in report.values() if "sheath_depth_mm" in r), len(dropped)))


if __name__ == "__main__":
    main()
