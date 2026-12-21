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
IN_GANGLION_MM = np.arange(0.6, 4.01, 0.2)   # a ramus ends at the first of these depths where its end is covered; RADO's run on, some out the far side (a nub), and one cut
                        # flush with the far side leaves a scar there when conform.py blends the two coincident surfaces
TURN_MM, TURN_R_MM = 1.0, 0.3   # a grazing ramus is tapered to this radius this far under the ganglion's surface
MIN_COVER_MM = 0.3      # least depth of that end below the ganglion's surface (more than the 0.25 mm blend reaches)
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


def end_in_ganglion(ramus, G):
    """The ramus outside its ganglion, continued along its own course to the first depth in IN_GANGLION_MM where its whole
    end lies MIN_COVER_MM under the ganglion's surface. One that only grazes the ganglion is tapered into it from the entry
    face instead. Returns (solid, record)."""
    inner = ramus ^ G
    if inner.volume() < 1e-4:
        return ramus, None
    outer = max((ramus - G).decompose(), key=lambda c: c.volume())
    OV = cKDTree(mk.manifold_tri(outer).reshape(-1, 3))
    inner = max(inner.decompose(), key=lambda c: (OV.query(mk.manifold_tri(c).reshape(-1, 3))[0] < SHARED_MM).sum())
    IV = mk.manifold_tri(inner).reshape(-1, 3)
    F = IV[OV.query(IV)[0] < SHARED_MM]                       # the entry face
    p = F.mean(0)
    near = IV[np.linalg.norm(IV - p, axis=1) < 2.5]
    d = near.mean(0) - p                                      # its course at the entry
    d /= np.linalg.norm(d)
    GT = mk.manifold_tri(G)
    GT = GT[np.linalg.norm(GT.mean(1) - p, axis=1) < 8.0]
    w = np.random.default_rng(0).dirichlet([1, 1, 1], 60)
    surface = cKDTree(np.einsum("kj,tjc->ktc", w, GT).reshape(-1, 3))
    best = None
    for depth in IN_GANGLION_MM:
        slab = m3.Manifold.cube([200.0, 200.0, 6.0 + depth]).translate([-100.0, -100.0, -6.0])
        part = inner ^ slab.transform(to_world(p, d).tolist())
        PV = mk.manifold_tri(part).reshape(-1, 3)
        end = PV[(PV - p) @ d > depth - 1e-3]
        if not len(end):
            break                                             # past the ramus' own end
        cover = float(surface.query(end)[0].min())
        if best is None or cover > best[0]:
            best = (cover, depth, part)
        if cover >= MIN_COVER_MM:
            break
    if best is None:
        raise SystemExit("a ramus does not enter its ganglion")
    cover, depth, part = best
    out = outer + part
    turned = cover < MIN_COVER_MM
    if turned:
        n_ = np.cross(GT[:, 1] - GT[:, 0], GT[:, 2] - GT[:, 0])
        n_ = n_[np.linalg.norm(GT.mean(1) - p, axis=1) < 1.0].sum(0)
        n_ /= np.linalg.norm(n_)                              # the ganglion's outward normal at the entry
        W = to_world(p, d).tolist()
        body = ramus - m3.Manifold.cube([8.0, 8.0, 8.0]).translate([-4.0, -4.0, 0.0]).transform(W)
        body = max(body.decompose(), key=lambda c: c.volume())
        root_end = body ^ m3.Manifold.cube([4.0, 4.0, 0.3]).translate([-2.0, -2.0, -0.3]).transform(W)
        tip = p + 0.8 * d - TURN_MM * n_
        out = body + m3.Manifold.batch_hull([root_end, m3.Manifold.sphere(TURN_R_MM, 32).translate(tip.tolist())])
        cover, depth = float(surface.query(tip)[0]) - TURN_R_MM, 0.8
        if cover < MIN_COVER_MM or not InsideTester(*mk.weld(mk.manifold_tri(G), 0))(tip[None])[0]:
            raise SystemExit("a turned ramus end is only %.2f mm inside its ganglion" % cover)
    n = len([c for c in out.decompose() if c.volume() > 1e-4])
    if n != 1:
        raise SystemExit("a ramus came out of its ganglion fit in %d pieces" % n)
    return out, dict(removed_mm3=round(ramus.volume() - out.volume(), 3), depth_mm=round(float(depth), 1), cover_mm=round(cover, 2),
                     turned=bool(turned))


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
        keep, rec["ganglion_end"] = end_in_ganglion(keep, G)
        how += "; ends %(depth_mm).1f mm into its ganglion, %(cover_mm).2f mm under its surface" % rec["ganglion_end"] if rec["ganglion_end"] else ""
        rec["kept_mm3"] = round(keep.volume(), 2)
        mk.write_stl(os.path.join(a.out, os.path.basename(f)), mk.manifold_tri(keep), b"src/extend/fit_rami.py")
        report[stem] = rec
        print("  %-32s cut at its nerve (%.2f mm3 inside it, %.2f mm3 beyond it dropped); %s" % (stem, inside, cut, how))
    json.dump(dict(dropped=dropped, rami=report), open(os.path.join(a.out, "dropped.json"), "w"), indent=1)
    print("rami: %d cut at their nerve (%d continued to the root), %d dropped"
          % (len(report) - len(dropped), sum(1 for r in report.values() if "sheath_depth_mm" in r), len(dropped)))


if __name__ == "__main__":
    main()
