"""Fibre trajectories in the nerve roots, for the NEURON threshold runs.

    src/atlas/.venv/bin/python src/atlas/place_root_fibers.py --geometry DIR --out DIR [--levels T6 T8 T10]

Each root body of the anatomy set (labels.json gives its level and side) is
one of two disconnected parts. Which is which is read from the geometry, not
the label: the part that leaves the cord dorsal of the cord's centre (the
dorsolateral sulcus) and ends at the DRG is the dorsal root; the one that
leaves ventrally and runs on into the spinal nerve is the ventral root.

Per root:
  1. The body is voxelised (VOX_MM) and its inside distance to the surface
     computed (Euclidean distance transform).
  2. The proximal end is the root's voxels within TOUCH_MM of the cord's white
     matter; the distal end is the voxel farthest (along the root) from it.
  3. The centre path is the least-cost path between them with cost
     1/(distance to surface)^2, so it keeps to the middle of the tube; it is
     smoothed over SMOOTH_MM and resampled every STEP_MM.
  4. Fibres: PER_ROOT of them, spread over the root's real cross-section. Every
     SECTION_MM along the path the root is cut square to it (SECTION_GRID_MM
     pixels) and the section shrunk by MARGIN_MM; at mid-root the fibres take a
     centroidal Voronoi layout (Lloyd), each at the section pixel nearest its
     cell's centroid, so each stands for an equal share of the section's area,
     edge included. The layout is carried outward section by section with a few
     Lloyd steps from the previous positions, so fibres keep their place in the
     bundle, then smoothed and interpolated between sections. The ends are
     trimmed back to where the root is END_RADIUS_MM thick (its tip at the DRG
     tapers to a point), and each fibre is checked inside the root in 3-D.

Two rules tie the fibres to the FEM, not just to the STL. The FEM labels each
tet by the tissue holding its centroid, so near a root a few tenths of a mm
across its "root" is the STL rounded to the element size, and the sampler
(src/neuron/sample_fem.py) rejects a fibre with any compartment in a tet of
another tissue. With --mesh-labels (the root region of the solved mesh, cut out
on the cluster) a section pixel counts only if it is inside the root STL AND in
a tet labelled root, located with the sampler's own TetField.locate; and every
fibre is checked every STEP_MM/CHECK_SUBDIV along its length, not only at its
points.

A body holding both roots of a level and side (T9 left in the normal set: the
two are joined by a thin web along the cord and again at the DRG) is traced
twice, from its dorsal and from its ventral patch on the cord. The dorsal root
ends at its first contact with the DRG (where a separate dorsal-root body ends);
the farthest DRG contact ran it on past the DRG. Each root then keeps the part
of the body nearer its own centre path than the other's. (Splitting by which
cord patch is nearer along the body fails: the joint at the DRG puts the
dorsal root's own end nearer the ventral patch.)

Fibres run the root's full length: the root's end at the cord, and its end at
the DRG (dorsal) or the spinal nerve's cut end (ventral). Writes
<out>/<tract>_<level>_<side>_<nn>.json (tract dr or vr) in the format
src/neuron/recruitment.py reads, and <out>/root_fibers.json indexing them.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter1d, label as cc_label
from scipy.spatial import cKDTree
from skimage.graph import MCP_Geometric

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "fem", "scripts"))
from inside import InsideTester  # noqa: E402
from stlio import read_stl  # noqa: E402

VOX_MM = 0.1
TOUCH_MM = 0.3          # root voxels this close to white matter are its cord end
SMOOTH_MM = 1.0         # Gaussian sigma along the centre path
STEP_MM = 0.25          # resampling of the fibres
PER_ROOT = 10           # fibres per root, every root
SECTION_MM = 0.25       # cross-sections along the centre path (every path point: interpolating
                        # between 1 mm sections cut the curves outside the root)
SECTION_GRID_MM = 0.02  # in-plane pixel
SECTION_HALF_MM = 2.5   # half-width of the in-plane window (the root fans out near the cord)
REACH = 2.0             # section pixels kept within this x the root's median inscribed radius of
                        # the path: where a root joins its neighbour (dorsal + ventral at the DRG)
                        # the cut is a wide bulge, and spreading the fibres over it made them jump
END_FIX_MM = 1.0        # a fibre's points outside the root within this of either end are trimmed off
MARGIN_MM = 0.1         # fibres kept this far inside the root's surface (the cord fibres' margin;
                        # 0.05 mm left two T6 fibres with compartments in csf/dura elements)
LLOYD_SEED_ITERS = 60
LLOYD_STEP_ITERS = 5
END_RADIUS_MM = 0.2     # ends trimmed back to where the root is this thick (its tip at the
                        # DRG tapers to ~0.1 mm, too thin for the fibres and the margin)
FIRST_CONTACT_MM = 3.0  # fused body: the dorsal root ends within this (along the body) of its first DRG contact
CHECK_SUBDIV = 25       # the 3-D check tests each segment at this many points (every 10 um; MRG compartments are ~25 um
                        # apart, and corners of csf/dura tets poke 20-40 um into the root)
REPAIR_DEPTH = 3        # a segment leaving the root gets a midpoint on its own cross-section, recursively:
                        # where the root turns or dents between sections a straight segment cuts the corner
TRACTS = {"dr": ("abeta", "dorsal root (cord to DRG)"), "vr": ("abeta", "ventral root (cord to the spinal nerve's end)")}


def resample(p, step):
    arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    s = np.arange(0, arc[-1], step)
    return np.column_stack([np.interp(s, arc, p[:, k]) for k in range(3)])


def centre_path(V, F, white_tree, start_ok=None, end_ok=None, end_first=False):
    """(path points mm, local radius mm) through one root body: from its voxels at the cord
    (those start_ok(points) accepts, if given) to the inside voxel farthest from them along
    the root (among those end_ok(points) accepts, if given; with end_first, among those within
    FIRST_CONTACT_MM of the nearest of them)."""
    lo, hi = V.min(0) - 2*VOX_MM, V.max(0) + 2*VOX_MM
    axes = [np.arange(lo[k], hi[k] + VOX_MM/2, VOX_MM) for k in range(3)]
    G = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
    inside = InsideTester(V, F)(G).reshape([len(a) for a in axes])
    lab, n = cc_label(inside)
    if n > 1:                                         # keep the main piece
        sizes = np.bincount(lab.ravel())[1:]
        inside = lab == 1 + int(np.argmax(sizes))
    edt = distance_transform_edt(inside)*VOX_MM
    idx = np.argwhere(inside)
    pts = lo + idx*VOX_MM
    at_cord = white_tree.query(pts)[0] < TOUCH_MM
    if start_ok is not None:
        at_cord &= start_ok(pts)
    start = idx[at_cord]
    if not len(start):
        raise ValueError("root does not reach the white matter")
    cost = np.where(inside, 1.0/np.maximum(edt, VOX_MM/2)**2, np.inf)
    mcp = MCP_Geometric(cost)
    acc, _ = mcp.find_costs([tuple(s) for s in start])
    # the far end: the inside voxel farthest from the start along the root (by
    # path length, approximated by the accumulated cost's unweighted twin)
    geo, _ = MCP_Geometric(np.where(inside, 1.0, np.inf)).find_costs([tuple(s) for s in start])
    geo = np.where(inside & np.isfinite(geo), geo, -1)
    if end_ok is not None:
        allowed = np.zeros(inside.shape, bool)
        allowed[tuple(idx.T)] = end_ok(pts)
        geo = np.where(allowed, geo, -1)
        if geo.max() < 0:
            raise ValueError("no end voxel the rule accepts")
        if end_first:
            first = geo[geo >= 0].min()
            geo = np.where(geo <= first + FIRST_CONTACT_MM/VOX_MM, geo, -1)
    end = np.unravel_index(int(np.argmax(geo)), geo.shape)
    trace = np.array(mcp.traceback(end))[::-1]
    p = lo + trace*VOX_MM
    p = gaussian_filter1d(p, SMOOTH_MM/VOX_MM, axis=0, mode="nearest")
    p = resample(p, STEP_MM)
    ii = np.clip(np.round((p - lo)/VOX_MM).astype(int), 0, np.array(edt.shape) - 1)
    r = gaussian_filter1d(edt[tuple(ii.T)], SMOOTH_MM/STEP_MM, mode="nearest")
    thick = np.flatnonzero(r >= END_RADIUS_MM)
    if not len(thick):
        raise ValueError("root thinner than %.2f mm everywhere" % END_RADIUS_MM)
    return p[thick[0]:thick[-1] + 1], r[thick[0]:thick[-1] + 1]


def all_of(*tests):
    """One tester from several (None skipped), each run only on the points the earlier passed."""
    tests = [t for t in tests if t is not None]

    def test(q):
        q = np.atleast_2d(q)
        ok = tests[0](q)
        for t in tests[1:]:
            if ok.any():
                sub = ok.copy()
                sub[ok] = t(q[ok])
                ok = sub
        return ok
    return test


def mesh_root_tester(path):
    """points -> in a tet the FEM labelled root, located as src/neuron/sample_fem.py does."""
    from field import TetField
    d = np.load(path, allow_pickle=False)
    order = [str(x) for x in d["order"]]
    f = TetField(d["nodes"], d["tets"], np.zeros((1, len(d["nodes"]))))
    label, root = d["label"], order.index("root")

    def test(q):
        ti, _w = f.locate(np.atleast_2d(q))
        return (ti >= 0) & (label[np.maximum(ti, 0)] == root)
    return test


def check_and_trim(f, tester):
    """The fibre, each segment tested at CHECK_SUBDIV points; segments failing within END_FIX_MM
    (of arc) of an end are trimmed off there, a failure anywhere else drops it (None)."""
    m = CHECK_SUBDIV
    w = (np.arange(m)/m)[None, :, None]
    fd = np.vstack([(f[:-1, None] + (f[1:] - f[:-1])[:, None]*w).reshape(-1, 3), f[-1:]])
    ok = tester(fd)
    seg_ok = np.array([ok[k*m:(k + 1)*m + 1].all() for k in range(len(f) - 1)])
    bad = np.flatnonzero(~seg_ok)
    if not len(bad):
        return f
    arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(f, axis=0), axis=1))]
    head = arc[1:][bad] <= END_FIX_MM                 # the segment ends within END_FIX_MM of the start
    tail = arc[:-1][bad] >= arc[-1] - END_FIX_MM       # ... starts within END_FIX_MM of the end
    if not (head | tail).all():
        return None
    a = bad[head].max() + 1 if head.any() else 0
    b = bad[tail].min() if tail.any() else len(seg_ok)
    return f[a:b + 1] if b - a >= 4 else None


def frames(p):
    """Tangent and two normals along the path, the normals carried by parallel transport."""
    t = np.gradient(p, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    a = np.cross(t[0], [1.0, 0, 0] if abs(t[0][0]) < 0.9 else [0, 1.0, 0])
    n1 = [a/np.linalg.norm(a)]
    for k in range(1, len(p)):
        v = n1[-1] - (n1[-1] @ t[k])*t[k]
        n1.append(v/np.linalg.norm(v))
    n1 = np.array(n1)
    return t, n1, np.cross(t, n1)


def section(tester, c, n1, n2, reach):
    """The root's cross-section square to the path at c, shrunk by MARGIN_MM: in-plane
    (u, v) points of the piece containing (or nearest) the path."""
    from scipy.ndimage import binary_erosion
    g = np.arange(-SECTION_HALF_MM, SECTION_HALF_MM + 1e-9, SECTION_GRID_MM)
    U, V = np.meshgrid(g, g, indexing="ij")
    inside = tester(c + U.reshape(-1, 1)*n1 + V.reshape(-1, 1)*n2).reshape(U.shape)
    k = int(np.ceil(MARGIN_MM/SECTION_GRID_MM))
    yy, xx = np.mgrid[-k:k + 1, -k:k + 1]
    safe = binary_erosion(inside, structure=(xx**2 + yy**2) <= k*k)
    lab, n = cc_label(safe)
    if not n:
        return None, bool(inside[[0, -1]].any() or inside[:, [0, -1]].any())
    pts = np.column_stack([U[lab > 0], V[lab > 0]]); which = lab[lab > 0]
    near = np.hypot(*pts.T) <= reach
    pts, which = pts[near], which[near]
    if not len(pts):
        return None, bool(inside[[0, -1]].any() or inside[:, [0, -1]].any())
    keep = which[np.argmin(np.hypot(*pts.T))]
    return pts[which == keep], bool(inside[[0, -1]].any() or inside[:, [0, -1]].any())


def lloyd(pts, seeds, iters):
    """Centroidal Voronoi layout of seeds over the pixel set pts; each fibre ends on
    the pixel nearest its cell's centroid, so it is always inside the section."""
    tree = cKDTree(pts)
    seeds = pts[tree.query(seeds)[1]]
    for _ in range(iters):
        owner = cKDTree(seeds).query(pts)[1]
        cent = np.array([pts[owner == k].mean(0) if (owner == k).any() else seeds[k] for k in range(len(seeds))])
        seeds = pts[tree.query(cent)[1]]
    return seeds


def bundle(p, r, tester):
    """PER_ROOT fibres over the root's cross-section, (fibres, points, 3)."""
    t, n1, n2 = frames(p)
    js = np.unique(np.r_[np.arange(0, len(p), int(round(SECTION_MM/STEP_MM))), len(p) - 1])
    secs, clipped = {}, 0
    for j in js:
        pts, edge = section(tester, p[j], n1[j], n2[j], REACH*float(np.median(r)))
        clipped += edge
        if pts is not None and len(pts) >= PER_ROOT:
            secs[j] = pts
    js = np.array(sorted(secs))
    if len(js) < 2:
        raise ValueError("no cross-section wide enough for %d fibres" % PER_ROOT)
    mid = js[len(js)//2]
    rng = np.random.default_rng(0)
    seeds = lloyd(secs[mid], secs[mid][rng.choice(len(secs[mid]), PER_ROOT, replace=False)], LLOYD_SEED_ITERS)
    layout = {mid: seeds}
    for order in (js[js > mid], js[js < mid][::-1]):      # outward from the middle, both ways
        prev = seeds
        for j in order:
            prev = layout[j] = lloyd(secs[j], prev, LLOYD_STEP_ITERS)
    off = np.array([layout[j] for j in js])                # (sections, fibres, 2)
    off = gaussian_filter1d(off, 2.0, axis=0, mode="nearest")   # 0.5 mm, well inside the margin
    # where the root is a thin curved sheet (a fused body's web) the smoothed layout can sit off
    # the section's allowed pixels: put each such position back on the nearest one
    for i, j in enumerate(js):
        d, q = cKDTree(secs[j]).query(off[i])
        far = d > SECTION_GRID_MM
        off[i][far] = secs[j][q[far]]
    lo, hi = js[0], js[-1]
    k = np.arange(lo, hi + 1)
    uv = np.stack([np.column_stack([np.interp(k, js, off[:, f, d]) for d in (0, 1)]) for f in range(PER_ROOT)])
    reach = REACH*float(np.median(r))
    fibres, repaired = [], 0
    for f in range(PER_ROOT):
        pts = [(p[i], n1[i], n2[i], uv[f, i - lo]) for i in k]
        out = [pts[0]]
        for a, b in zip(pts[:-1], pts[1:]):
            more = _repair(a, b, tester, reach, REPAIR_DEPTH)
            repaired += len(more) > 1
            out += more
        fibres.append(np.array([c + u[0]*e1 + u[1]*e2 for c, e1, e2, u in out]))
    return fibres, dict(sections=len(js), sections_touching_window_edge=int(clipped), repaired_segments=repaired,
                        trimmed_mm=round(float((lo + len(p) - 1 - hi)*STEP_MM), 2))


def _segment_ok(x, y, tester):
    w = (np.arange(1, CHECK_SUBDIV)/CHECK_SUBDIV)[:, None]
    return bool(tester(x + (y - x)*w).all())


def _repair(a, b, tester, reach, depth):
    """[points after a up to b]: b alone if the straight segment a-b stays in the root, else
    with a midpoint put on the nearest allowed pixel of the cross-section half way (recursive)."""
    at = lambda q: q[0] + q[3][0]*q[1] + q[3][1]*q[2]
    if depth == 0 or _segment_ok(at(a), at(b), tester):
        return [b]
    c = (a[0] + b[0])/2
    e1 = a[1] + b[1]; e1 /= np.linalg.norm(e1)
    e2 = a[2] + b[2]; e2 -= (e2 @ e1)*e1; e2 /= np.linalg.norm(e2)
    allowed, _edge = section(tester, c, e1, e2, reach)
    if allowed is None:
        return [b]
    u = allowed[cKDTree(allowed).query((a[3] + b[3])/2)[1]]
    m = (c, e1, e2, u)
    return _repair(a, m, tester, reach, depth - 1) + _repair(m, b, tester, reach, depth - 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--geometry", required=True, help="the anatomy set's STL folder (with labels.json, centreline.json)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--levels", nargs="+", default=["T6", "T7", "T8", "T9", "T10"])
    ap.add_argument("--mesh-labels", help="root region of the solved mesh (npz: nodes, tets, label, order); "
                                          "fibres then also keep to the tets it labels root")
    args = ap.parse_args()
    mesh_ok = mesh_root_tester(args.mesh_labels) if args.mesh_labels else None
    os.makedirs(args.out, exist_ok=True)
    G = args.geometry
    labels = json.load(open(os.path.join(G, "labels.json")))
    cl = json.load(open(os.path.join(G, "centreline.json")))
    P = np.asarray(cl["points_mm"], float)
    white = [read_stl(f) for f in glob.glob(os.path.join(G, "*whitemater*"))]
    white_tree = cKDTree(np.vstack([v for v, _f in white]))

    # root parts by declared level and side; dorsal/ventral from the geometry
    parts = {}
    for fn, text in labels.items():
        w = text.split()
        if len(w) >= 4 and w[2] in ("dorsal", "ventral") and w[3] == "root" and w[0] in args.levels:
            parts.setdefault((w[0], w[1]), []).append(fn)
    index, report = [], {}
    for (level, side), files in sorted(parts.items()):
        # +y is dorsal in this frame (the cord centreline's dorsal side faces the dorsal leads)
        jobs = []
        if len(files) == 2:
            roots = []
            for fn in files:
                V, F = read_stl(os.path.join(G, fn))
                near = V[white_tree.query(V)[0] < TOUCH_MM]
                c = P[np.argmin(np.abs(P[:, 2] - near[:, 2].mean()))]
                roots.append((near[:, 1].mean() - c[1], fn, V, F))
            roots.sort()
            jobs = [(tract, dy, fn, V, F, None, None, False) for tract, (dy, fn, V, F) in zip(("vr", "dr"), roots)]
        elif len(files) == 1:
            # one body holding both roots (they fused where they meet): each root from its own
            # patch on the cord, the dorsal one to the DRG, the ventral one to the far end
            fn = files[0]
            V, F = read_stl(os.path.join(G, fn))
            near = V[white_tree.query(V)[0] < TOUCH_MM]
            c = P[np.argmin(np.abs(P[:, 2] - near[:, 2].mean()))]
            drg_key = "DRG %s %s" % (level, side)
            drg_file = next(k for k, v in labels.items() if v == drg_key)
            drg_tree = cKDTree(read_stl(os.path.join(G, drg_file))[0])
            dorsal = lambda q, c=c: q[:, 1] > c[1]
            ventral = lambda q, c=c: q[:, 1] < c[1]
            jobs = [("vr", float(np.mean(near[near[:, 1] < c[1], 1]) - c[1]), fn, V, F, ventral,
                     None, False),
                    ("dr", float(np.mean(near[near[:, 1] > c[1], 1]) - c[1]), fn, V, F, dorsal,
                     lambda q: drg_tree.query(q)[0] < 0.5, True)]
        else:
            raise ValueError("%s %s: expected the dorsal and the ventral root, got %s" % (level, side, files))
        paths = {job[0]: centre_path(job[3], job[4], white_tree, *job[5:]) for job in jobs}
        own = {t: None for t in paths}
        if len(files) == 1:                       # one body: each root keeps the part nearer its own path
            trees = {t: cKDTree(paths[t][0]) for t in paths}
            for t, other in (("dr", "vr"), ("vr", "dr")):
                own[t] = (lambda q, a=trees[t], b=trees[other]: a.query(q)[0] <= b.query(q)[0])
        for tract, _dy, fn, V, F, start_ok, end_ok, end_first in jobs:
            p, r = paths[tract]
            tester = all_of(InsideTester(V, F), own[tract], mesh_ok)
            fibs, info = bundle(p, r, tester)
            kept = 0
            for k, f in enumerate(fibs):
                # pixel-exact in each section; checked again in 3-D between the points. Smoothing
                # can pull the first or last point or two off the root at its ends: trim those,
                # drop the fibre only if it leaves the root anywhere else
                f = check_and_trim(f, tester)
                if f is None:
                    print("  %s %s %s fibre %d leaves the root; dropped" % (tract, level, side, k))
                    continue
                name = "%s_%s_%s_%02d" % (tract, level, side, k)
                arc = float(np.linalg.norm(np.diff(f, axis=0), axis=1).sum())
                with open(os.path.join(args.out, name + ".json"), "w") as fh:
                    json.dump(dict(name=name, units="mm", points=np.round(f, 4).tolist(), allowed_tissues=["root"],
                                   anatomically_validated=False, tract=tract, side=side, level=level,
                                   kind=TRACTS[tract][0], length_mm=round(arc, 2), source_stl=fn,
                                   purpose="%s %s %s, fibre %d of %d spread over its cross-section "
                                           "(src/atlas/place_root_fibers.py)" % (level, side, TRACTS[tract][1], k, PER_ROOT)),
                              fh)
                index.append(dict(name=name, tract=tract, level=level, side=side, length_mm=round(arc, 2)))
                kept += 1
            report["%s %s %s" % (tract, level, side)] = dict(kept=kept, of=PER_ROOT, **info, length_mm=round(float(
                np.linalg.norm(np.diff(p, axis=0), axis=1).sum()), 1), radius_mm_median=round(float(np.median(r)), 2),
                cord_exit_dorsal_mm=round(float(_dy), 2), stl=fn)
            print("%-3s %-4s %-5s %d/%d fibres, %.1f mm long, radius %.2f mm (exit %+.2f mm dorsal of the cord centre)" % (
                tract, level, side, kept, PER_ROOT, report["%s %s %s" % (tract, level, side)]["length_mm"],
                np.median(r), _dy), flush=True)
    with open(os.path.join(args.out, "root_fibers.json"), "w") as fh:
        json.dump(dict(geometry=os.path.relpath(G, ROOT), levels=args.levels, vox_mm=VOX_MM, per_root=PER_ROOT,
                       mesh_labels=args.mesh_labels, check_mm=STEP_MM/CHECK_SUBDIV,
                       section_mm=SECTION_MM, section_grid_mm=SECTION_GRID_MM, margin_mm=MARGIN_MM, roots=report, fibers=index,
                       method=__doc__), fh, indent=1)


if __name__ == "__main__":
    main()
