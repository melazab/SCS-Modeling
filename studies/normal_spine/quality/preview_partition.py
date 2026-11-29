"""The conform's partition without its blend, written out as a set FreeCAD can load (load_conformal.FCMacro).

    src/extend/.venv/bin/python studies/normal_spine/quality/preview_partition.py ASSEMBLED_DIR OUT_DIR

Per tissue, in conform.py's priority order: the union of the tissue's bodies minus every higher tissue, split into
its pieces; pieces under MIN_PIECE_MM3 are dropped, as conform.py --min-piece does. Each piece is one STL, named after
the largest source body it overlaps, with a conform_report.json in conform.py's format so the loader groups and paints
it. What it lacks against the real conform: the smooth blend at same-tissue junctions, the void fill and the depinch.
"""
import glob
import json
import os
import shutil
import sys
import time

import manifold3d as m3
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk  # noqa: E402

PRIORITY = "grey,white,drg,sympathetic,root,blood,csf,dura,epidural,disc,vertebra".split(",")
MIN_PIECE_MM3 = 0.2


def main():
    src, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    for f in glob.glob(os.path.join(out, "*.STL")):
        os.remove(f)
    t0 = time.time()
    bodies = {}
    for f in sorted(glob.glob(os.path.join(src, "*.STL"))):
        p = mk.pipe_of(os.path.basename(f)[:-4])
        if p in PRIORITY:
            M = mk.load_manifold(f)[0]
            bodies.setdefault(p, []).append((os.path.basename(f), M, np.array(M.bounding_box()).reshape(2, 3)))
    higher = m3.Manifold()
    outputs = []
    used = {}
    for p in PRIORITY:
        if p not in bodies:
            continue
        U = m3.Manifold.batch_boolean([M for _, M, _ in bodies[p]], m3.OpType.Add)
        rest = U - higher
        pieces = sorted((c for c in rest.decompose() if c.volume() >= MIN_PIECE_MM3), key=lambda c: -c.volume())
        for k, c in enumerate(pieces):
            bb = np.array(c.bounding_box()).reshape(2, 3)
            members = [(n, M) for n, M, b in bodies[p] if (b[0] <= bb[1]).all() and (bb[0] <= b[1]).all()]
            members = sorted(members, key=lambda nm: -(nm[1] ^ c).volume())
            members = [n for n, M in members if (M ^ c).volume() > 1e-4] or [members[0][0]]
            stem = os.path.splitext(members[0])[0]
            used[stem] = used.get(stem, -1) + 1                  # a body the partition splits (a root at its ganglion): _1, _2
            name = "%s__preview%s.STL" % (stem, "" if used[stem] == 0 else "_%d" % used[stem])
            tri = mk.manifold_tri(c)
            mk.write_stl(os.path.join(out, name), tri, b"studies/normal_spine/quality/preview_partition.py")
            outputs.append(dict(file=name, tissue=p, members=members, volume_mm3=round(c.volume(), 2), pieces=1,
                                voids=0, triangles=int(len(tri)), open_edges=0, nonmanifold_edges=0))
        print("%-12s %9.1f mm3 in %d piece(s) over %.1f mm3 (%.0f s)" % (p, sum(c.volume() for c in pieces), len(pieces),
                                                                          MIN_PIECE_MM3, time.time() - t0), flush=True)
        higher = higher + U
    for f in ("centreline.json", "manifest.json"):
        if os.path.exists(os.path.join(src, f)):
            shutil.copy(os.path.join(src, f), out)
    json.dump(dict(src=src, priority=PRIORITY, min_piece_mm3=MIN_PIECE_MM3, outputs=outputs,
                   note="preview: partition without the blend, void fill or depinch"),
              open(os.path.join(out, "conform_report.json"), "w"), indent=1)
    print("wrote %d bodies to %s (%.0f s)" % (len(outputs), out, time.time() - t0))
    spec = os.path.join(src, "trim_ends.json")              # trim_ends.py prepare extended bodies past their end planes
    if os.path.exists(spec):
        import trim_ends
        trim_ends.trim(out, spec)


if __name__ == "__main__":
    main()
