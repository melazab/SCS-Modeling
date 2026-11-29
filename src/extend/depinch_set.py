"""Separate the pinch edges conform.py leaves in a conformal set, in place.

    src/extend/.venv/bin/python src/extend/depinch_set.py CONFORMAL_DIR

Where a body touches itself along an edge (two lobes of a disc meeting where a higher tissue cut between them),
manifold3d keeps one vertex copy per sheet at the same position, and conform.py moves each copy EPS_MM toward the
centre of its own triangle fan (meshkit.manifold_tri_depinched). When both fans lie on the same side the copies move
together and the STL, welded by position, still has an edge shared by four triangles (v13: V1-3; v14b: the T7/T8
disc, 2 edges). A mesher reads that as a non-manifold edge. The v14b disc's pair was a zero-volume fin: two
coincident triangles of opposite orientation hanging off the surface along the two edges. Fins (any two triangles on
the same three vertices) are dropped first; then each vertex still on a pinch edge is split into one copy per sheet
(the triangles around it that are joined through ordinary two-triangle edges) and each copy is moved EPS_MM along
its own sheet's inward normal, which always separates two sheets that touch from outside. Bodies without pinch
edges are not rewritten. Decisions go to depinch_set.json.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

EPS_MM = 1e-3
WELD_MM = 1e-9


def pinch_edges(T):
    E = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    u, cnt = np.unique(E, axis=0, return_counts=True)
    return u[cnt > 2]


def drop_fins(T):
    """remove zero-volume fins: two triangles on the same three vertices (opposite faces of a membrane, or a
    duplicate); returns the kept triangles and how many were dropped"""
    key = np.sort(T, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    keep = cnt[inv.ravel()] == 1
    return T[keep], int((~keep).sum())


def depinch(V, T):
    """split every vertex on a pinch edge into one copy per sheet; returns new (V, T) and the number split"""
    V, T = V.copy(), T.copy()
    nE = pinch_edges(T)
    bad = np.unique(nE)
    pinch = set(map(tuple, nE))
    split = 0
    fn = np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]])       # outward, area-weighted
    for v in bad:
        faces = np.nonzero((T == v).any(1))[0]
        # join two faces around v when they share an edge (v, w) that is not a pinch edge
        rows, cols = [], []
        by_w = {}
        for k, f in enumerate(faces):
            for w in T[f]:
                if w != v:
                    by_w.setdefault(int(w), []).append(k)
        for w, ks in by_w.items():
            if tuple(sorted((int(v), w))) in pinch or len(ks) != 2:
                continue
            rows.append(ks[0]); cols.append(ks[1])
        n = len(faces)
        G = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
        nc, lab = connected_components(G, directed=False)
        if nc < 2:
            continue
        for c in range(nc):
            fc = faces[lab == c]
            nrm = fn[fc].sum(0)
            nrm /= max(np.linalg.norm(nrm), 1e-30)
            if c == 0:
                idx = v
            else:
                idx = len(V)
                V = np.vstack([V, V[v]])
                T[fc] = np.where(T[fc] == v, idx, T[fc])
            V[idx] = V[idx] - EPS_MM * nrm                                     # into its own sheet's solid
        split += 1
    return V, T, split


def main():
    d = sys.argv[1]
    report = {}
    for f in sorted(glob.glob(os.path.join(d, "*.STL"))):
        V, T = mk.weld(mk.read_tri(f), WELD_MM)
        pe = pinch_edges(T)
        if not len(pe):
            continue
        T1, fins = drop_fins(T)                                    # a fin's edges are pinch edges; most go with it
        V2, T2, n = depinch(V, T1)
        left = len(pinch_edges(mk.weld(V2[T2].astype(np.float32).astype(np.float64), WELD_MM)[1]))
        mk.write_stl(f, V2[T2], b"src/extend/depinch_set.py")
        report[os.path.basename(f)] = dict(pinch_edges=int(len(pe)), fin_triangles_dropped=fins, vertices_split=int(n), pinch_edges_after=int(left))
        print("  %-60s %d pinch edge(s): %d fin triangle(s) dropped, %d vertices split, %d left"
              % (os.path.basename(f)[:60], len(pe), fins, n, left))
    json.dump(report, open(os.path.join(d, "depinch_set.json"), "w"), indent=1)
    print("depinch: %d bodies fixed" % len(report))


if __name__ == "__main__":
    main()
