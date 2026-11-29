"""Is the vasculature one closed, continuous system? Every blood piece of a set, which pieces touch, and the
connected components: the one holding the aorta, and every piece that floats.

    src/extend/.venv/bin/python studies/normal_spine/quality/vessel_tree.py [SET_DIR] [--partition] [--json OUT]

--partition first takes from each vessel what the conform will give to higher tissues (grey, white, ganglion,
sympathetic chain, root), so an assembled set can be checked before its 40-minute conform: a vessel a root cuts
through shows up here as two pieces.

Two pieces touch when their surfaces come within TOL_MM (sampled densely: RADO's tube edges reach 4.4 mm) or when
they overlap. Pass: one component, holding the aorta. Written after v13-v15 passed a dead-end check while 11 of
12 vessel pieces floated (a vessel that spans the canal end to end has no "dead end", connected or not).
"""
import argparse
import glob
import json
import os
import sys

import manifold3d as m3
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

TOL_MM = 0.05
MIN_PIECE_MM3 = 1e-3
HIGHER = ("grey", "white", "drg", "sympathetic", "root")


def sample(V, T, rng, per_mm2=40.0):
    P0, P1, P2 = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    A = 0.5 * np.linalg.norm(np.cross(P1 - P0, P2 - P0), axis=1)
    n = int(min(max(A.sum() * per_mm2, 2000), 400000))
    pick = rng.choice(len(T), size=n, p=A / A.sum())
    r1, r2 = rng.random(n), rng.random(n)
    s1 = np.sqrt(r1)
    X = (1 - s1)[:, None] * P0[pick] + (s1 * (1 - r2))[:, None] * P1[pick] + (s1 * r2)[:, None] * P2[pick]
    return np.vstack([X, V])


def blood_pieces(set_dir, partition=False, rng=None):
    """Every blood piece of a set (after the partition's cut by higher tissues if asked), with surface samples."""
    rng = rng or np.random.default_rng(0)
    files = sorted(glob.glob(os.path.join(set_dir, "*.STL")))
    H = None
    if partition:
        H = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if mk.pipe_of(os.path.basename(f)[:-4]) in HIGHER],
                                      m3.OpType.Add)
    pieces = []
    for f in files:
        stem = os.path.basename(f)[:-4]
        if mk.pipe_of(stem) != "blood":
            continue
        M = mk.load_manifold(f)[0]
        if H is not None:
            M = M - H
        for j, c in enumerate(sorted(M.decompose(), key=lambda c: -c.volume())):
            if c.volume() < MIN_PIECE_MM3:
                continue
            V, T = mk.weld(mk.manifold_tri(c), 1e-7)
            X = sample(V, T, rng)
            pieces.append(dict(name=stem.replace("T8-10 - ", "") + ("" if j == 0 else " #%d" % j), vol=c.volume(), X=X, M=c,
                               V=V, T=T, lo=X.min(0), hi=X.max(0)))
    return pieces


def components(pieces):
    """(label per piece, label of the aorta's component, near-miss gaps between pieces)"""
    n = len(pieces)
    trees = [cKDTree(p["X"]) for p in pieces]
    rows, cols, near = [], [], {}
    for i in range(n):
        for j in range(i + 1, n):
            A, B = pieces[i], pieces[j]
            if (A["lo"] > B["hi"] + 1.0).any() or (B["lo"] > A["hi"] + 1.0).any():
                continue
            d = trees[j].query(A["X"], distance_upper_bound=1.0)[0].min()
            if d < TOL_MM or (A["M"] ^ B["M"]).volume() > 1e-6:
                rows.append(i); cols.append(j)
            elif d < 1.0:
                near[(i, j)] = d
    nc, lab = connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)), directed=False)
    aorta = [i for i, p in enumerate(pieces) if "Thoracic_aorta" in p["name"]]
    main_c = lab[max(aorta, key=lambda i: pieces[i]["vol"])] if aorta else -1
    return lab, main_c, near


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("set", nargs="?", default=os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_conformal"))
    ap.add_argument("--partition", action="store_true")
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    cl = os.path.join(a.set, "centreline.json")
    fr = bc.Frame(json.load(open(cl))) if os.path.exists(cl) else None
    pieces = blood_pieces(a.set, a.partition)
    n = len(pieces)
    lab, main_c, near = components(pieces)
    nc = len(set(lab))
    aorta = main_c >= 0

    def where(X):
        if fr is None:
            return ""
        s = fr.s_of(X); p, t, eu, ev = fr.at(s)
        r = np.hypot(((X - p) * eu).sum(1), ((X - p) * ev).sum(1))
        return "s %5.1f..%5.1f  r %4.1f..%4.1f" % (s.min(), s.max(), r.min(), r.max())

    floating = [i for i in range(n) if lab[i] != main_c]
    print("%s: %d blood pieces, %d component(s); %d connected to the aorta, %d floating -> %s"
          % (os.path.basename(a.set.rstrip("/")), n, nc, n - len(floating), len(floating), "PASS" if nc == 1 and aorta else "FAIL"))
    for i in floating:
        gaps = sorted((g, (b if a_ == i else a_)) for (a_, b), g in near.items() if i in (a_, b) and lab[(b if a_ == i else a_)] != lab[i])[:2]
        print("   floating: %-58s %7.2f mm3  %s%s" % (pieces[i]["name"][:58], pieces[i]["vol"], where(pieces[i]["X"]),
              ("   nearest other: " + ", ".join("%s %.2f mm" % (pieces[k]["name"][:34], g) for g, k in gaps)) if gaps else ""))
    if a.json:
        json.dump(dict(pieces=n, components=nc, floating=[pieces[i]["name"] for i in floating], passed=bool(nc == 1 and aorta)),
                  open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
