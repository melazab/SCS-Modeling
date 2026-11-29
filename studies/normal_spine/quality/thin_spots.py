"""Flaps and slivers: the local thickness of every body of a conformal set. From points spread over each body's
surface (area-weighted, seeded) a ray goes inward along the surface normal; the thickness there is the distance to
the first triangle it meets (exact ray-triangle tests against the triangles within reach, so the answer does not
depend on a spatial index's tolerances). A flap or a feathered edge shows up as a patch of surface under THIN_MM;
a designed thin wall (the dural sleeve, 0.23 mm) does not.

    src/extend/.venv/bin/python studies/normal_spine/quality/thin_spots.py [CONFORMAL_DIR] [OUT_JSON] [--tissues a,b]

Per body: the share of its surface under THIN_MM and under HALF_MM, the thinnest point, and the thin patches
(points within 1 mm of each other grouped) with their size and place (u = +left, v < 0 anterior, s along the column).
Thicknesses over REACH_MM are not resolved (reported as REACH_MM).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

THIN_MM = 0.1
HALF_MM = 0.05
REACH_MM = 0.5
SAMPLES = 20000
CHUNK = 256


def thickness(V, T, X, Nx, start):
    """distance along -Nx from each X to the first triangle other than its own (start), up to REACH_MM"""
    P0, P1, P2 = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    C = (P0 + P1 + P2) / 3.0
    rho = np.sqrt(np.max([((P - C) ** 2).sum(1) for P in (P0, P1, P2)], axis=0))
    E1, E2 = P1 - P0, P2 - P0
    out = np.full(len(X), REACH_MM)
    # triangles whose bounding sphere comes within REACH of the sample: small ones from one tree, the few long ones
    # (long STL triangles reach several mm) from another, so one long triangle does not widen every query
    small = rho <= 0.6
    si, bi = np.nonzero(small)[0], np.nonzero(~small)[0]
    ts = cKDTree(C[si])
    tb = cKDTree(C[bi]) if len(bi) else None
    cs = cb = None
    for i in range(len(X)):
        if i % CHUNK == 0:                                     # candidate lists a chunk at a time (memory)
            Xc = X[i:i + CHUNK]
            cs = ts.query_ball_point(Xc, REACH_MM + 0.6, workers=1)
            cb = tb.query_ball_point(Xc, REACH_MM + rho[bi].max(), workers=1) if tb is not None else [[]] * len(Xc)
        j = i % CHUNK
        idx = np.concatenate([si[np.asarray(cs[j], dtype=np.int64)], bi[np.asarray(cb[j], dtype=np.int64)]])
        idx = idx[(idx != start[i]) & (np.linalg.norm(C[idx] - X[i], axis=1) <= REACH_MM + rho[idx])]
        if len(idx) == 0:
            continue
        d = -Nx[i]
        o = X[i]
        e1, e2 = E1[idx], E2[idx]
        p = np.cross(d, e2)
        det = (e1 * p).sum(1)
        ok = np.abs(det) > 1e-14
        inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
        s = o - P0[idx]
        u = (s * p).sum(1) * inv
        q = np.cross(s, e1)
        v = (q * d).sum(1) * inv
        t = (e2 * q).sum(1) * inv
        hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 1e-6) & (t < out[i])
        if hit.any():
            out[i] = t[hit].min()
    return out


FR = None


def scan(f):
    name = os.path.basename(f)[:-4]
    pipe = mk.pipe_of(name)
    rng = np.random.default_rng(0)                             # the same samples for a body on every run
    V, T = mk.weld(mk.read_tri(f), 1e-7)
    P0, P1, P2 = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    N = np.cross(P1 - P0, P2 - P0)
    A = 0.5 * np.linalg.norm(N, axis=1)
    good = A > 1e-12
    N = N / np.maximum(2 * A, 1e-30)[:, None]
    prob = np.where(good, A, 0) / A[good].sum()
    pick = rng.choice(len(T), size=SAMPLES, replace=True, p=prob)
    r1, r2 = rng.random(len(pick)), rng.random(len(pick))
    s1 = np.sqrt(r1)
    X = (1 - s1)[:, None] * P0[pick] + (s1 * (1 - r2))[:, None] * P1[pick] + (s1 * r2)[:, None] * P2[pick]
    t = thickness(V, T, X, N[pick], pick)
    w = A.sum() / len(pick)                                    # surface area each sample stands for
    thin = t < THIN_MM
    patches = []
    if thin.any():
        Y = X[thin]
        G = cKDTree(Y).sparse_distance_matrix(cKDTree(Y), 1.0)
        nc, lab = connected_components(G, directed=False)
        for c in range(nc):
            m = lab == c
            Z = Y[m].mean(0)
            s = FR.s_of(Z[None])[0]
            p, tt, eu, ev = [q[0] for q in FR.at(np.array([s]))]
            patches.append(dict(area_mm2=round(float(m.sum() * w), 3), min_mm=round(float(t[thin][m].min()), 4),
                                u=round(float((Z - p) @ eu), 1), v=round(float((Z - p) @ ev), 1), s=round(float(s), 1)))
        patches.sort(key=lambda d: -d["area_mm2"])
    rec = dict(tissue=pipe, area_mm2=round(float(A.sum()), 1), thin_share=round(float(thin.mean()), 5),
               half_share=round(float((t < HALF_MM).mean()), 5), min_mm=round(float(t.min()), 4), patches=patches[:15])
    line = "%-62s %-11s thin %.3f%% (<%.2f mm), %.3f%% (<%.2f), min %.3f mm, %d patch(es)%s" % (
        name[:62], pipe, 100 * thin.mean(), THIN_MM, 100 * (t < HALF_MM).mean(), HALF_MM, t.min(), len(patches),
        "; largest " + ", ".join("%.2f mm2 at u %.1f v %.1f s %.1f" % (q["area_mm2"], q["u"], q["v"], q["s"]) for q in patches[:3]) if patches else "")
    return name, rec, line


def main():
    global FR
    ap = argparse.ArgumentParser()
    ap.add_argument("conformal", nargs="?", default=os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_conformal"))
    ap.add_argument("out", nargs="?", default=os.path.join(os.path.dirname(__file__), "thin_spots.json"))
    ap.add_argument("--tissues", default="")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    want = set(t for t in a.tissues.split(",") if t)
    FR = bc.Frame(json.load(open(os.path.join(a.conformal, "centreline.json"))))
    files = [f for f in sorted(glob.glob(os.path.join(a.conformal, "*.STL"))) if not want or mk.pipe_of(os.path.basename(f)[:-4]) in want]
    files.sort(key=lambda f: -os.path.getsize(f))               # the big bodies first, so the pool ends together
    report = {}
    if a.workers > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(a.workers) as pool:
            for name, rec, line in pool.imap_unordered(scan, files):
                report[name] = rec
                print(line, flush=True)
    else:
        for f in files:
            name, rec, line = scan(f)
            report[name] = rec
            print(line, flush=True)
    json.dump(dict(sorted(report.items())), open(a.out, "w"), indent=1)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
