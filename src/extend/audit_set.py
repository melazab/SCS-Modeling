"""Acceptance audit of an anatomy STL set (anatomy_spec.toml [acceptance]).

    src/extend/.venv/bin/python src/extend/audit_set.py SET_DIR [--workers 10] [--no-pockets]

Per body: open edges and pinch (non-manifold) edges after an exact weld,
connected pieces and voids, crumbs (< min_piece_mm3) and slivers (mean
thickness 2V/A < min_mean_thickness_mm). Across bodies of different tissues:
overlap volume. For the whole set: enclosed pockets (voids of the union of all
bodies). Writes SET_DIR/audit.json and prints a pass/fail summary.
"""
import argparse
import glob
import itertools
import json
import os
import sys
import time
import tomllib
from multiprocessing import Pool

import numpy as np
import manifold3d as m3

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

ACC = tomllib.load(open(os.path.join(HERE, "anatomy_spec.toml"), "rb"))["acceptance"]
MULTI = ("neuro_blood_in_fat", "neuro_blood_next_to_WM")     # one file, several vessels by design


def body(path):
    stem = os.path.basename(path)[:-4]
    tri = mk.read_tri(path)
    V, T = mk.weld(tri, 0)
    E = np.sort(np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], axis=1)
    _, cnt = np.unique(E[:, 0] * np.int64(len(V)) + E[:, 1], return_counts=True)
    rec = dict(file=os.path.basename(path), tissue=mk.pipe_of(stem), triangles=int(len(T)),
               open_edges=int((cnt == 1).sum()), pinch_edges=int((cnt > 2).sum()))
    M = mk.manifold(V, T)
    rec["valid"] = M.status() == m3.Error.NoError
    if rec["valid"]:
        comps = M.decompose()
        vols = [c.volume() for c in comps]
        rec["volume_mm3"] = round(M.volume(), 3)
        rec["pieces"] = sum(v > 0 for v in vols)
        rec["voids"] = sum(v < 0 for v in vols)
        rec["crumbs"] = sum(0 < v < ACC["min_piece_mm3"] for v in vols)
        rec["slivers"] = sum(v > 0 and 2 * v / max(c.surface_area(), 1e-12) < ACC["min_mean_thickness_mm"]
                             for v, c in zip(vols, comps))
        rec["genus"] = M.genus()
        rec["bbox"] = np.array(M.bounding_box()).round(3).tolist()
    return rec


def overlap(args):
    pa, pb = args
    A, _ = mk.load_manifold(pa)
    B, _ = mk.load_manifold(pb)
    return os.path.basename(pa), os.path.basename(pb), (A ^ B).volume()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("set_dir")
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--no-pockets", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    paths = sorted(glob.glob(os.path.join(a.set_dir, "*.STL")))
    with Pool(a.workers) as pool:
        recs = pool.map(body, paths)
    by = {r["file"]: r for r in recs}
    # overlaps between different tissues whose boxes meet
    pairs = []
    for ra, rb in itertools.combinations(recs, 2):
        if ra["tissue"] == rb["tissue"] or not (ra.get("valid") and rb.get("valid")):
            continue
        A, B = np.array(ra["bbox"]).reshape(2, 3), np.array(rb["bbox"]).reshape(2, 3)
        if np.all(A[0] <= B[1]) and np.all(B[0] <= A[1]):
            pairs.append((os.path.join(a.set_dir, ra["file"]), os.path.join(a.set_dir, rb["file"])))
    with Pool(a.workers) as pool:
        ov = pool.map(overlap, pairs, chunksize=4)
    overlaps = [dict(a=x, b=y, mm3=round(v, 4)) for x, y, v in ov if v > 1e-3]
    pockets = None
    if not a.no_pockets:
        Ms = [mk.load_manifold(p)[0] for p in paths if by[os.path.basename(p)].get("valid")]
        U = m3.Manifold.batch_boolean(Ms, m3.OpType.Add)
        vv = sorted((c.volume() for c in U.decompose() if c.volume() < 0))
        pockets = dict(count=len(vv), total_mm3=round(-sum(vv), 3), largest_mm3=round(-vv[0], 3) if vv else 0.0)
    fails = dict(
        not_closed=[r["file"] for r in recs if r["open_edges"]],
        pinch_edges=[(r["file"], r["pinch_edges"]) for r in recs if r["pinch_edges"]],
        invalid=[r["file"] for r in recs if not r.get("valid")],
        several_pieces=[(r["file"], r["pieces"]) for r in recs if r.get("pieces", 1) > 1 and not any(m in r["file"] for m in MULTI)],
        voids=[(r["file"], r["voids"]) for r in recs if r.get("voids")],
        crumbs=[(r["file"], r["crumbs"]) for r in recs if r.get("crumbs")],
        slivers=[(r["file"], r["slivers"]) for r in recs if r.get("slivers")],
        overlaps=overlaps,
        pockets_over_limit=(pockets["total_mm3"] if pockets and pockets["total_mm3"] > ACC["pockets_mm3"] else None))
    out = dict(set=a.set_dir, bodies=len(recs), pairs_checked=len(pairs), pockets=pockets, fails=fails, per_body=recs,
               seconds=round(time.time() - t0, 1))
    json.dump(out, open(os.path.join(a.set_dir, "audit.json"), "w"), indent=1)
    print("%d bodies, %d tissue pairs checked, %.0f s" % (len(recs), len(pairs), time.time() - t0))
    for k, v in fails.items():
        n = (len(v) if isinstance(v, list) else (0 if v is None else 1))
        print("  %-20s %s %s" % (k, "PASS" if n == 0 else "FAIL", "" if n == 0 else (v[:6] if isinstance(v, list) else v)))
    if pockets:
        print("  pockets: %d enclosed, %.3f mm3 total, largest %.3f mm3" % (pockets["count"], pockets["total_mm3"], pockets["largest_mm3"]))


if __name__ == "__main__":
    main()
