"""What each CSF, root and DRG surface touches, in a conformal (or preview-partition) set, and where it touches a
tissue it must not.

    src/extend/.venv/bin/python studies/normal_spine/quality/interfaces.py SET_DIR [--json OUT] [--tol MM]

A conformal set's bodies share their interfaces to within microns but not triangle for triangle, so contact is
geometric: for every face of a checked body, its centre's distance to each neighbouring body's surface
(vtkDistancePolyDataFilter); the nearest body within TOL is the neighbour, none within TOL is "open" (the outside,
or a gap). Tissues are the FEM's (tissue_map via meshkit.pipe_of).

Rules (FAIL lists clusters over MIN_AREA_MM2 with centre, area and bodies; smaller ones are specks):
  * CSF touches only root, drg, dura, white, grey, csf -- it is wrapped by dura.
  * Root and DRG never touch fat, bone or disc: a root surface against fat is a stub out of its sheath.
  * Nothing is open (touches no body) except on the build's declared end planes (--ends, trim_ends.json: the
    canal's two cut ends and each nerve's lateral cut end; a face within END_PLANE_MM of the plane and inside its
    radius + 0.5 mm). Open elsewhere is a gap in the partition or a stub.
  * Each ganglion has exactly two root bodies: its dorsal root (cord to ganglion) and its spinal nerve with the ventral
    root. Fewer means roots that should only pass each other were fused.
"""
import argparse
import glob
import json
import multiprocessing
import os
import sys
from collections import defaultdict

import numpy as np
import vtk
from vtk.util import numpy_support as ns

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk  # noqa: E402

CSF_OK = {"root", "drg", "dura", "white", "grey", "csf"}
NERVE_BAD = {"epidural", "vertebra", "disc"}
CHECKED = ("csf", "root", "drg")
MIN_AREA_MM2 = 0.05
REACH_MM = 0.1                           # neighbours farther than this (>> --tol) are "open" either way
END_PLANE_MM = 0.05
PROXIMAL_SLEEVE_U_MM = 14.0              # inside |u| < 14 mm (sac wall to DRG), roots must be fully wrapped in CSF, never exposed to dura


def tissue_of(path):
    stem = os.path.basename(path)[:-4].split(" - ", 1)[-1]
    for s in (stem, stem.replace("__conformal", "")):
        t = mk.pipe_of(s)
        if t:
            return t
    return None


def polydata(tri):
    pts = vtk.vtkPoints(); pts.SetData(ns.numpy_to_vtk(tri.reshape(-1, 3).astype(float), deep=True))
    ids = np.c_[np.full(len(tri), 3), np.arange(3 * len(tri)).reshape(-1, 3)].ravel().astype(np.int64)
    cells = vtk.vtkCellArray(); cells.ImportLegacyFormat(ns.numpy_to_vtkIdTypeArray(ids, deep=True))
    pd = vtk.vtkPolyData(); pd.SetPoints(pts); pd.SetPolys(cells)
    return pd


def centre_distance(tri_a, pd_b):
    """Unsigned distance from each face centre of tri_a to surface pd_b."""
    c = tri_a.mean(1)
    pts = vtk.vtkPoints(); pts.SetData(ns.numpy_to_vtk(c.astype(float), deep=True))
    q = vtk.vtkPolyData(); q.SetPoints(pts)
    f = vtk.vtkImplicitPolyDataDistance(); f.SetInput(pd_b)
    out = vtk.vtkDoubleArray(); out.SetNumberOfTuples(len(c))
    f.FunctionValue(ns.numpy_to_vtk(c.astype(float), deep=True), out)
    return np.abs(ns.vtk_to_numpy(out))


def area(tri):
    return 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)


def clusters(tri, link=0.3):
    """Groups of faces whose centres are within link mm of each other (single linkage)."""
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    c = tri.mean(1)
    if len(c) == 1:
        return [np.array([0])]
    m = cKDTree(c).sparse_distance_matrix(cKDTree(c), link, output_type="coo_matrix")
    n, lab = connected_components(m, directed=False)
    return [np.flatnonzero(lab == i) for i in range(n)]


CHUNK = 8000
WORK = {}


def neighbours(job):
    """The tissue nearest each of a chunk of f's faces, "open" where nothing is within the tolerance."""
    f, idx = job
    T, files, tol = WORK["tri"][f][idx], WORK["files"], WORK["tol"]
    lo, hi = T.reshape(-1, 3).min(0), T.reshape(-1, 3).max(0)
    best = np.full(len(T), np.inf); who = np.full(len(T), -1)
    cand = [g for g in files if g != f and (WORK["box"][g][0] <= hi + tol).all() and (WORK["box"][g][1] >= lo - tol).all()]
    for k, g in enumerate(cand):
        G = WORK["tri"][g]                                               # only g's faces that can be within reach
        G = G[(G.min(1) <= hi + REACH_MM).all(1) & (G.max(1) >= lo - REACH_MM).all(1)]
        if not len(G):
            continue
        d = centre_distance(T, polydata(G))
        m = d < best
        best[m], who[m] = d[m], k
    return np.array([WORK["tis"][cand[k]] if (k >= 0 and best[i] <= tol) else "open" for i, k in enumerate(who)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("set")
    ap.add_argument("--json")
    ap.add_argument("--tol", type=float, default=0.01)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--ends", required=True, help="trim_ends.json of the set's build (the declared end planes)")
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.set, "*.STL")) + glob.glob(os.path.join(a.set, "*.stl")))
    tri = {f: mk.read_tri(f) for f in files}
    tis = {f: tissue_of(f) for f in files}
    box = {f: (t.reshape(-1, 3).min(0), t.reshape(-1, 3).max(0)) for f, t in tri.items()}
    ends = [(np.array(r["point"]), np.array(r["normal"]) / np.linalg.norm(r["normal"]), r["radius"] + 0.5)
            for r in json.load(open(a.ends))["regions"]]

    cl_path = os.path.join(a.set, "centreline.json")
    frame = None
    if os.path.isfile(cl_path):
        import build_canal as bc
        frame = bc.Frame(json.load(open(cl_path)))

    def on_end_plane(c):
        for p, n, rad in ends:
            d = c - p; h = d @ n
            if abs(h) < END_PLANE_MM and np.linalg.norm(d - h * n) < rad:
                return True
        return False
    chunks = []
    for f in files:
        if tis[f] in CHECKED:
            order = np.lexsort(np.round(tri[f].mean(1) / 4.0).T)         # spatially compact chunks meet few neighbours
            chunks += [(f, order[i:i + CHUNK]) for i in range(0, len(order), CHUNK)]
    WORK.update(files=files, tri=tri, tis=tis, box=box, tol=a.tol, pds={})
    near = {f: np.empty(len(tri[f]), "U12") for f in files if tis[f] in CHECKED}
    with multiprocessing.get_context("fork").Pool(a.workers) as pool:
        for (f, idx), nb in zip(chunks, pool.imap(neighbours, chunks)):
            near[f][idx] = nb
    pair_area = defaultdict(float)
    bad = defaultdict(list)
    for f in files:
        if tis[f] not in CHECKED:
            continue
        T, nb = tri[f], near[f]
        A = area(T)
        for t in np.unique(nb):
            pair_area[(tis[f], t)] += float(A[nb == t].sum())
        C = T.mean(1)
        u_abs = None
        if frame is not None and tis[f] == "root":
            s_c = frame.s_of(C)
            p_c, _, eu_c, _ = frame.at(s_c)
            u_abs = np.abs(((C - p_c) * eu_c).sum(1))
        for i, t in enumerate(nb):
            if t == "open" and on_end_plane(C[i]):
                continue
            if t == "open" or (tis[f] == "csf" and t not in CSF_OK) or (tis[f] != "csf" and t in NERVE_BAD):
                bad[(tis[f], t)].append((f, i))
            elif tis[f] == "root" and t == "dura" and u_abs is not None and u_abs[i] < PROXIMAL_SLEEVE_U_MM:
                bad[("root", "dura_proximal")].append((f, i))
    print("contact area by tissue pair (mm2), tolerance %.3f mm:" % a.tol)
    for (t1, t2), A in sorted(pair_area.items()):
        print("  %-6s %-12s %12.2f" % (t1, t2, A))
    report = dict(set=a.set, tol_mm=a.tol, pairs={"%s|%s" % k: round(v, 3) for k, v in pair_area.items()}, violations={})
    ok = True
    for (t1, t2), refs in sorted(bad.items()):
        T = np.array([tri[f][i] for f, i in refs])
        rows = []
        for g in clusters(T):
            rows.append(dict(area_mm2=round(float(area(T[g]).sum()), 4), centre=np.round(T[g].reshape(-1, 3).mean(0), 2).tolist(),
                             faces=int(len(g)), bodies=sorted({os.path.basename(refs[x][0])[8:80] for x in g})))
        rows.sort(key=lambda r: -r["area_mm2"])
        big = [r for r in rows if r["area_mm2"] >= MIN_AREA_MM2]
        ok &= not big
        report["violations"]["%s|%s" % (t1, t2)] = rows
        print("\n%s %s against %s: %d clusters, %d over %.2f mm2, total %.3f mm2"
              % ("FAIL" if big else "specks", t1, t2, len(rows), len(big), MIN_AREA_MM2, sum(r["area_mm2"] for r in rows)))
        for r in rows[:15]:
            print("   %8.4f mm2 at %s  %s" % (r["area_mm2"], r["centre"], "; ".join(r["bodies"])[:120]))
    n_root, n_drg = sum(v == "root" for v in tis.values()), sum(v == "drg" for v in tis.values())
    report["root_bodies"] = dict(found=n_root, expected=2 * n_drg)
    ok &= n_root == 2 * n_drg
    print("\n%s root bodies: %d, expected %d (two per ganglion)" % ("PASS" if n_root == 2 * n_drg else "FAIL", n_root, 2 * n_drg))
    report["pass"] = bool(ok)
    print("\nINTERFACES", "PASS" if ok else "FAIL")
    if a.json:
        json.dump(report, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
