"""Measure a column set from scratch: per-vertebra and per-disc wedge, central
heights, and the kyphosis between two endplates.

    src/extend/.venv/bin/python src/extend/check_normal_spine.py SET_DIR [--naming paper|disc] [--json OUT]

Independent of normal_spine.py's internals: planes are fitted in 3D to the
vertebra triangles that touch a disc (and to a disc's free faces at the ends),
and angles are taken between plane normals. Heights are measured along the
mean normal of the two planes through the body's middle (the centroid of the
two contact patches).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
PAPER = {  # level: (vertebra stem, disc below stem); top disc separately
    "T11": ("V1-2", "T_disk_12_Lx-1"), "T10": ("V1-3", "T_disk_11_12x-1"), "T9": ("V1-4", "T_disk_10_11x-1"),
    "T8": ("V1-4__up1", "T_disk_9_10x-1"), "T7": ("V1-4__up2", "T_disk_8_9x-1__up1"),
    "T6": ("V1-4__up3", "T_disk_7_8x-1__up2")}
TOP_DISC = "T_disk_6_7x-1__up3"
ORDER = ["T11", "T10", "T9", "T8", "T7", "T6"]


def tri(d, stem):
    hits = glob.glob(os.path.join(d, PREFIX + stem + ".STL"))
    return mk.read_tri(hits[0]) if hits else None


def plane(points, w):
    c = (points*w[:, None]).sum(0)/w.sum()
    X = (points - c)*np.sqrt(w)[:, None]
    n = np.linalg.svd(X, full_matrices=False)[2][2]
    return c, n


def contact(vert, disc, tol=0.6):
    c = vert.mean(1)
    a = 0.5*np.linalg.norm(np.cross(vert[:, 1] - vert[:, 0], vert[:, 2] - vert[:, 0]), axis=1)
    d, _ = cKDTree(disc.mean(1)).query(c)
    m = d < tol
    return c[m], a[m]


def free(disc, up):
    c = disc.mean(1)
    n = np.cross(disc[:, 1] - disc[:, 0], disc[:, 2] - disc[:, 0])
    a = 0.5*np.linalg.norm(n, axis=1)
    n = n/np.maximum(2*a, 1e-12)[:, None]
    m = (n @ up) > 0.8
    return c[m], a[m]


def ang(n1, n2):
    return float(np.degrees(np.arccos(np.clip(abs(n1 @ n2), -1, 1))))


def measure(d):
    """Endplate planes, per-slab wedge and heights, and the kyphosis of set d."""
    V = {L: tri(d, PAPER[L][0]) for L in ORDER}
    D = {L: tri(d, PAPER[L][1]) for L in ORDER}
    top = tri(d, TOP_DISC)
    up = np.array([0, 0, 1.0])
    planes = []      # inferior to superior: (name, centre, normal)
    planes.append(("T11-T12 disc lower", *plane(*free(D["T11"], -up))))
    for i, L in enumerate(ORDER):
        above = D[ORDER[i + 1]] if i + 1 < len(ORDER) else top
        planes.append(("%s inferior" % L, *plane(*contact(V[L], D[L]))))
        planes.append(("%s superior" % L, *plane(*contact(V[L], above))))
    if top is not None:
        planes.append(("T5-T6 disc upper", *plane(*free(top, up))))
    # orient normals rostrally (along the chain)
    fixed = []
    for k, (nm, c, n) in enumerate(planes):
        ref = (planes[min(k + 1, len(planes) - 1)][1] - planes[max(k - 1, 0)][1])
        fixed.append((nm, c, n if n @ ref > 0 else -n))
    planes = fixed
    rows = []
    for k in range(len(planes) - 1):
        (n1, c1, a1), (n2, c2, a2) = planes[k], planes[k + 1]
        axis = (a1 + a2)/np.linalg.norm(a1 + a2)
        mid = 0.5*(c1 + c2)
        # heights along the axis through the middle, and 15 mm in front/behind (along the
        # sagittal direction in the plane perpendicular to the axis)
        sag = np.cross(np.array([1.0, 0, 0]), axis)
        sag /= np.linalg.norm(sag)

        def h(off):
            p = mid + off*sag
            t1 = ((c1 - p) @ a1)/(axis @ a1)
            t2 = ((c2 - p) @ a2)/(axis @ a2)
            return t2 - t1
        kind = "disc" if ("disc" in n1 or "superior" in n1) else "body"
        front, back = h(15.0), h(-15.0)
        sign = 1.0 if front <= back else -1.0          # + : shorter in front (kyphotic)
        rows.append(dict(slab="%s -> %s" % (n1, n2), kind=kind, wedge_deg=round(sign*ang(a1, a2), 2),
                         height_mid_mm=round(h(0.0), 2), height_front15_mm=round(front, 2), height_back15_mm=round(back, 2)))
    total = ang(planes[1][2], planes[-2][2])       # T11 inferior to T6 superior
    return dict(set=d, slabs=rows, kyphosis_T11inf_to_T6sup_deg=round(total, 2),
                kyphosis_disc_ends_deg=round(ang(planes[0][2], planes[-1][2]), 2),
                planes=[dict(name=nm, centre=c.round(3).tolist(), normal=n.round(6).tolist()) for nm, c, n in planes])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("set_dir")
    ap.add_argument("--json")
    a = ap.parse_args()
    res = measure(a.set_dir)
    rows = res["slabs"]
    for r in rows:
        print("%-44s %-4s wedge %5.2f  height mid %6.2f  front15 %6.2f  back15 %6.2f" % (
            r["slab"], r["kind"], r["wedge_deg"], r["height_mid_mm"], r["height_front15_mm"], r["height_back15_mm"]))
    print("kyphosis T11 inferior -> T6 superior endplate: %.2f deg; disc end to end %.2f deg (+ wedge = shorter in front)" % (
        res["kyphosis_T11inf_to_T6sup_deg"], res["kyphosis_disc_ends_deg"]))
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
