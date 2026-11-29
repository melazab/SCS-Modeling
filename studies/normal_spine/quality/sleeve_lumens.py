"""Every root sleeve's lumen, measured on a conformal set. At stations along each spinal nerve the dura's
cross-section must be one closed ring around the nerve (an annulus): round where the design is round (the funnel
before the ganglion, the epineurium past it), its wall WALL_MM thick, and its lumen completely filled by the
tissues the partition put there (CSF, roots, ganglion) -- no unassigned gap.

    src/extend/.venv/bin/python studies/normal_spine/quality/sleeve_lumens.py [CONFORMAL_DIR] [OUT_JSON]

Per station: ring (annulus / open / solid / missing), lumen and outer circularity (4 pi A / P^2; 1 for a circle),
wall thickness (min / median / max, mm, from each lumen vertex to the outer loop) and the lumen's fill (share of its
area covered by the other tissues' sections).
"""
import glob
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402
import nerve_sleeve as NS  # noqa: E402
import manifold3d as m3  # noqa: E402

C = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_conformal")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "sleeve_lumens.json")
SET = os.path.join(ROOT, "fem/out/geometry/normal_t6_t11")
fr = bc.Frame(json.load(open(os.path.join(SET, "centreline.json"))))
FILL = ("csf", "root", "drg", "blood", "sympathetic")


def area(P):
    x, y = P[:, 0], P[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def perimeter(P):
    return float(np.linalg.norm(np.roll(P, -1, axis=0) - P, axis=1).sum())


def inside(P, q):
    x, y = P[:, 0], P[:, 1]
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    c = ((y > q[1]) != (y2 > q[1])) & (q[0] < (x2 - x) * (q[1] - y) / np.where(y2 != y, y2 - y, 1e-30) + x)
    return bool(c.sum() % 2)


def seg_dist(Q, P):
    """distance from each point of Q to the closed polyline P"""
    A, B = P, np.roll(P, -1, axis=0)
    AB = B - A
    t = np.clip(((Q[:, None, :] - A[None]) * AB[None]).sum(-1) / np.maximum((AB * AB).sum(-1), 1e-30)[None], 0, 1)
    X = A[None] + t[..., None] * AB[None]
    return np.linalg.norm(Q[:, None, :] - X, axis=-1).min(1)


bodies = {}
for f in sorted(glob.glob(os.path.join(C, "*.STL"))):
    p = mk.pipe_of(os.path.basename(f)[:-4])
    if p == "dura" or p in FILL:
        bodies.setdefault(p, []).append(mk.load_manifold(f)[0])
dura = m3.Manifold.batch_boolean(bodies["dura"], m3.OpType.Add)
fills = [M for p in FILL for M in bodies.get(p, [])]
rows, flags = [], []
for nv in NS.nerves(SET, fr):
    D, uD = NS.tube_centre(mk.load_manifold(nv["dorsal"])[0], fr, NS.R_DORSAL)
    drg = NS.Ellipsoid(np.unique(mk.read_tri(nv["drg"]).reshape(-1, 3).round(5), axis=0))
    ins = np.linalg.norm(drg.local(D) / drg.r, axis=1) < 1.0
    lo_, hi_ = uD[ins].min(), uD[ins].max()
    Dr = NS.resample(D)
    ur = np.interp(np.arange(len(Dr)), np.linspace(0, len(Dr) - 1, len(uD)), uD)
    tag = "%s%s" % ("L" if nv["side"] == "left" else "R", "%.0f" % nv["s"])
    stations = (("sleeve -4", lo_ - 4.0, "round"), ("sleeve -2.5", lo_ - 2.5, "round"), ("ganglion", 0.5 * (lo_ + hi_), "ganglion"),
                ("past +4", hi_ + 4.0, "merge"), ("past +8", hi_ + 8.0, "round"), ("past +15", hi_ + 15.0, "round"),
                ("end -1", uD[-1] - 1.0, "round"))
    for name, uu, kind in stations:
        k = int(np.argmin(np.abs(ur - uu)))
        P0 = Dr[k]
        tz = Dr[min(k + 4, len(Dr) - 1)] - Dr[max(k - 4, 0)]
        tz /= np.linalg.norm(tz)
        x0 = np.cross(tz, [0, 0, 1.0]); x0 /= np.linalg.norm(x0)
        y0 = np.cross(tz, x0)
        Rm = np.array([x0, y0, tz])
        T = np.column_stack([Rm, -(Rm @ P0)]).tolist()
        box = m3.Manifold.cube([14.0, 14.0, 2.0], True).transform(np.column_stack([Rm.T, P0]).tolist())
        loops = [np.asarray(p) for p in (dura ^ box).transform(T).slice(0.0).to_polygons() if len(p) > 2]
        around = sorted([L for L in loops if inside(L, (0.0, 0.0))], key=lambda L: -abs(area(L)))
        r = dict(nerve=tag, station=name, u=round(float(uu), 2), ring={0: "open or missing", 1: "solid (no lumen)"}.get(len(around), "annulus"))
        if len(around) >= 2:
            outer, hole = around[0], around[1]
            A_h, A_o = abs(area(hole)), abs(area(outer))
            w = seg_dist(hole[:: max(1, len(hole) // 200)], outer)
            filled = 0.0
            for M in fills:
                Mb = M ^ box
                if Mb.is_empty():
                    continue
                for p in Mb.transform(T).slice(0.0).to_polygons():
                    p = np.asarray(p)
                    if len(p) > 2 and inside(hole, p.mean(0)):
                        filled += area(p)
            r.update(lumen_mm2=round(A_h, 3), lumen_circ=round(4 * np.pi * A_h / perimeter(hole) ** 2, 3),
                     outer_circ=round(4 * np.pi * A_o / perimeter(outer) ** 2, 3), wall_min=round(float(w.min()), 3),
                     wall_med=round(float(np.median(w)), 3), wall_max=round(float(w.max()), 3), fill=round(filled / A_h, 4))
            bad = []
            if kind == "round" and r["lumen_circ"] < 0.9:
                bad.append("lumen not round (%.2f)" % r["lumen_circ"])
            if r["wall_min"] < 0.15:
                bad.append("wall down to %.2f mm" % r["wall_min"])
            if abs(r["fill"] - 1) > 0.01:
                bad.append("lumen %.1f%% filled" % (100 * r["fill"]))
            if bad:
                flags.append("%s %s: %s" % (tag, name, "; ".join(bad)))
        else:
            flags.append("%s %s: %s" % (tag, name, r["ring"]))
        rows.append(r)
        print("%-5s %-11s %-16s %s" % (tag, name, r["ring"], " ".join("%s=%s" % (k_, r[k_]) for k_ in
              ("lumen_mm2", "lumen_circ", "outer_circ", "wall_min", "wall_med", "wall_max", "fill") if k_ in r)), flush=True)
json.dump(dict(conformal=C, rows=rows, flags=flags), open(OUT, "w"), indent=1)
print("\n%d stations, %d flagged%s" % (len(rows), len(flags), "".join("\n  " + f for f in flags)))
