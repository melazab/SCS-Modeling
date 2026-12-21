"""One smooth sympathetic trunk per side, in place of RADO's overlapping straight segments.

    src/extend/.venv/bin/python src/extend/build_trunk.py [--set DIR] [--out DIR]      # OUT: the bone/fixes directory

RADO builds each sympathetic trunk from 7 straight tubes (neuro_sympathetic_a-*, radius 0.76 mm, ~28 mm long), one
per level, each overlapping the next by ~1 mm at a slightly different angle, so every junction between levels shows
a collar. Cramer &
Darby draw the thoracic sympathetic trunk as one continuous cord with a ganglion at each level (Ch. 10). Here each
side's segment axes are joined into one centreline (where two segments overlap their axes are averaged), smoothed by
a cubic smoothing spline and swept as one tube of the segments' own median radius. RADO's ganglia and rami are kept
as they are; the segments are listed in dropped.json, which assemble_set.py reads, beside fit_rami.py's entries.
Runs after fit_rami.py (it appends to that dropped.json).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.interpolate import make_smoothing_spline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

PREFIX = "T8-10 - "
SEGMENT = "neuro_sympathetic_a-"
STEP_MM = 0.25
SMOOTH_LAM = 8.0                     # smoothing-spline penalty on the centreline (mm^3); removes segment kinks while staying centered in ganglia


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_bone"))
    a = ap.parse_args()
    fr = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    sides = {"left": [], "right": []}
    for f in sorted(glob.glob(os.path.join(a.set, PREFIX + SEGMENT + "*.STL"))):
        tri = mk.read_tri(f)
        C, r = mk.tube_centreline(tri, 0.5)
        s = fr.s_of(C)
        p, t, eu, ev = fr.at(s)
        side = "left" if np.median(((C - p) * eu).sum(1)) > 0 else "right"
        o = np.argsort(s)
        sides[side].append((os.path.basename(f)[len(PREFIX):-4], C[o], s[o], r))
    dropped_path = os.path.join(a.out, "dropped.json")
    dj = json.load(open(dropped_path)) if os.path.exists(dropped_path) else dict(dropped=[])
    report = {}
    for side, segs in sides.items():
        segs.sort(key=lambda q: q[2][0])
        # resample every segment's axis on a common s grid; where two overlap, average them
        s_lo, s_hi = min(q[2][0] for q in segs), max(q[2][-1] for q in segs)
        grid = np.arange(s_lo, s_hi + 1e-9, STEP_MM)
        acc, cnt = np.zeros((len(grid), 3)), np.zeros(len(grid))
        for _, C, s, r in segs:
            m = (grid >= s[0]) & (grid <= s[-1])
            for k in range(3):
                acc[m, k] += np.interp(grid[m], s, C[:, k])
            cnt[m] += 1
        ok = cnt > 0
        grid, P = grid[ok], acc[ok] / cnt[ok, None]
        Ps = np.column_stack([make_smoothing_spline(grid, P[:, k], lam=SMOOTH_LAM)(grid) for k in range(3)])
        r = float(np.median([q[3] for q in segs]))
        V, T = mk.tube_mesh(Ps, r, n=40)
        M = mk.manifold(V, T)
        name = "neuro_sympathetic_a-trunk_%s" % side
        mk.write_stl(os.path.join(a.out, PREFIX + name + ".STL"), V[T], b"src/extend/build_trunk.py")
        dev = float(np.linalg.norm(Ps - P, axis=1).max())
        report[name] = dict(segments=[q[0] for q in segs], radius_mm=round(r, 3), length_mm=round(float(np.linalg.norm(np.diff(Ps, axis=0), axis=1).sum()), 1),
                            max_shift_from_rado_axis_mm=round(dev, 3), volume_mm3=round(M.volume(), 1))
        for q in segs:
            if q[0] not in dj["dropped"]:
                dj["dropped"].append(q[0])
        print("  %-36s %d segments -> one tube r %.2f, %.0f mm, axis moved <= %.2f mm" % (name, len(segs), r, report[name]["length_mm"], dev))
    dj["trunks"] = report
    json.dump(dj, open(dropped_path, "w"), indent=1)
    print("trunk: one smooth tube per side")


if __name__ == "__main__":
    main()
