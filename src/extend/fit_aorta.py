"""Move RADO's thoracic aorta just clear of the vertebral bodies and discs.

    src/extend/.venv/bin/python src/extend/fit_aorta.py [--set DIR] [--bone DIR] [--out DIR] [--clear 0.3]

RADO's aorta overlaps the lower bodies and discs (26 mm3 into its T11 body
already in RADO); the partition then cut a groove in the bone along it (vertical
ridges). In the body the aorta lies against the column without
indenting it. Each 2 mm stretch of aorta is moved away from the cord axis, in
the plane of the cross-section, by the smallest shift that clears the bone by
--clear mm; the shifts are smoothed along the cord (max-filter, then Gaussian),
so the aorta moves as one smooth tube. Written to the bone-fixes directory,
which assemble_set.py lets override the set.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

PREFIX = "T8-10 - "
AORTA = "Thoracic_aorta-1__extended_up4"


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"))
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_bone"))
    ap.add_argument("--clear", type=float, default=0.3)
    a = ap.parse_args()
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    files = sorted(glob.glob(os.path.join(a.bone, PREFIX + "V1-*.STL"))) + sorted(glob.glob(os.path.join(a.set, PREFIX + "T_disk*.STL")))
    bone = [mk.load_manifold(f)[0] for f in files]
    import manifold3d as m3
    B = m3.Manifold.batch_boolean(bone, m3.OpType.Add)
    Bt = mk.manifold_tri(B)
    tester = mk.InsideTester(*mk.weld(Bt.astype(np.float64), 0))
    tri = mk.read_tri(os.path.join(a.set, PREFIX + AORTA + ".STL"))
    V, T = mk.weld(tri, 0)
    s = frame.s_of(V)
    p, t, eu, ev = frame.at(s)
    u, v = ((V - p) * eu).sum(1), ((V - p) * ev).sum(1)
    bins = np.arange(s.min(), s.max() + 2.0, 2.0)
    shift = np.zeros(len(bins))
    for i, b in enumerate(bins):
        m = np.abs(s - b) < 1.5
        if not m.any():
            continue
        cu, cv = u[m].mean(), v[m].mean()
        d = np.array([cu, cv]) / np.hypot(cu, cv)
        lo, hi = 0.0, 8.0
        X = V[m]
        dd = d[0] * eu[m] + d[1] * ev[m]
        if not tester(X).any():
            # already clear of bone here; check the margin
            if not tester(X - a.clear * dd).any():
                continue
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if tester(X + mid * dd - a.clear * dd).any():
                lo = mid
            else:
                hi = mid
        shift[i] = hi
    sh = gaussian_filter1d(maximum_filter1d(shift, 5), 2.0)
    sv = np.interp(s, bins, sh)
    cu = np.interp(s, bins, [np.mean(u[np.abs(s - b) < 1.5]) if (np.abs(s - b) < 1.5).any() else 0 for b in bins])
    cvv = np.interp(s, bins, [np.mean(v[np.abs(s - b) < 1.5]) if (np.abs(s - b) < 1.5).any() else 0 for b in bins])
    nrm = np.hypot(cu, cvv)
    du, dv = cu / nrm, cvv / nrm
    V2 = V + (sv * du)[:, None] * eu + (sv * dv)[:, None] * ev
    os.makedirs(a.out, exist_ok=True)
    mk.write_stl(os.path.join(a.out, PREFIX + AORTA + ".STL"), V2[T], b"src/extend/fit_aorta.py")
    M2 = mk.manifold(V2, T)
    print("aorta moved up to %.2f mm (median of moved stretches %.2f); overlap with bone %.3f -> %.3f mm3" % (
        sh.max(), np.median(sh[sh > 0.01]) if (sh > 0.01).any() else 0, (mk.manifold(V, T) ^ B).volume(), (M2 ^ B).volume()))
    # do the arterial connections still reach it?
    for f in sorted(glob.glob(os.path.join(a.set, PREFIX + "connection*.STL"))):
        C, _ = mk.load_manifold(f)
        print("  %-24s overlap with aorta %.2f mm3" % (os.path.basename(f)[8:-4], (C ^ M2).volume()))


if __name__ == "__main__":
    main()
