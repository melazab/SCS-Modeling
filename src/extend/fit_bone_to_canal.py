"""Widen the bony canal to the new epidural outline by moving bone, not cutting it.

    src/extend/.venv/bin/python src/extend/fit_bone_to_canal.py [--set DIR] [--bone DIR] [--canal DIR] [--out DIR]

The spec's canal (PAM50 sac plus RADO's epidural corridors) is up to ~1.2 mm
wider than RADO's bony canal. Letting the canal tissues cut the bone (priority)
leaves scoops in the backs of the discs and bodies and slits where RADO's old
epidural edges cut too. Instead every vertebra and disc vertex within BAND_MM of
the new epidural outline is moved outward along its ray from the canal centre:
in polar coordinates about the cord centre at its level, r -> R + BAND * ((r -
r0) / (R + BAND - r0))**P, with R the new epidural outer radius in that direction,
r0 = R - MAX_DEPTH_MM. The map is the identity from R + BAND outward and
monotone in r, so it folds nothing; vertebrae and discs get the same map, so they
stay in contact; and nothing is cut. Bone that already lies outside R is left
alone (the map only acts where r < R + BAND and pushes outward).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

BAND_MM = 4.0
MAX_DEPTH_MM = 2.5
P = 1.0
N_ANG = 720


def polar_table(contours):
    """R[j, k]: farthest crossing of the ray at angle k with contour j."""
    th = np.linspace(-np.pi, np.pi, N_ANG, endpoint=False)
    R = np.array([[bc.ray_r(C, t) for t in th] for C in contours])
    return th, R


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"), help="fill_channels.py vertebrae (preferred over the set's)")
    ap.add_argument("--canal", default=os.path.join(g, "normal_t6_t11_canal"))
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_bone_fit"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    z = np.load(os.path.join(a.canal, "sections.npz"))
    S = z["s"]
    th, R = polar_table(z["epidural_outer"])
    files = sorted(glob.glob(os.path.join(a.bone, "*V1-*.STL")))
    files += [f for f in sorted(glob.glob(os.path.join(a.set, "*T_disk*.STL")))]
    report = {}
    for f in files:
        tri = mk.read_tri(f)
        V, T = mk.weld(tri, 0)
        s = frame.s_of(V)
        p, t, eu, ev = frame.at(s)
        u = ((V - p) * eu).sum(1)
        v = ((V - p) * ev).sum(1)
        r = np.hypot(u, v)
        a_ = np.arctan2(v, u)
        # bilinear in (s, angle)
        sj = np.clip(np.interp(s, S, np.arange(len(S))), 0, len(S) - 1.000001)
        j0 = np.floor(sj).astype(int)
        fs = sj - j0
        ak = (a_ + np.pi) / (2 * np.pi) * N_ANG
        k0 = np.floor(ak).astype(int) % N_ANG
        k1 = (k0 + 1) % N_ANG
        fa = ak - np.floor(ak)
        Rn = ((1 - fs) * ((1 - fa) * R[j0, k0] + fa * R[j0, k1]) + fs * ((1 - fa) * R[j0 + 1, k0] + fa * R[j0 + 1, k1]))
        r0 = Rn - MAX_DEPTH_MM
        act = r < Rn + BAND_MM
        deep = act & (r < r0)
        rr = np.where(act, Rn + BAND_MM * np.clip((r - r0) / (Rn + BAND_MM - r0), 0, 1) ** P, r)
        moved = np.abs(rr - r)
        V2 = V.copy()
        scale = np.where(r > 1e-9, rr / np.maximum(r, 1e-9), 1.0)
        V2 = p + (u * scale)[:, None] * eu + (v * scale)[:, None] * ev + ((V - p) * t).sum(1)[:, None] * t
        mk.write_stl(os.path.join(a.out, os.path.basename(f)), V2[T], b"src/extend/fit_bone_to_canal.py")
        report[os.path.basename(f)] = dict(vertices=int(len(V)), moved=int((moved > 1e-6).sum()), max_move_mm=round(float(moved.max()), 3),
                                           inside_new_canal=int((r < Rn).sum()), deeper_than_max=int(deep.sum()))
        print("%-26s moved %6d of %6d vertices, max %.2f mm; %d were inside the new canal (%d deeper than %.1f mm)" % (
            os.path.basename(f)[8:], report[os.path.basename(f)]["moved"], len(V), moved.max(), (r < Rn).sum(), deep.sum(), MAX_DEPTH_MM), flush=True)
    json.dump(dict(band_mm=BAND_MM, max_depth_mm=MAX_DEPTH_MM, bodies=report), open(os.path.join(a.out, "fit_bone_to_canal.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
