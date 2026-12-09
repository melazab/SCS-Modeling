"""Keep RADO's dural sleeves out of the discs, before the partition.

    src/extend/.venv/bin/python src/extend/fit_sleeves.py [--set DIR]      # DIR: the assembled set, edited in place

RADO's extra meninges at the foramina (additional_menginges-4 and -8 and their copies, u = +-12 mm) reach
12-15 mm3 into the T6/T7, T7/T8 and T8/T9 discs. Dura outranks disc in the partition, so each one notched its
disc. A dural sleeve lies in the
foramen against the disc, not in it: every dura-class body except the canal's own dura is cut by the discs here,
keeping its pieces over MIN_PIECE_MM3. Decisions go to fit_sleeves.json.
"""
import argparse
import glob
import json
import os
import sys

import manifold3d as m3

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
CANAL_DURA = "neuro_Meninges-1"
MIN_PIECE_MM3 = 0.2


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    discs = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if mk.pipe_of(os.path.basename(f)[:-4]) == "disc"],
                                      m3.OpType.Add)
    report = {}
    for f in files:
        name = os.path.basename(f)[len(PREFIX):-4]
        if mk.pipe_of(name) != "dura" or name.startswith(CANAL_DURA):
            continue
        M = mk.load_manifold(f)[0]
        v = (M ^ discs).volume()
        if v < 0.05:
            continue
        cut = M - discs
        keep = [c for c in cut.decompose() if c.volume() > MIN_PIECE_MM3]
        os.remove(f)
        if keep:
            mk.write_stl(f, mk.manifold_tri(m3.Manifold.compose(keep)), b"src/extend/fit_sleeves.py")
        report[name] = dict(inside_discs_mm3=round(v, 2), pieces_kept=len(keep), volume_after_mm3=round(sum(c.volume() for c in keep), 2))
        print("  %-40s %.1f mm3 was inside a disc; %d piece(s) kept" % (name, v, len(keep)))
    json.dump(report, open(os.path.join(a.set, "fit_sleeves.json"), "w"), indent=1)
    print("sleeves: %d cut back by the discs" % len(report))


if __name__ == "__main__":
    main()
