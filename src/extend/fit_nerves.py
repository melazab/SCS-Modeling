"""Clear the stubs where one root branch runs through another and out the far side, before the partition.

    src/extend/.venv/bin/python src/extend/fit_nerves.py [--set DIR]      # DIR: the assembled set, edited in place

Where RADO's root branches join the spinal nerve (AprilRootBranchRoot...DorsolBranch* at u = +-21-26 mm), a branch
runs through the nerve and 0.03-0.24 mm3 of it pokes out the far side. For each root body, the part outside every other
root body and the ganglia that is detached from its main part and smaller than STUB_FRACTION of it (and
STUB_MAX_MM3) is a stub: it is cut away, so the branch ends inside the nerve it joins.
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
STUB_FRACTION, STUB_MAX_MM3, MIN_MM3 = 0.05, 3.0, 0.01


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    roots = [(f, mk.load_manifold(f)[0]) for f in files if mk.pipe_of(os.path.basename(f)[:-4]) == "root"]
    drg = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if mk.pipe_of(os.path.basename(f)[:-4]) == "drg"],
                                    m3.OpType.Add)
    report = {}
    for i, (fa, Ma) in enumerate(roots):
        others = [Mb for j, (fb, Mb) in enumerate(roots) if j != i and (Ma ^ Mb).volume() > MIN_MM3]
        if not others:
            continue
        O = m3.Manifold.batch_boolean(others + [drg], m3.OpType.Add)
        pieces = sorted((c for c in (Ma - O).decompose() if c.volume() > MIN_MM3), key=lambda c: -c.volume())
        stubs = [c for c in pieces[1:] if c.volume() < min(STUB_FRACTION * pieces[0].volume(), STUB_MAX_MM3)]
        if not stubs:
            continue
        M = Ma
        for c in stubs:
            M = M - c
        keep = [c for c in M.decompose() if c.volume() > MIN_MM3]
        os.remove(fa)
        mk.write_stl(fa, mk.manifold_tri(m3.Manifold.compose(keep)), b"src/extend/fit_nerves.py")
        name = os.path.basename(fa)[len(PREFIX):-4]
        report[name] = [round(c.volume(), 3) for c in stubs]
        print("  %-52s %d stub(s) cleared: %s mm3" % (name[:52], len(stubs), report[name]))
    json.dump(report, open(os.path.join(a.set, "fit_nerves.json"), "w"), indent=1)
    print("nerves: %d bodies had stubs cleared" % len(report))


if __name__ == "__main__":
    main()
