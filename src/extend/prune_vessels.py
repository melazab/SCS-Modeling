"""Remove vasculature that does not make sense, before the partition (so nothing is left as a void).

    src/extend/.venv/bin/python src/extend/prune_vessels.py [--set DIR]      # DIR: the assembled set, edited in place

The partition gives grey, white, ganglia, sympathetic chain and roots priority over blood, so wherever one of
them crosses a vessel it cuts it. In v7 that left 71 vessel ends touching nothing inside the model.
Here each vessel is cut the same way first, and then:
  - canal vessels (RADO's longitudinal vessels in the epidural fat and on the cord, one tube each): a tube that
    comes out in pieces (crossed by a root, a ganglion, ...) is dropped whole -- a vein stopping at every root
    is not anatomy; an uninterrupted one is kept unchanged;
  - RADO's transverse "bri" vessels in the ventral epidural fat: dropped (short stubs that end in the fat);
  - a segmental artery (RADO's connection* bodies, aorta to spinal nerve) that ends more than NO_NERVE_MM from
    every spinal nerve: dropped. The others end 0.3-1.1 mm from theirs; the top level's copies end 24-25 mm from
    any, as the nerve they would reach (T5) is not in the model;
  - every other vessel (aorta and its branches, intercostals, radicular vessels along the roots): the piece that
    stays attached (the largest) is kept, cut where the crossing tissue starts; detached fragments are dropped.
The set is edited in place (a symlink becomes a real file; dropped bodies are removed); the decisions go to
prune_vessels.json.
"""
import argparse
import glob
import json
import os
import sys

import manifold3d as m3
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
CANAL_VESSELS = ("neuro_blood_in_fat-1", "neuro_blood_next_to_WM-1")
STUBS = ("blood_bri",)
# RADO's vessels running between levels ~35 mm lateral, beside the transverse processes: Cramer's segmental arteries
# link level to level only inside the canal (the spinal branch's ascending and descending branches, p. 32,
# Fig. 2-4); these hooks have no textbook counterpart and ended inside the nerves
HOOKS = ("newBloodAorta",)
SEGMENTAL = ("connection",)
NO_NERVE_MM = 5.0
HIGHER = ("grey", "white", "drg", "sympathetic", "root")
MIN_FRAGMENT_MM3 = 0.05


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    higher = [mk.load_manifold(f)[0] for f in files if mk.pipe_of(os.path.basename(f)[:-4]) in HIGHER]
    H = m3.Manifold.batch_boolean(higher, m3.OpType.Add)
    nerves = cKDTree(np.vstack([mk.read_tri(f).reshape(-1, 3) for f in files if mk.pipe_of(os.path.basename(f)[:-4]) == "root"]))
    hb = np.array(H.bounding_box())
    report = dict(dropped=[], pruned={}, kept=[])
    for f in files:
        name = os.path.basename(f)[len(PREFIX):-4]
        if mk.pipe_of(name) != "blood":
            continue
        if any(k in name for k in STUBS):
            os.remove(f)
            report["dropped"].append(dict(body=name, why="transverse stub in the ventral epidural fat (ends in the fat)"))
            print("  %-48s dropped: transverse stub" % name[:48])
            continue
        if name.startswith(HOOKS):
            os.remove(f)
            report["dropped"].append(dict(body=name, why="runs between levels beside the transverse processes: no textbook counterpart"))
            print("  %-48s dropped: lateral vessel between levels" % name[:48])
            continue
        if name.startswith(SEGMENTAL):
            d = float(nerves.query(mk.read_tri(f).reshape(-1, 3))[0].min())
            if d > NO_NERVE_MM:
                os.remove(f)
                report["dropped"].append(dict(body=name, why="segmental artery that reaches no spinal nerve (%.1f mm from the nearest)" % d))
                print("  %-48s dropped: reaches no spinal nerve (%.1f mm)" % (name[:48], d))
                continue
        M, _ = mk.load_manifold(f)
        tubes = sorted(M.decompose(), key=lambda c: -c.volume())
        canal = any(name.startswith(k) for k in CANAL_VESSELS)
        keep, notes = [], []
        for i, tube in enumerate(tubes):
            cut = tube - H if np.all(np.array(tube.bounding_box())[:3] <= hb[3:]) else tube
            pieces = sorted((c for c in cut.decompose() if c.volume() > MIN_FRAGMENT_MM3), key=lambda c: -c.volume())
            if canal:
                if len(pieces) <= 1:
                    keep.append(tube)
                else:
                    notes.append("tube %d (%.1f mm3) crossed: %d pieces -> dropped" % (i, tube.volume(), len(pieces)))
            else:
                if not pieces:
                    notes.append("piece %d (%.1f mm3) entirely inside higher tissues -> dropped" % (i, tube.volume()))
                    continue
                if len(pieces) == 1 and abs(pieces[0].volume() - tube.volume()) < 1e-3:
                    keep.append(tube)
                else:
                    keep.append(pieces[0])
                    lost = tube.volume() - pieces[0].volume()
                    notes.append("piece %d: kept its attached part %.1f mm3, dropped %d detached fragment(s) and %.2f mm3 under higher tissues"
                                 % (i, pieces[0].volume(), len(pieces) - 1, lost))
        if not notes:
            report["kept"].append(name)
            continue
        if not keep:
            os.remove(f)
            report["dropped"].append(dict(body=name, why="; ".join(notes)))
            print("  %-48s dropped: %s" % (name[:48], "; ".join(notes)))
            continue
        out = m3.Manifold.compose(keep) if len(keep) > 1 else keep[0]
        tri = mk.manifold_tri(out)
        os.remove(f)                                      # a symlink into a build directory: write a real file
        mk.write_stl(f, tri, b"src/extend/prune_vessels.py")
        report["pruned"][name] = notes
        print("  %-48s %s" % (name[:48], "; ".join(notes)))
    json.dump(report, open(os.path.join(a.set, "prune_vessels.json"), "w"), indent=1)
    print("vessels: %d dropped, %d pruned, %d unchanged" % (len(report["dropped"]), len(report["pruned"]), len(report["kept"])))


if __name__ == "__main__":
    main()
