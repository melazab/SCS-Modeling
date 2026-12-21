"""Anatomical labels for a conformal set, in the model's own level names (labels.json in the set).

    src/extend/.venv/bin/python src/extend/label_set.py [DIR]

RADO's template labels its three vertebrae by the disc convention (its V1-2 is "T12"); this model names levels as
the RADO paper does (T6-T11 vertebrae),
in body_aliases.yaml's format ("Vertebra T10", "Disc T10-T11"), so src/freecad/add_vertebra_labels.py finds them.
  vertebrae   by file (V1-2 T11 ... V1-4__up3 T6)
  discs       by file (T_disk_12_Lx T11/T12 ... T_disk_6_7x__up3 T5/T6)
  ganglia     by the disc level they sit at (nerve Tn leaves below vertebra Tn) and side (u = +left)
  spec roots  by the nerve in their name; dorsal root, or ventral root and spinal nerve, by how far out they reach
load_conformal.FCMacro applies the file when it is there.
"""
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

VERTEBRA = {"V1-2": "T11", "V1-3": "T10", "V1-4": "T9", "V1-4__up1": "T8", "V1-4__up2": "T7", "V1-4__up3": "T6"}
DISC = {"T_disk_12_Lx-1": "T11/T12", "T_disk_11_12x-1": "T10/T11", "T_disk_10_11x-1": "T9/T10", "T_disk_9_10x-1": "T8/T9",
        "T_disk_8_9x-1__up1": "T7/T8", "T_disk_7_8x-1__up2": "T6/T7", "T_disk_6_7x-1__up3": "T5/T6"}

NERVE_U_MM = 25.0       # a root body reaching farther lateral than this includes the spinal nerve (ganglia end near 20 mm)


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(mk.C.OUT, "geometry", "normal_t6_t11_conformal")
    fr = bc.Frame(json.load(open(os.path.join(d, "centreline.json"))))
    disc_s = {}
    for f in glob.glob(os.path.join(d, "T8-10 - T_disk*.STL")):
        stem = os.path.basename(f)[8:-4].replace("__conformal", "").replace("__preview", "")
        if stem in DISC:
            disc_s[DISC[stem]] = float(np.median(fr.s_of(mk.read_tri(f).reshape(-1, 3))))
    labels = {}
    for f in sorted(glob.glob(os.path.join(d, "*.STL"))):
        fn = os.path.basename(f)
        stem = fn[8:-4].replace("__conformal", "").replace("__preview", "")    # preview_partition.py names
        pipe = mk.pipe_of(fn[:-4])
        if pipe == "vertebra" and stem in VERTEBRA:
            labels[fn] = "Vertebra %s" % VERTEBRA[stem]            # add_vertebra_labels.py finds "Vertebra T<n>"
        elif pipe == "disc" and stem in DISC:
            labels[fn] = "Disc %s" % DISC[stem].replace("/", "-")
        elif pipe == "drg":
            X = mk.read_tri(f).reshape(-1, 3)
            s = fr.s_of(X); p, t, eu, ev = fr.at(s)
            u = float(np.median(((X - p) * eu).sum(1)))
            level = min(disc_s, key=lambda k: abs(disc_s[k] - float(np.median(s))))
            labels[fn] = "DRG %s %s" % (level.split("/")[0], "left" if u > 0 else "right")
        elif pipe == "root":
            m = re.search(r"-(T\d+)([LR]) spec_(dorsal|ventral)_root", stem)
            if m:
                # conform.py names a fused piece after any one of its parts, so the kind is read from the geometry: the
                # ganglion separates the dorsal root (cord to ganglion) from the nerve, which carries the ventral root
                X = mk.read_tri(f).reshape(-1, 3)
                p, t, eu, ev = fr.at(fr.s_of(X))
                lateral = np.abs(((X - p) * eu).sum(1)).max() > NERVE_U_MM
                labels[fn] = "%s %s %s" % (m.group(1), "left" if m.group(2) == "L" else "right",
                                           "ventral root and spinal nerve" if lateral else "dorsal root")
    json.dump(labels, open(os.path.join(d, "labels.json"), "w"), indent=1)
    print("labels: %d bodies (%s)" % (len(labels), ", ".join(sorted({v.split()[-1] for v in labels.values()}))))


if __name__ == "__main__":
    main()
