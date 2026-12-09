"""Fat filling each intervertebral foramen around its dural root sleeve, out to the foramen's lateral border.

    src/extend/.venv/bin/python src/extend/build_foramen_fat.py [--set DIR] [--bone DIR] [--fit DIR] [--out DIR]

Cramer & Darby (printed pages): the IVF holds the dural root sleeve, vessels and nerves, and "adipose tissue
surrounds all of the listed structures" (p. 51); "approximately one twelfth of the IVF contains a spinal nerve in
the thoracic region" (Ch. 6, Sunderland 1974); "the dural root sleeve becomes continuous with the epineurium of the
spinal nerve at the lateral border of the IVF" (p. 51). So fat fills each IVF around the sleeve,
ending at the IVF's lateral border.

RADO's foramina cannot bound the fat by themselves: without ribs (which form the anterior and inferior borders of
the T1-T10 foramina, Ch. 6) and, at T11, without T12, only 20-65% of the directions across a nerve meet bone
within 9 mm, so a fill out to the bone balloons. RADO itself gives the region of each foramen's contents: its
sleeve bodies (additional_menginges, 1,300-1,550 mm3), which the Cramer sleeve (nerve_sleeve.py) replaces as dura.
That outline, now fat, is the foramen's fat: cut flat at the foramen's lateral border (BORDER_MM past the
ganglion, across the nerve; there the bony walls end, 0-0.4 mm past each ganglion), with the bone and discs (as
fit_bone_canal.py left them) subtracted, so it meets them exactly. Written as epidural fat into --out
(assemble_set.py applies it last); the partition unites it with the epidural cylinder and cuts the sleeve, its CSF,
the roots, ganglion and vessels out of it.
"""
import argparse
import glob
import json
import os
import sys
import time

import manifold3d as m3
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402
import nerve_sleeve as NS  # noqa: E402

PREFIX = "T8-10 - "
RADO_SLEEVE = "additional_menginges"
BORDER_MM = 0.5
MIN_PIECE_MM3 = 0.5


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"))
    ap.add_argument("--fit", default=os.path.join(g, "normal_t6_t11_fit"), help="fit_bone_canal.py output (conformed bone)")
    ap.add_argument("--out", default=None, help="default: --fit")
    a = ap.parse_args()
    out = a.out or a.fit
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    xfun, s_disc = bc.vertebral_position(a.set, frame)
    bfiles = sorted(glob.glob(os.path.join(a.bone, PREFIX + "V1-*.STL"))) + sorted(glob.glob(os.path.join(a.set, PREFIX + "T_disk*.STL")))
    bfiles = [os.path.join(a.fit, os.path.basename(f)) if os.path.exists(os.path.join(a.fit, os.path.basename(f))) else f for f in bfiles]
    bone_M = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in bfiles], m3.OpType.Add)
    blobs = []
    for f in sorted(glob.glob(os.path.join(a.set, PREFIX + RADO_SLEEVE + "*.STL"))):
        X = mk.read_tri(f).reshape(-1, 3)
        s = frame.s_of(X); p, t, eu, ev = frame.at(s)
        blobs.append((f, np.sign(np.median(((X - p) * eu).sum(1))), float(np.median(s))))
    report = {}
    for nv in NS.nerves(a.set, frame):
        side = 1.0 if nv["side"] == "left" else -1.0
        fb = min((b for b in blobs if b[1] == side), key=lambda b: abs(b[2] - nv["s"]))[0]
        D, uD = NS.tube_centre(mk.load_manifold(nv["dorsal"])[0], frame, NS.R_DORSAL)
        drg = NS.Ellipsoid(np.unique(mk.read_tri(nv["drg"]).reshape(-1, 3).round(5), axis=0))
        inside = np.linalg.norm(drg.local(D) / drg.r, axis=1) < 1.0
        u_border = float(uD[inside].max()) + BORDER_MM
        k = int(np.argmin(np.abs(uD - u_border)))
        tb = D[min(k + 3, len(D) - 1)] - D[max(k - 3, 0)]
        tb /= np.linalg.norm(tb)
        blob = mk.load_manifold(fb)[0]
        fat = blob.trim_by_plane((-tb).tolist(), float(-(tb @ D[k]))) - bone_M      # the foramen side of its lateral border
        pieces = sorted(fat.decompose(), key=lambda c: -c.volume())
        keep = [c for c in pieces if c.volume() > MIN_PIECE_MM3]
        fat = m3.Manifold.compose(keep) if keep else m3.Manifold()
        nerve = min(s_disc, key=lambda n: abs((s_disc[n] or 1e9) - nv["s"]))
        tag = "%s%s" % (nerve, "L" if side > 0 else "R")
        mk.write_stl(os.path.join(out, PREFIX + "neuro_EpiduralSpace-foramen-%s.STL" % tag), mk.manifold_tri(fat), b"src/extend/build_foramen_fat.py")
        report[tag] = dict(rado_outline=os.path.basename(fb)[len(PREFIX):-4], u_border=round(u_border, 2), outline_mm3=round(blob.volume(), 1),
                           fat_mm3=round(fat.volume(), 1), pieces=len(keep), crumbs_dropped=len(pieces) - len(keep))
        print("  %-4s fat %.0f mm3 (%d piece(s)) from RADO's %s (%.0f mm3), border at |u| %.1f"
              % (tag, fat.volume(), len(keep), report[tag]["rado_outline"], blob.volume(), u_border), flush=True)
    json.dump(report, open(os.path.join(out, "build_foramen_fat.json"), "w"), indent=1)
    print("foramen fat: %d foramina (%.0f s) -> %s" % (len(report), time.time() - t0, out))


if __name__ == "__main__":
    main()
