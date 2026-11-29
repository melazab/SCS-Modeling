"""The vasculature alone, colored by connection: everything joined to the aorta dark red, anything floating cyan.

    src/extend/.venv/bin/python studies/normal_spine/quality/vessel_views.py SET_DIR OUT.png [--partition] [--level T8]

Panels: the whole tree from above the top end, from behind-left, and two close-ups of one
level (from behind, and looking down the cord with the dura's position drawn as a thin ring) where the radicular
arteries, the ring around the cord and the epidural ring meet. --partition shows each vessel as the conform will
leave it (cut by root, ganglion, chain and cord).
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../.."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import build_canal as bc  # noqa: E402
import vessel_tree as vt  # noqa: E402

RED, CYAN = (0.72, 0.08, 0.08), (0.0, 0.75, 0.95)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("set")
    ap.add_argument("out")
    ap.add_argument("--partition", action="store_true")
    ap.add_argument("--level", default="T8")
    a = ap.parse_args()
    import pyvista as pv
    from PIL import Image, ImageDraw
    fr = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    canal = os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_canal")
    s0 = json.load(open(os.path.join(canal, "build_canal.json")))["disc_s"][a.level] + 6.0
    Z = np.load(os.path.join(canal, "sections.npz"))
    pieces = vt.blood_pieces(a.set, a.partition)
    lab, main_c, _ = vt.components(pieces)
    n_float = int((lab != main_c).sum())
    s_all = np.concatenate([fr.s_of(p["V"][:: max(1, len(p["V"]) // 200)]) for p in pieces])
    top = float(np.percentile(s_all, 99))
    W, H = 900, 760
    tiles = []

    def plot(cam, focus, up, title, box=None, dura_ring=None):
        pl = pv.Plotter(off_screen=True, window_size=(W, H))
        pl.set_background("white")
        for p, l in zip(pieces, lab):
            m = pv.PolyData(p["V"], np.hstack([np.full((len(p["T"]), 1), 3), p["T"]]).ravel())
            if box is not None:
                c, half, (e1, e2, e3) = box
                rel = p["V"] - c
                keep = (np.abs(rel @ e1) < half[0]) & (np.abs(rel @ e2) < half[1]) & (np.abs(rel @ e3) < half[2])
                if not keep.any():
                    continue
                m = m.extract_points(np.nonzero(keep)[0], adjacent_cells=False)
            pl.add_mesh(m, color=RED if l == main_c else CYAN, smooth_shading=True, specular=0.25)
        if dura_ring is not None:
            pl.add_mesh(pv.lines_from_points(np.vstack([dura_ring, dura_ring[:1]])), color=(0.45, 0.45, 0.45), line_width=2)
        pl.camera_position = [tuple(cam), tuple(focus), tuple(up)]
        pl.camera.view_angle = 30
        im = Image.fromarray(pl.screenshot(return_img=True))
        pl.close()
        ImageDraw.Draw(im).text((10, 8), title, fill=(0, 0, 0))
        tiles.append(im)

    pT, tT, euT, evT = [w[0] for w in fr.at(np.array([top]))]
    pM, tM, euM, evM = [w[0] for w in fr.at(np.array([0.5 * (top + float(np.percentile(s_all, 1)))]))]
    plot(pT + 120 * tT + 60 * evT + 30 * euT, pT - 60 * tT + 15 * euT, evT, "whole tree from above the top end")
    plot(pM + 260 * (0.55 * euM + 0.75 * evM), pM + 10 * euM, tM, "whole tree from behind-left")
    p, t, eu, ev = [w[0] for w in fr.at(np.array([s0]))]
    box = (p, (22.0, 16.0, 9.0), (eu, ev, t))
    plot(p + 60 * (0.25 * eu + 0.97 * ev) + 18 * t, p, t, "%s level from behind (a 18 mm slab)" % a.level, box=box)
    j = int(np.argmin(np.abs(Z["s"] - s0)))
    ring = p + Z["dura_outer"][j][:, :1] * eu + Z["dura_outer"][j][:, 1:2] * ev
    plot(p + 70 * t, p, ev, "%s level looking down the cord (grey: outside of the dura)" % a.level, box=box, dura_ring=ring)
    out = Image.new("RGB", (2 * W, 2 * H), "white")
    for i, im in enumerate(tiles):
        out.paste(im, ((i % 2) * W, (i // 2) * H))
    ImageDraw.Draw(out).text((10, 2 * H - 22), "%s%s: %d blood pieces, %d floating (cyan)" % (
        os.path.basename(a.set.rstrip("/")), " (as the conform will cut it)" if a.partition else "", len(pieces), n_float), fill=(0, 0, 0))
    out.save(a.out)
    print("wrote %s: %d pieces, %d floating" % (a.out, len(pieces), n_float))


if __name__ == "__main__":
    main()
