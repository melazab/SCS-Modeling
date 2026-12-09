"""The same foramen in several anatomy sets, side by side: dura with roots, ganglia and vessels, around one nerve.

    src/extend/.venv/bin/python studies/normal_spine/quality/foramen_compare.py OUT.png DIR:LABEL [DIR:LABEL ...]
        [--nerve T8] [--tissues dura,root,drg,blood] [--size 760,620]

One row per set. Columns: left nerve from behind-left, left nerve end-on from the side, right nerve from
behind-right, right nerve end-on. Each view keeps the bodies within 14 mm of the nerve's exit (u = +-11 mm
there, s = the nerve's own disc level) and cuts them to a 26 mm slab along the cord, so the column does not
hide the sleeve. u is +left (LPS frame), v + posterior.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

COLOR = {"dura": (.86, .84, .74), "root": (1.0, .82, .30), "drg": (.55, .32, .78), "blood": (.80, .10, .10),
         "csf": (.45, .70, .95), "epidural": (1.0, .93, .55), "vertebra": (.92, .89, .80), "disc": (.69, .77, .87),
         "sympathetic": (.90, .60, .20), "white": (.95, .95, .95), "grey": (.55, .55, .55)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("sets", nargs="+")
    ap.add_argument("--nerve", default="T8")
    ap.add_argument("--tissues", default="dura,root,drg,blood")
    ap.add_argument("--size", default="760,620")
    a = ap.parse_args()
    import pyvista as pv
    from PIL import Image, ImageDraw
    W, Hh = (int(x) for x in a.size.split(","))
    tissues = a.tissues.split(",")
    canal = json.load(open(os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_canal/build_canal.json")))
    s0 = canal["disc_s"][a.nerve]
    rows = []
    for item in a.sets:
        d, label = item.split(":", 1)
        fr = bc.Frame(json.load(open(os.path.join(d, "centreline.json"))))
        p, t, eu, ev = [w[0] for w in fr.at(np.array([s0]))]
        polys = []
        for f in sorted(glob.glob(os.path.join(d, "*.STL"))):
            pipe = mk.pipe_of(os.path.basename(f)[:-4])
            if pipe not in tissues:
                continue
            V, T = mk.weld(mk.read_tri(f), 0)
            rel = V - p
            s_ = rel @ t
            if np.min(np.abs(s_)) > 13 or np.min(np.hypot(rel @ eu, rel @ ev)) > 40:
                continue
            m = pv.PolyData(V, np.hstack([np.full((len(T), 1), 3), T]).ravel())
            polys.append((pipe, m))
        tiles = []
        for side in (1.0, -1.0):
            target = p + side * 11.0 * eu
            for view in ("behind", "end"):
                pl = pv.Plotter(off_screen=True, window_size=(W, Hh))
                pl.set_background("white")
                for pipe, m in polys:
                    c = m.clip_box([*(target - 14), *(target + 14)][::1], invert=False) if False else m
                    rel = c.points - target
                    keep = (np.abs(rel @ t) < 13) & (np.abs(rel @ eu) < 16) & (np.abs(rel @ ev) < 14)
                    if not keep.any():
                        continue
                    ids = np.nonzero(keep)[0]
                    sub = c.extract_points(ids, adjacent_cells=False)
                    if sub.n_points == 0:
                        continue
                    pl.add_mesh(sub, color=COLOR.get(pipe, (.7, .7, .7)), smooth_shading=True,
                                opacity=1.0, specular=0.2)
                if view == "behind":
                    cam = target + 34 * (0.55 * side * eu + 0.75 * ev + 0.2 * t)
                else:
                    cam = target + 34 * (side * eu)
                pl.camera_position = [tuple(cam), tuple(target), tuple(t)]
                pl.camera.view_angle = 30
                img = pl.screenshot(return_img=True)
                pl.close()
                im = Image.fromarray(img)
                ImageDraw.Draw(im).text((10, 8), "%s - %s nerve %s, %s" % (label, a.nerve, "left" if side > 0 else "right",
                                        "from behind" if view == "behind" else "end-on from the side"), fill=(0, 0, 0))
                tiles.append(im)
        row = Image.new("RGB", (W * len(tiles), Hh), "white")
        for i, im in enumerate(tiles):
            row.paste(im, (i * W, 0))
        rows.append(row)
    out = Image.new("RGB", (rows[0].width, Hh * len(rows)), "white")
    for i, r in enumerate(rows):
        out.paste(r, (0, i * Hh))
    out.save(a.out)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
