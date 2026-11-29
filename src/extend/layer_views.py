"""Inspect one layer of an anatomy set: six offscreen views in one image.

    src/extend/.venv/bin/python src/extend/layer_views.py DIR OUT.png --tissues vertebra,disc
        [--files substr,substr] [--region top|bottom|all|z0:z1] [--size 700,560] [--title TEXT]

The layer-by-layer check (build up bone and discs, then vessels, canal, cord,
roots, sympathetic chain, and fix each before the next): views from the top end,
the bottom end, behind, in front, the left, and straight down the cord axis.
Colours are the tissue map's.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as K  # noqa: E402

COLOR = {t["name"]: tuple(c / 255.0 for c in t["color_rgb"]) for t in K.ENTRIES if t.get("color_rgb")}
CLS = {pipe: cls for pipe, cls in K.C.ANATOMY_CLASS}
VIEWS = [("top end, from above-front-left", (0.45, -0.55, 0.70), "top"),
         ("bottom end, from below-front-right", (-0.45, -0.55, -0.70), "bottom"),
         ("from behind", (0.0, 1.0, 0.05), "all"),
         ("from the front", (0.0, -1.0, 0.05), "all"),
         ("from the left", (1.0, 0.0, 0.05), "all"),
         ("down the axis, from above", (0.0, 0.05, 1.0), "top")]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("dir")
    ap.add_argument("png")
    ap.add_argument("--tissues", required=True)
    ap.add_argument("--files", default=None, help="only files whose name contains one of these (comma-separated)")
    ap.add_argument("--size", default="700,560")
    ap.add_argument("--title", default="")
    ap.add_argument("--opacity", default="", help="tissue=alpha,...")
    a = ap.parse_args()
    import pyvista as pv
    show = set(a.tissues.split(","))
    subs = a.files.split(",") if a.files else None
    opac = dict((kv.split("=")[0], float(kv.split("=")[1])) for kv in a.opacity.split(",") if kv)
    meshes = []
    for fn in sorted(os.listdir(a.dir)):
        if not fn.lower().endswith(".stl"):
            continue
        pipe = K.pipe_of(os.path.splitext(fn)[0])
        if pipe not in show or (subs and not any(s_ in fn for s_ in subs)):
            continue
        V, T = K.weld(K.read_tri(os.path.join(a.dir, fn)), 0)
        meshes.append((pipe, pv.PolyData(V, np.hstack([np.full((len(T), 1), 3), T]).ravel())))
    allV = np.vstack([m.points for _, m in meshes])
    lo, hi = allV.min(0), allV.max(0)
    w, h = [int(x) for x in a.size.split(",")]
    tiles = []
    for title, d, region in VIEWS:
        p = pv.Plotter(off_screen=True, window_size=[w, h])
        p.set_background("white")
        for pipe, m in meshes:
            p.add_mesh(m, color=COLOR.get(CLS.get(pipe), (0.7, 0.7, 0.7)), opacity=opac.get(pipe, 1.0),
                       smooth_shading=True, specular=0.3)
        c = 0.5 * (lo + hi)
        if region == "top":
            c = np.array([c[0], c[1], hi[2] - 18.0])
        elif region == "bottom":
            c = np.array([c[0], c[1], lo[2] + 18.0])
        d = np.asarray(d, float) / np.linalg.norm(d)
        up = (0, 0, 1) if abs(d[2]) < 0.95 else (0, 1, 0)
        p.camera_position = [tuple(c + 400 * d), tuple(c), up]
        p.reset_camera()
        p.camera_position = [tuple(c + 400 * d), tuple(c), up]
        p.reset_camera_clipping_range()
        p.camera.zoom(2.2 if region in ("top", "bottom") else 1.3)
        p.add_text(title, font_size=9, color="black")
        tiles.append(p.screenshot(return_img=True))
        p.close()
    rows = [np.hstack(tiles[0:3]), np.hstack(tiles[3:6])]
    img = np.vstack(rows)
    from PIL import Image, ImageDraw
    im = Image.fromarray(img)
    if a.title:
        ImageDraw.Draw(im).text((10, img.shape[0] - 18), a.title, fill=(0, 0, 0))
    im.save(a.png)
    print("wrote", a.png, "(%d bodies)" % len(meshes))


if __name__ == "__main__":
    main()
