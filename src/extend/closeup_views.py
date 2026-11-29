"""Close-up views of an anatomy set, aimed in the cord's own frame.

    src/extend/.venv/bin/python src/extend/closeup_views.py DIR OUT.png --spot NAME [--spot NAME ...]

Spots (all at the T8 level unless the name says otherwise):
  drez       left dorsal root entry: rootlet feet on the dorsal horn, from behind-left
  drez_cut   a 1.2 mm slab across one dorsal rootlet foot, looking down the cord (gray band vs foot)
  rami       sympathetic trunk, ganglion, rami and spinal nerve on the left, from the front-left
  disc_back  the T8-T9 disc alone, from behind (its back is the front wall of the canal)
  bodies     vertebral bodies and discs from the front-left (aorta contact)
  top        the top end of the cord with its rootlets, from above-behind
Each spot is one tile; tiles are laid out in a row.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as K  # noqa: E402
import build_canal as bc  # noqa: E402

COLOR = {t["name"]: tuple(c / 255.0 for c in t["color_rgb"]) for t in K.ENTRIES if t.get("color_rgb")}
CLS = {p: c for p, c in K.C.ANATOMY_CLASS}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("dir")
    ap.add_argument("png")
    ap.add_argument("--spot", action="append", required=True)
    ap.add_argument("--size", default="900,760")
    a = ap.parse_args()
    import pyvista as pv
    from PIL import Image
    frame = bc.Frame(json.load(open(os.path.join(a.dir, "centreline.json"))))
    canal = json.load(open(os.path.join(K.C.OUT, "geometry", "normal_t6_t11_canal", "build_canal.json")))
    sd = canal["disc_s"]
    roots = json.load(open(os.path.join(K.C.OUT, "geometry", "normal_t6_t11_roots", "build_roots.json")))["roots"]
    z = np.load(os.path.join(K.C.OUT, "geometry", "normal_t6_t11_canal", "sections.npz"))
    mesh_cache = {}

    def meshes(tissues, near, radius, files=None):
        out = []
        for fn in sorted(os.listdir(a.dir)):
            if not fn.upper().endswith(".STL"):
                continue
            pipe = K.pipe_of(fn[:-4])
            if pipe not in tissues or (files and not any(f_ in fn for f_ in files)):
                continue
            if fn not in mesh_cache:
                V, T = K.weld(K.read_tri(os.path.join(a.dir, fn)), 0)
                mesh_cache[fn] = pv.PolyData(V, np.hstack([np.full((len(T), 1), 3), T]).ravel())
            m = mesh_cache[fn]
            if np.min(np.linalg.norm(m.points - near, axis=1)) < radius:
                out.append((pipe, m))
        return out

    w, h = [int(x) for x in a.size.split(",")]
    tiles = []
    for spot in a.spot:
        s8 = 0.5 * (sd["T8"] + sd["T7"])
        p, t, eu, ev = [x[0] for x in frame.at(np.array([s8]))]
        clip = None
        files = None
        if spot in ("drez", "drez_cut"):
            r = [r for r in roots if r["nerve"] == "T8" and r["side"] == "left" and r["kind"] == "dorsal"][0]
            s0 = 0.5 * (r["segment_s"][0] + r["segment_s"][1])
            j = int(np.argmin(np.abs(z["s"] - s0)))
            e = z["dorsal_entry"][j][0]
            p, t, eu, ev = [x[0] for x in frame.at(np.array([z["s"][j]]))]
            c = p + e[0] * eu + e[1] * ev
            tissues, dview, zoom, title = ("white", "grey", "root"), 0.55 * ev + 0.75 * eu + 0.35 * t, 9.0, "T8 left dorsal root entry: rootlet feet on the dorsal horn"
            if spot == "drez_cut":
                # slab across the rootlet foot nearest the segment's middle
                clip = (c, t, 0.6)
                dview, zoom, title = t, 14.0, "1.2 mm slab across a dorsal rootlet foot (gray band at the pia vs foot)"
        elif spot == "rami":
            c = p + 17.0 * eu - 14.0 * ev
            tissues, dview, zoom, title = ("sympathetic", "root", "drg"), -ev + 0.8 * eu + 0.2 * t, 2.6, "left sympathetic trunk, rami and spinal nerve at T8"
        elif spot == "disc_back":
            c = p - 10.0 * ev
            tissues, files, dview, zoom, title = ("disc",), ["T_disk_9_10x-1"], ev + 0.25 * t, 3.0, "T8-T9 disc alone, from behind"
        elif spot == "bodies":
            c = p - 18.0 * ev - 40.0 * t
            tissues, dview, zoom, title = ("vertebra", "disc"), -ev + 0.9 * eu - 0.2 * t, 1.6, "bodies and discs from the front-left (aorta side)"
        elif spot == "top":
            s_top = z["s"][-1] - 2.0
            p, t, eu, ev = [x[0] for x in frame.at(np.array([s_top]))]
            c = p
            tissues, dview, zoom, title = ("white", "grey", "root"), t + 0.8 * ev, 4.0, "top end of the cord and its rootlets"
        else:
            raise SystemExit("unknown spot %s" % spot)
        pl = pv.Plotter(off_screen=True, window_size=[w, h])
        pl.set_background("white")
        for pipe, m in meshes(tissues, c, 40.0, files):
            mm = m
            if clip is not None:
                o, n, half = clip
                mm = m.clip(normal=tuple(n), origin=tuple(o + half * n), invert=True).clip(normal=tuple(-n), origin=tuple(o - half * n), invert=True)
                if mm.n_points == 0:
                    continue
            pl.add_mesh(mm, color=COLOR.get(CLS.get(pipe), (0.7, 0.7, 0.7)), smooth_shading=True, specular=0.25,
                        show_edges=False)
        d = np.asarray(dview, float)
        d /= np.linalg.norm(d)
        up = t if abs(d @ t) < 0.9 else ev
        pl.camera_position = [tuple(c + 150 * d), tuple(c), tuple(up)]
        pl.reset_camera_clipping_range()
        pl.camera.zoom(zoom)
        pl.add_text(title, font_size=10, color="black")
        tiles.append(pl.screenshot(return_img=True))
        pl.close()
    Image.fromarray(np.hstack(tiles)).save(a.png)
    print("wrote", a.png)


if __name__ == "__main__":
    main()
