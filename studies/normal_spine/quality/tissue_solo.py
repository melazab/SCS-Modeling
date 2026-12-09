"""Each tissue of a conformal set alone, as in FreeCAD with only that tissue shown: whole column and a T8-T10 close-up.

    src/extend/.venv/bin/python studies/normal_spine/quality/tissue_solo.py [CONFORMAL_DIR] [OUT_PREFIX]

Writes OUT_PREFIX_whole.png (dura from left and right, epidural fat from behind-left, CSF,
bone and discs, vessels) and OUT_PREFIX_closeup.png (the same at T8-T10, nearer).
"""
import glob, json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk, build_canal as bc
import pyvista as pv
from PIL import Image
C = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_conformal")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "tissue_solo")
fr = bc.Frame(json.load(open(os.path.join(C, "centreline.json"))))
COL = {"dura": (.93, .92, .84), "epidural": (1.0, .93, .55), "csf": (.45, .7, .95), "vertebra": (.9, .86, .76), "disc": (.69, .77, .87),
       "blood": (.8, .12, .12), "root": (1.0, .85, .35), "drg": (.55, .3, .75), "sympathetic": (.9, .6, .2), "grey": (.6, .6, .6), "white": (.95, .95, .95)}
meshes = {}
for f in sorted(glob.glob(os.path.join(C, "*.STL"))):
    pipe = mk.pipe_of(os.path.basename(f)[:-4])
    if pipe in COL:
        V, T = mk.weld(mk.read_tri(f), 0)
        meshes.setdefault(pipe, []).append((V, T, fr.s_of(V)))
s_all = np.concatenate([m[2] for ms in meshes.values() for m in ms])
s_mid = 0.5 * (np.percentile(s_all, 2) + np.percentile(s_all, 98))
PANELS = [("dura only, from the left", ("dura",), 1.0, 0.25), ("dura only, from the right", ("dura",), -1.0, 0.25),
          ("epidural fat only, from behind-left", ("epidural",), 0.6, 0.8), ("CSF only (sac and sleeves), from the left", ("csf",), 1.0, 0.3),
          ("bone and discs only, from behind-left", ("vertebra", "disc"), 0.6, 0.8), ("vessels, roots, ganglia, chain", ("blood", "root", "drg", "sympathetic"), 1.0, 0.0)]


def render(s0, half, zoom, size):
    tiles = []
    p, t, eu, ev = [w[0] for w in fr.at(np.array([s0]))]
    for ttl, pipes, side, back in PANELS:
        pl = pv.Plotter(off_screen=True, window_size=size); pl.set_background("white")
        for pipe in pipes:
            for V, T, s in meshes.get(pipe, []):
                keep = np.abs(s - s0) < half
                if keep.sum() < 10:
                    continue
                cells = np.nonzero(keep[T].all(1))[0]
                if len(cells) == 0:
                    continue
                pl.add_mesh(pv.PolyData(V, np.hstack([np.full((len(T), 1), 3), T]).ravel()).extract_cells(cells),
                            color=COL[pipe], smooth_shading=True, specular=0.25)
        d = side * eu + back * ev + 0.2 * t
        d /= np.linalg.norm(d)
        pl.camera_position = [tuple(p + 300 * d), tuple(p), tuple(t)]
        pl.reset_camera(); pl.camera.zoom(zoom); pl.reset_camera_clipping_range()
        pl.add_text(ttl, font_size=10, color="black")
        tiles.append(pl.screenshot(return_img=True)); pl.close()
    return np.vstack([np.hstack(tiles[:3]), np.hstack(tiles[3:])])


Image.fromarray(render(s_mid, 100.0, 1.15, [600, 1000])).save(OUT + "_whole.png")
Image.fromarray(render(95.0, 18.0, 1.2, [760, 760])).save(OUT + "_closeup.png")
print("ok", OUT)
