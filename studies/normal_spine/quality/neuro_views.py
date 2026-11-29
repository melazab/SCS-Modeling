"""Neuroanatomy review figures for an anatomy set: the cord as anatomy, not as a block.

    src/extend/.venv/bin/python studies/normal_spine/quality/neuro_views.py DIR OUT_PREFIX [--s0 80 --s1 140]

  OUT_PREFIX_3d.png      white matter translucent over the gray; rootlets, roots and ganglia; three views of s0..s1
  OUT_PREFIX_axial.png   the built set sliced at each segment's centre (gray, white, rootlets, CSF, vessels)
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

COLOR = {"grey": (0.45, 0.45, 0.47), "white": (0.97, 0.96, 0.93), "root": (1.0, 0.92, 0.66), "drg": (0.85, 0.65, 0.13),
         "csf": (0.74, 0.92, 0.98), "blood": (0.78, 0.12, 0.12), "dura": (0.88, 0.87, 0.78)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("out")
    ap.add_argument("--s0", type=float, default=80.0)
    ap.add_argument("--s1", type=float, default=140.0)
    a = ap.parse_args()
    import pyvista as pv
    from PIL import Image
    fr = bc.Frame(json.load(open(os.path.join(a.dir, "centreline.json"))))
    meshes = {}
    for f in sorted(glob.glob(os.path.join(a.dir, "*.STL"))):
        pipe = mk.pipe_of(os.path.basename(f)[:-4])
        if pipe not in ("grey", "white", "root", "drg", "csf", "blood"):
            continue
        V, T = mk.weld(mk.read_tri(f), 0)
        meshes.setdefault(pipe, []).append((os.path.basename(f), V, T))

    def poly(V, T):
        return pv.PolyData(V, np.hstack([np.full((len(T), 1), 3), T]).ravel())

    # ---------------- 3D: s0..s1, the cord and its roots
    sm = 0.5 * (a.s0 + a.s1)
    p, t, eu, ev = [w[0] for w in fr.at(np.array([sm]))]
    keep = {}
    for pipe in ("grey", "white", "root", "drg"):
        for fn, V, T in meshes.get(pipe, []):
            s = fr.s_of(V)
            m = (s > a.s0) & (s < a.s1)
            if pipe in ("root", "drg"):
                pp, tt, uu, vv = fr.at(s)
                m &= np.hypot(((V - pp) * uu).sum(1), ((V - pp) * vv).sum(1)) < 26
            if m.sum() < 10:
                continue
            tm = m[T].all(1)
            keep.setdefault(pipe, []).append(poly(V, T[tm]).clean())
    tiles = []
    views = [("cord T8-T10 segments from behind and to the left: white matter translucent", -0.9 * eu + 1.0 * ev + 0.15 * t, 1.25),
             ("dorsal root entry zone, close (left)", -1.0 * eu + 0.9 * ev + 0.35 * t, 3.2),
             ("from the front: ventral rootlets", 0.3 * eu - 1.0 * ev + 0.1 * t, 1.25)]
    for ttl, d, zoom in views:
        pl = pv.Plotter(off_screen=True, window_size=[960, 820])
        pl.set_background("white")
        pl.enable_depth_peeling(8)
        for pipe, ms in keep.items():
            for m_ in ms:
                pl.add_mesh(m_, color=COLOR[pipe], opacity=0.22 if pipe == "white" else 1.0, smooth_shading=True,
                            specular=0.25 if pipe != "white" else 0.0)
        d = np.asarray(d, float); d /= np.linalg.norm(d)
        c = p + (-2.8 * eu + 2.0 * ev if "close" in ttl else np.zeros(3))
        pl.camera_position = [tuple(c + 200 * d), tuple(c), tuple(t)]
        pl.reset_camera_clipping_range()
        pl.camera.zoom(zoom)
        pl.add_text(ttl, font_size=10, color="black")
        tiles.append(pl.screenshot(return_img=True))
        pl.close()
    Image.fromarray(np.hstack(tiles)).save(a.out + "_3d.png")

    # ---------------- axial slices at each segment's centre
    z = np.load(os.path.join(os.path.dirname(a.dir.rstrip("/")), "normal_t6_t11_canal", "sections.npz"))
    seg = z["segment"]
    order = ["T7", "T8", "T9", "T10", "T11", "T12", "L1", "L2"]
    import cord_section as cs
    targets = []
    for name in order:
        k = cs.SEG_ORDER.index(name)
        idx = np.nonzero(np.abs(seg - k) < 0.5)[0]
        if len(idx):
            targets.append((name, float(z["s"][idx[len(idx) // 2]])))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch
    fig, axs = plt.subplots(2, 4, figsize=(20, 10))
    for ax, (name, s0) in zip(axs.ravel(), targets):
        p, t, eu, ev = [w[0] for w in fr.at(np.array([s0]))]
        for pipe in ("csf", "white", "grey", "blood", "root", "drg"):
            for fn, V, T in meshes.get(pipe, []):
                W = np.c_[(V - p) @ eu, (V - p) @ ev, (V - p) @ t]
                if W[:, 2].min() > 0 or W[:, 2].max() < 0 or np.abs(W[:, :2]).min(0).max() > 12:
                    continue
                try:
                    polys = [np.asarray(q) for q in mk.manifold(W, T).slice(0.0).to_polygons() if len(q) >= 3]
                except Exception:
                    continue
                verts, codes = [], []
                for q in polys:
                    verts += list(q) + [q[0]]; codes += [Path.MOVETO] + [Path.LINETO] * (len(q) - 1) + [Path.CLOSEPOLY]
                if verts:
                    ax.add_patch(PathPatch(Path(np.array(verts), codes), fc=COLOR[pipe], ec="k", lw=0.35))
        ax.set_xlim(-8, 8); ax.set_ylim(-6.5, 7.5); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title("segment %s (s = %.1f mm)" % (name, s0), fontsize=11)
    for ax in axs.ravel()[len(targets):]:
        ax.axis("off")
    plt.tight_layout()
    plt.savefig(a.out + "_axial.png", dpi=95)
    print("wrote", a.out + "_3d.png", a.out + "_axial.png")


if __name__ == "__main__":
    main()
