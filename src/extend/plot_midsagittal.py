"""Midsagittal cuts of anatomy sets side by side, for comparing column shapes.

    src/extend/.venv/bin/python src/extend/plot_midsagittal.py OUT.png DIR[:TITLE] [DIR[:TITLE] ...]
        [--x X] [--levels paper]

Each set is cut by the plane x = X (default: the set's own centreline x0) and
the cut is filled per tissue (even-odd, so canal layers nest), in the tissue
map's colours. Every panel is drawn at the same scale and rotated so its
T11-T12 disc sits level at the bottom; the angle between T11's lower and T6's
upper endplate (check_normal_spine.py) is printed under each.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
from extend_rado import slice_loops  # noqa: E402

SHOW = ["vertebra", "disc", "epidural", "dura", "csf", "white", "grey", "blood"]
COLOR = {t["name"]: tuple(c/255.0 for c in t["color_rgb"]) for t in mk.ENTRIES if t.get("color_rgb")}
CLS_OF_PIPE = {pipe: cls for pipe, cls in mk.C.ANATOMY_CLASS}
VERTEBRAE = {"T11": "V1-2", "T10": "V1-3", "T9": "V1-4", "T8": "V1-4__up1", "T7": "V1-4__up2", "T6": "V1-4__up3"}


def cut(d, x0):
    out = {}
    for fn in sorted(os.listdir(d)):
        if not fn.lower().endswith(".stl"):
            continue
        stem = fn.rsplit(".", 1)[0]
        pipe = mk.pipe_of(stem)
        if pipe not in SHOW or "__up4" in stem:
            continue
        if pipe == "blood" and "aorta" not in stem.lower():
            continue
        tri = mk.read_tri(os.path.join(d, fn))
        if tri[:, :, 0].min() > x0 or tri[:, :, 0].max() < x0:
            continue
        V, T = mk.weld(tri, 0)
        loops = slice_loops(V, T, np.array([x0, 0, 0.0]), np.array([1.0, 0, 0]))
        out.setdefault(pipe, []).extend([L[:, 1:] for L in loops if len(L) > 2])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("png")
    ap.add_argument("sets", nargs="+")
    ap.add_argument("--x", type=float, default=None)
    ap.add_argument("--dx", type=float, default=1.0,
                    help="cut this far left of the centreline (RADO's discs have open edges on the midline seam)")
    a = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch
    import check_normal_spine as chk
    panels = []
    for spec in a.sets:
        d, _, title = spec.partition(":")
        cl = json.load(open(os.path.join(d, "centreline.json")))
        x0 = a.x if a.x is not None else float(cl["x0_mm"]) + a.dx
        loops = cut(d, x0)
        # orientation: rotate so the T11-T12 disc's lower plane is horizontal
        D = chk.tri(d, chk.PAPER["T11"][1])
        c, n = chk.plane(*chk.free(D, -np.array([0, 0, 1.0])))
        n = n if n[2] > 0 else -n
        ang = np.arctan2(n[1], n[2])          # tilt of the normal in (y, z)
        R = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
        origin = c[1:]
        cents = {}
        for L, stem in VERTEBRAE.items():
            t = chk.tri(d, stem)
            if t is None:
                continue
            Vv, Tv = mk.weld(t, 0)
            pts = [l[:, 1:] for l in slice_loops(Vv, Tv, np.array([x0, 0, 0.0]), np.array([1.0, 0, 0])) if len(l) > 2]
            if pts:
                Q = (np.vstack(pts) - origin) @ R.T
                front = Q[Q[:, 0] < Q[:, 0].min() + 12]          # the body's anterior part
                cents[L] = (Q[:, 0].min(), float(np.median(front[:, 1])))
        try:
            res = chk.measure(d)
            line = "T11 lower to T6 upper endplate: %.1f deg" % res["kyphosis_T11inf_to_T6sup_deg"]
        except Exception as e:      # noqa: BLE001
            line = "endplate measurement failed: %s" % e
        panels.append((title or os.path.basename(d.rstrip("/")), loops, R, origin, cents, line))
    fig, axes = plt.subplots(1, len(panels), figsize=(6.5*len(panels), 11), squeeze=False)
    order = ["vertebra", "disc", "blood", "epidural", "dura", "csf", "white", "grey"]
    for ax, (title, loops, R, origin, cents, line) in zip(axes[0], panels):
        for pipe in order:
            if pipe not in loops:
                continue
            verts, codes = [], []
            for L in loops[pipe]:
                P = (L - origin) @ R.T                   # (y', z'): posterior right, T11-T12 disc level
                verts += P.tolist() + [P[0].tolist()]
                codes += [Path.MOVETO] + [Path.LINETO]*(len(P) - 1) + [Path.CLOSEPOLY]
            cls = CLS_OF_PIPE.get(pipe)
            col = COLOR.get(cls, (0.6, 0.6, 0.6))
            ax.add_patch(PathPatch(Path(verts, codes), facecolor=col, edgecolor=(0, 0, 0, 0.35), lw=0.3))
        for L, (x_front, z_mid) in cents.items():
            ax.text(x_front - 3, z_mid, L, ha="right", va="center", fontsize=12)
        ax.set_aspect("equal")
        ax.set_title("%s\n%s" % (title, line), fontsize=12)
        ax.set_xlabel("anterior  <-  mm  ->  posterior")
        ax.grid(alpha=0.2)
    for ax in axes[0]:
        ax.autoscale_view()
    xs = [ax.dataLim for ax in axes[0]]
    x0 = min(b.x0 for b in xs) - 12
    x1 = max(b.x1 for b in xs) + 5
    y0 = min(b.y0 for b in xs) - 5
    y1 = max(b.y1 for b in xs) + 5
    for ax in axes[0]:
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
    fig.tight_layout()
    fig.savefig(a.png, dpi=130)
    print("wrote", a.png)


if __name__ == "__main__":
    main()
