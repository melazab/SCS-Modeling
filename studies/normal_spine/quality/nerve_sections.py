"""Cross-sections of every spinal nerve in a conformal set, as the solver sees them: inside the sleeve (roots in
CSF), at the ganglion, past it (epineurium), and at the open end. One row per nerve.

    src/extend/.venv/bin/python studies/normal_spine/quality/nerve_sections.py [CONFORMAL_DIR] [OUT_PNG]
"""
import glob, json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
sys.path.insert(0, os.path.join(ROOT, "src/extend"))
import meshkit as mk, build_canal as bc, nerve_sleeve as NS
import manifold3d as m3
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "fem/out/geometry/normal_t6_t11_conformal")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "nerve_sections.png")
SET = os.path.join(ROOT, "fem/out/geometry/normal_t6_t11")
fr = bc.Frame(json.load(open(os.path.join(SET, "centreline.json"))))
COL = {"vertebra": "#e3d8bf", "disc": "#b0c4de", "epidural": "#fff09a", "dura": "#d8d2b8", "csf": "#5aa6f0", "blood": "#c0202a",
       "root": "#ffd75a", "drg": "#8c50c0", "sympathetic": "#e8982e", "white": "#f4f4f4", "grey": "#9a9a9a"}
ORDER = ["vertebra", "disc", "epidural", "dura", "csf", "blood", "sympathetic", "root", "drg", "white", "grey"]
bodies = [(mk.pipe_of(os.path.basename(f)[:-4]), mk.load_manifold(f)[0]) for f in sorted(glob.glob(os.path.join(C, "*.STL")))]
bodies = [(p, M) for p, M in bodies if p in COL]
nerves = NS.nerves(SET, fr)
fig, axs = plt.subplots(len(nerves), 4, figsize=(15, 3.6 * len(nerves)))
for row, nv in zip(axs, nerves):
    D, uD = NS.tube_centre(mk.load_manifold(nv["dorsal"])[0], fr, NS.R_DORSAL)
    drg = NS.Ellipsoid(np.unique(mk.read_tri(nv["drg"]).reshape(-1, 3).round(5), axis=0))
    inside = np.linalg.norm(drg.local(D) / drg.r, axis=1) < 1.0
    lo_, hi_ = uD[inside].min(), uD[inside].max()
    Dr = NS.resample(D); ur = np.interp(np.arange(len(Dr)), np.linspace(0, len(Dr) - 1, len(uD)), uD)
    for ax, (ttl, uu) in zip(row, (("in the sleeve", lo_ - 2.0), ("ganglion", 0.5 * (lo_ + hi_)), ("epineurium", hi_ + 6.0), ("near the end", uD[-1] - 1.0))):
        k = int(np.argmin(np.abs(ur - uu))); P0 = Dr[k]
        tz = Dr[min(k + 4, len(Dr) - 1)] - Dr[max(k - 4, 0)]; tz /= np.linalg.norm(tz)
        x0 = np.cross(tz, [0, 0, 1.0]); x0 /= np.linalg.norm(x0); y0 = np.cross(tz, x0)
        Rm = np.array([x0, y0, tz]); off = -(Rm @ P0)
        box = m3.Manifold.cube([16.0, 16.0, 16.0], True).translate(P0.tolist())
        for pipe in ORDER:
            for p_, M in bodies:
                if p_ != pipe:
                    continue
                Mb = M ^ box
                if Mb.is_empty():
                    continue
                for poly in Mb.transform(np.column_stack([Rm, off]).tolist()).slice(0.0).to_polygons():
                    P = np.asarray(poly)
                    if len(P) > 2:
                        ax.fill(P[:, 0], P[:, 1], color=COL[pipe], ec="k", lw=0.25)
        ax.set_aspect("equal"); ax.set_xlim(-6, 6); ax.set_ylim(-6, 6)
        ax.set_title("%s %s s%.0f: %s (|u| %.1f)" % (nv["side"], "", nv["s"], ttl, uu), fontsize=8); ax.tick_params(labelsize=6)
axs[0][0].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COL[p]) for p in ORDER], labels=ORDER, fontsize=6, loc="lower left", ncol=2)
plt.tight_layout(); plt.savefig(OUT, dpi=80); print("ok", OUT)
