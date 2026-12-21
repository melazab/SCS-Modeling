"""Carry dorsal root fibres through their DRG and out along the spinal nerve.

    fem/.venv/bin/python src/atlas/extend_dr_fibers.py --fibres DIR --geometry DIR --root-mesh NPZ --out DIR

place_rootlet_fibers.py ends every dorsal root fibre at the proximal pole of its DRG, about 0.5 mm short
of it. A fibre that stops there ends inside a strong field, and its cut end, not the axon, sets the
threshold. Anatomically the dorsal root axons pass the ganglion and continue in the spinal nerve with
the ventral root axons (Cramer & Darby 3e, p. 52). Here each dorsal root fibre is continued:

  1. from its end into the DRG's proximal pole, through the DRG along the ganglion's long axis,
  2. out of the DRG where it touches the spinal nerve (the root body that carries the ventral root
     fibres beyond the ganglion; in this model the two bodies share surface over the DRG's last mm),
  3. along the spinal nerve to the end of the ventral root fibres of the same level and side.

The new part is laid out like the root trunks: place_root_fibers.bundle spreads the root's fibres over
cross-sections of the DRG and the nerve (Lloyd), and each fibre joins its slot by a cubic link chosen
by assignment. Ventral root fibres are copied unchanged. Every fibre is checked every 10 um against the
tissues it may cross (now root, csf, white, grey and drg), and for bends over MAX_BEND_DEG.

The DRG is identified as the ganglion body nearest the fibres' ends, the nerve as the root body nearest
the same side's ventral root fibres beyond the ganglion: geometry, not file names. The pseudo-unipolar
T junction is not modelled: the axon runs straight through the ganglion.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "fem", "scripts"))
from place_rootlet_fibers import arc, resample, dedupe, unit, hermite, STEP_MM, CHECK_MM, MAX_BEND_DEG  # noqa: E402
from stlio import read_stl                           # noqa: E402

ALLOWED = ("root", "csf", "white", "grey", "drg")
BEYOND_MM = 0.5          # the dorsal fibre joins its ventral partner this far past the partner's merge point
MERGE_MM = 0.9           # a ventral fibre has merged into the nerve once this close to the DRG axis
HOP_MM = 1.5             # the dorsal fibre leaves the axis this far before the merge point
ENTRY_SCALE = 0.6        # the fibres' offsets from the DRG axis, scaled, where they enter its narrow pole
SPREAD_FLOOR = 0.4       # ... and kept at this fraction through the far pole, so the fibres never share a path
DRG_BULGE = 2.0          # extra spread in the ganglion's middle (x offset): ~1.5 mm at most, inside its ~2.4 mm radius
DRG_MARGIN_MM = 0.8      # the straight run in the DRG starts and ends this far inside its poles
CONTACT_MM = 0.2         # DRG surface this close to the nerve body is the passage into the nerve


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fibres", required=True, help="place_rootlet_fibers.py output")
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--root-mesh", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    sys.path.insert(0, os.path.join(ROOT, "fem", "scripts"))
    os.environ.setdefault("SCS_GEOMETRY", "normal_t6_t11_conformal")
    import config as C
    from field import TetField
    drg = [(p, *read_stl(p)) for p in C.TISSUE_BODIES["drg"]]
    roots = [(p, *read_stl(p)) for p in C.TISSUE_BODIES["root"]]
    with np.load(args.root_mesh, allow_pickle=False) as m:
        order = np.array([str(x) for x in m["order"]] + [""])
        mlabel = m["label"].copy()
        tf_ = TetField(m["nodes"], m["tets"], np.zeros((1, len(m["nodes"]))))

    def labels(q):
        ti, _w = tf_.locate(q)
        return np.where(ti >= 0, order[mlabel[np.maximum(ti, 0)]], "")

    fib = {}
    for f in sorted(glob.glob(os.path.join(args.fibres, "*_[0-9][0-9].json"))):
        d = json.load(open(f))
        fib.setdefault((d["tract"], d["level"], d["side"]), []).append(d)
    index, report = [], {}
    for (tract, level, side), group in sorted(fib.items()):
        if tract == "vr":
            for d in group:
                json.dump(d, open(os.path.join(args.out, d["name"] + ".json"), "w"))
                index.append(dict(name=d["name"], tract=tract, level=level, side=side, length_mm=d["length_mm"]))
            continue
        P = [np.asarray(d["points"], float) for d in group]
        ends = np.array([p[-1] for p in P]); e = ends.mean(0)
        _, gv, gt = min(drg, key=lambda b: np.min(np.linalg.norm(b[1] - e, axis=1)))
        c = gv.mean(0); w, U = np.linalg.eigh(np.cov((gv - c).T)); ax = U[:, -1]
        if (c - e) @ ax < 0:
            ax = -ax
        s = (gv - c) @ ax
        vr = [np.asarray(d["points"], float) for d in fib[("vr", level, side)]]
        far = np.vstack([q[len(q)//2:] for q in vr])
        _, nv, nt = min(roots, key=lambda b: float(np.median(cKDTree(b[1]).query(far[::20])[0])))
        dn = cKDTree(nv).query(gv)[0]
        contact = gv[dn < CONTACT_MM]
        if not len(contact):
            raise SystemExit("%s %s: DRG does not touch the nerve body" % (level, side))
        K = contact.mean(0)
        # each dorsal fibre continues along one ventral fibre beyond the passage (paths already checked in
        # root tissue); in the DRG it runs parallel to the ganglion's axis, keeping its own offset, tapering
        # to the passage. Pairing by assignment on the offsets.
        k_ax = float((K - c) @ ax)
        perp = lambda v: v - np.outer(v @ ax, ax) if v.ndim == 2 else v - (v @ ax)*ax      # noqa: E731
        offs = perp(ends - c)
        # Past the DRG's far pole the nerve runs on along the ganglion's axis, and the ventral root, a separate
        # tube until then, merges into it a few mm further on. A dorsal fibre leaves the DRG along the axis
        # and takes up its ventral partner where that partner has come within MERGE_MM of the axis.
        ta = np.arange(k_ax + 0.3, k_ax + 15.0, 0.1)
        on_axis = labels(c + np.outer(ta, ax)) == "root"
        t_end = float(ta[np.argmin(on_axis)]) if not on_axis.all() else float(ta[-1])   # where the on-axis nerve ends
        starts = []
        for q in vr:
            t = (q - c) @ ax
            d = np.linalg.norm(perp(q - c), axis=1)
            near = np.flatnonzero((t > k_ax) & (t < t_end + HOP_MM))
            m = near[d[near] < MERGE_MM]
            jm = int(m[0]) if len(m) else (int(near[np.argmin(d[near])]) if len(near) else len(q) - 2)
            starts.append((q, min(jm + int(round(BEYOND_MM/STEP_MM)), len(q) - 2), float(t[jm])))
        Y = np.array([q[j0] for q, j0, _t in starts])
        ri, si = linear_sum_assignment(np.linalg.norm(offs[:, None] - perp(Y - c)[None], axis=2))
        if len(ri) < len(offs):                                      # fewer ventral fibres: share the nearest
            rest = sorted(set(range(len(offs))) - set(ri))
            ri = np.r_[ri, rest]
            si = np.r_[si, [int(np.argmin(np.linalg.norm(perp(Y - c) - offs[k], axis=1))) for k in rest]]
        new_f = {}
        for a_, b_ in zip(ri, si):
            q, j0, t_merge = starts[b_]
            s_in = s.min() + DRG_MARGIN_MM
            s_out = max(min(t_merge - HOP_MM, t_end - 0.3), k_ax + 0.5)   # straight along the axis, into the nerve
            tt = np.arange(s_in, s_out, STEP_MM)
            frac = np.clip((tt - s_in)/(k_ax - DRG_MARGIN_MM - s_in), 0, 1)
            taper = (ENTRY_SCALE*np.maximum(1 - frac, SPREAD_FLOOR) + DRG_BULGE*np.sin(np.pi*frac))[:, None]   # spread out in the ganglion
            drg_seg = c + np.outer(tt, ax) + taper*offs[a_]
            X, tX = drg_seg[-1], ax
            Yp, tY = q[j0], unit(q[min(j0 + 3, len(q) - 1)] - q[j0])
            join = hermite(X, tX, Yp, tY, max(10, int(np.linalg.norm(Yp - X)/0.02)))
            A, tA = P[a_][-1], unit(P[a_][-1] - P[a_][-4])
            entry = hermite(A, tA, drg_seg[0], ax, max(10, int(np.linalg.norm(drg_seg[0] - A)/0.02)))
            new_f[a_] = dedupe(np.vstack([entry, drg_seg[1:], join[1:], q[j0 + 1:]]))
        binfo = dict(method="dorsal fibre i follows ventral fibre j beyond the DRG", pairs=[[int(x), int(y)] for x, y in zip(ri, si)])
        kept = 0; lens = []
        for a_ in sorted(new_f):
            d = dict(group[a_]); p = P[a_]
            full = resample(dedupe(np.vstack([p, new_f[a_][1:]])), STEP_MM)
            ss = np.arange(0, arc(full)[-1], 0.25)
            qq = np.column_stack([np.interp(ss, arc(full), full[:, k]) for k in range(3)])
            u1, u0 = qq[2:] - qq[1:-1], qq[1:-1] - qq[:-2]
            bend = np.degrees(np.arccos(np.clip((u1*u0).sum(1)/np.linalg.norm(u1, axis=1)/np.linalg.norm(u0, axis=1), -1, 1)))
            L0 = arc(p)[-1]
            sx = np.arange(max(L0 - 1.0, 0), arc(full)[-1], CHECK_MM)    # the new part (and 1 mm of the old)
            qx = np.column_stack([np.interp(sx, arc(full), full[:, k]) for k in range(3)])
            lab = labels(qx)
            bad = ~np.isin(lab, ALLOWED)
            # an unlabelled speck (<= 0.05 mm) between allowed tissue is an enclosed pocket the solver fills from
            # the tissue around it (elmer_backend.fill_enclosed), so the solved field there is that tissue's
            hole = lab == ""
            if hole.any():
                runs = np.split(np.flatnonzero(hole), np.flatnonzero(np.diff(np.flatnonzero(hole)) > 1) + 1)
                for r_ in runs:
                    lo_, hi_ = r_[0] - 1, r_[-1] + 1
                    if len(r_)*CHECK_MM <= 0.05 and lo_ >= 0 and hi_ < len(lab) and not bad[lo_] | (lab[lo_] == "") \
                            and lab[hi_] in ALLOWED:
                        bad[r_] = False
            if bend.max() > MAX_BEND_DEG or bad.any():
                why = ("bends %.0f deg" % bend.max()) if bend.max() > MAX_BEND_DEG else \
                      ("crosses %s at %.1f-%.1f mm (%.1f-%.1f past the old end; first bad point %+.2f mm along the DRG axis, "
                       "%.2f mm off it)" % (sorted(str(x) for x in set(lab[bad])), sx[bad].min(), sx[bad].max(), sx[bad].min() - L0,
                                            sx[bad].max() - L0, (qx[bad][0] - c) @ ax, np.linalg.norm(perp(qx[bad][0] - c))))
                print("  %s: %s; kept unextended" % (d["name"], why))
                json.dump(group[a_], open(os.path.join(args.out, d["name"] + ".json"), "w"))
                index.append(dict(name=d["name"], tract=tract, level=level, side=side, length_mm=group[a_]["length_mm"], extended=False))
                continue
            in_drg = float((lab == "drg").sum()*CHECK_MM)
            seg = dict(d["segments"]); seg.update(drg_mm=round(in_drg, 2), extension_mm=round(float(arc(full)[-1] - L0), 2),
                                                  max_bend_deg=round(float(bend.max()), 1))
            d.update(points=np.round(full, 4).tolist(), allowed_tissues=list(ALLOWED), length_mm=round(float(arc(full)[-1]), 2),
                     segments=seg, purpose="%s %s dorsal root fibre: dorsal horn, rootlet %d, root, through the DRG, along the "
                     "spinal nerve (src/atlas/place_rootlet_fibers.py, src/atlas/extend_dr_fibers.py)" % (level, side, seg["rootlet"]))
            json.dump(d, open(os.path.join(args.out, d["name"] + ".json"), "w"))
            index.append(dict(name=d["name"], tract=tract, level=level, side=side, length_mm=d["length_mm"], extended=True))
            kept += 1; lens.append(seg["extension_mm"])
        report["%s %s %s" % (tract, level, side)] = dict(extended=kept, of=len(group),
                                                       extension_mm=[min(lens), max(lens)] if lens else None, bundle=binfo)
        print("%s %-4s %-5s %2d/%d extended | extension %s mm" % (tract, level, side, kept, len(group),
              report["%s %s %s" % (tract, level, side)]["extension_mm"]), flush=True)
    json.dump(dict(source=args.fibres, geometry=args.geometry, root_mesh=args.root_mesh, roots=report, fibers=index,
                   method=__doc__), open(os.path.join(args.out, "root_fibers.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
