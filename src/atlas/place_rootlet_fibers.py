"""Root fibres that follow the designed rootlets: grey matter -> rootlet -> root -> DRG / spinal nerve.

    src/atlas/.venv/bin/python src/atlas/place_rootlet_fibers.py --geometry DIR --roots build_roots.json \
        --trunks DIR [DIR ...] --root-mesh root_mesh.npz --out DIR [--levels T6 ... T11]

The normal set's intradural roots are built by src/extend/build_roots.py, which records
each root's centrelines in build_roots.json: N_ROOTLETS rootlets (r 0.25 mm), each from
its foot on the cord (dorsolateral sulcus for a dorsal root, ventrolateral for a ventral
one; Cramer & Darby 3e p. 66) down to the confluence where they unite, and the trunk from
the confluence to the dural exit. The fused root body is those tubes blended together.

Per root, PER_ROOTLET fibres on every rootlet:
  * rootlet: along the rootlet's centreline, PER_ROOTLET side by side across it
    (offset OFFSET_MM along the cord surface), from the foot to BLEND_MM before the
    confluence;
  * trunk: the whole bundle laid out over the root's cross-sections
    (place_root_fibers.bundle: Lloyd layout, carried section to section) along the
    trunk's centreline to the dural exit and on along the existing trunk fibres'
    mid-line (--trunks, place_root_fibers.py) to the DRG (dorsal) or the spinal
    nerve's end (ventral);
  * the rootlet fibres join their trunk positions (one-to-one, nearest by assignment)
    by a cubic carrying each fibre's own direction, so a fibre never turns back;
  * into the cord (Cramer pp. 355-358, Fig. 9-7): from the foot, continuing the
    rootlet's direction, to a grey point GREY_DEPTH_MM deep at the foot's height. A
    dorsal fibre ends in the dorsal horn, aimed DR_MEDIAL_MM medial of the foot (large
    afferents enter medial to Lissauer's tract). A ventral fibre starts in the ventral
    horn at its nearest point (the motoneuron column, lamina IX). Fibres do not branch:
    an afferent's ascending/descending branches and collaterals are inside the cord
    and not modelled.

Fibres are written from the grey end. A fibre is checked every CHECK_MM against the
root-region mesh extract (root, csf, white or grey tets; points outside the extract
must be inside the cord's white or grey surfaces) and dropped if any bend over 0.25 mm
exceeds MAX_BEND_DEG. A rootlet's first ~0.8 mm runs along the pia, partly inside the
cord (build_roots.py starts it 0.15 mm in), so its fibres cross white there.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "fem", "scripts"))
import place_root_fibers as PR  # noqa: E402
from inside import InsideTester  # noqa: E402
from stlio import read_stl  # noqa: E402

PER_ROOTLET = 2
OFFSET_MM = 0.08        # the pair's offset either side of a rootlet's centreline (rootlet r 0.25, margin 0.1)
BLEND_MM = 2.0          # rootlet fibres leave their rootlet's line this far before the confluence ...
TRUNK_JOIN_MM = 1.0     # ... and join their trunk position this far along the trunk bundle
GREY_DEPTH_MM = 0.25
DR_MEDIAL_MM = 0.5
STEP_MM = 0.1           # output spacing
CHECK_MM = 0.01
MAX_BEND_DEG = 100.0
TRACT = {"dorsal": "dr", "ventral": "vr"}
ALLOWED = ("root", "csf", "white", "grey")


def arc(p):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]


def resample(p, step):
    a = arc(p)
    s = np.r_[np.arange(0, a[-1], step), a[-1]]
    return np.column_stack([np.interp(s, a, p[:, k]) for k in range(3)])


def dedupe(p):
    return p[np.r_[True, np.linalg.norm(np.diff(p, axis=0), axis=1) > 1e-6]]


def at_arc(p, s):
    a = arc(p)
    i = int(np.clip(np.searchsorted(a, s), 1, len(p) - 1))
    w = (s - a[i - 1])/max(a[i] - a[i - 1], 1e-12)
    return p[i - 1] + w*(p[i] - p[i - 1]), i


def unit(v):
    return v/np.linalg.norm(v)


def hermite(a, ta, b, tb, n):
    L = np.linalg.norm(b - a)
    s = np.linspace(0, 1, n)[:, None]
    h00, h10, h01, h11 = 2*s**3 - 3*s**2 + 1, s**3 - 2*s**2 + s, -2*s**3 + 3*s**2, s**3 - s**2
    return h00*a + h10*L*ta + h01*b + h11*L*tb


def trunk_midline(rec, old, centre):
    """Design trunk from the confluence to the dural exit, then the old trunk fibres' mid-line to their distal end."""
    tr = np.asarray(rec["paths"]["trunk"], float)
    C = np.asarray(rec["paths"]["rootlets"][0][-1], float)
    E = np.asarray(rec["paths"]["exit"], float)
    i0 = int(np.argmin(np.linalg.norm(tr - C, axis=1)))
    i1 = int(np.argmin(np.linalg.norm(tr - E, axis=1)))
    design = tr[i0:i1 + 1]
    parts = []
    for p in old:                                      # old fibres run distal -> cord
        iE = int(np.argmin(np.linalg.norm(p - E, axis=1)))
        q = p[:iE + 1]
        a = arc(q)
        u = np.linspace(0, 1, 300)*a[-1]
        parts.append(np.column_stack([np.interp(u, a, q[:, k]) for k in range(3)]))
    distal = np.mean(parts, axis=0)[::-1]              # exit -> distal end
    p = dedupe(np.vstack([design, distal[1:]]))
    p = resample(p, PR.STEP_MM)
    return gaussian_filter1d(p, 1.0/PR.STEP_MM, axis=0, mode="nearest")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--roots", required=True, help="build_roots.json of the set's roots")
    ap.add_argument("--trunks", nargs="+", required=True, help="place_root_fibers.py outputs (their distal parts are used)")
    ap.add_argument("--root-mesh", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--levels", nargs="+", default=["T6", "T7", "T8", "T9", "T10", "T11"])
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    G = args.geometry
    P = np.asarray(json.load(open(os.path.join(G, "centreline.json")))["points_mm"], float)
    centre = lambda q: P[np.argmin(np.abs(P[:, 2] - q[2]))]  # noqa: E731
    grey = [read_stl(f) for f in glob.glob(os.path.join(G, "*GreyMater*"))]
    grey_in = [InsideTester(V, F) for V, F in grey]
    grey_tree = cKDTree(np.vstack([V for V, _F in grey]))
    in_root = PR.mesh_root_tester(args.root_mesh)
    from field import TetField
    with np.load(args.root_mesh, allow_pickle=False) as m:     # read each array once: m["x"] decompresses it every time
        order = np.array([str(x) for x in m["order"]] + [""])  # label -1 (unlabelled) -> ""
        mlabel = m["label"].copy()
        tf_ = TetField(m["nodes"], m["tets"], np.zeros((1, len(m["nodes"]))))
    white_in = [InsideTester(V, F) for V, F in (read_stl(f) for f in glob.glob(os.path.join(G, "*whitemater*")))]

    def tissue_ok(q):
        """In a root/csf/white/grey tet of the root-region extract, or (outside the extract) inside the cord."""
        ti, _w = tf_.locate(q)
        lab = np.where(ti >= 0, order[mlabel[np.maximum(ti, 0)]], "")
        ok = np.isin(lab, ALLOWED)
        rest = lab == ""
        if rest.any():
            cord = np.zeros(rest.sum(), bool)
            for tst in white_in + grey_in:
                cord |= tst(q[rest])
            ok[rest] = cord
        return ok, lab
    old, stl = {}, {}
    for d in args.trunks:
        idx = json.load(open(os.path.join(d, "root_fibers.json")))
        for k, v in idx["roots"].items():
            stl[tuple(k.split())] = v["stl"]
        for f in idx["fibers"]:
            old.setdefault((f["tract"], f["level"], f["side"]), []).append(
                np.asarray(json.load(open(os.path.join(d, f["name"] + ".json")))["points"], float))
    recs = [r for r in json.load(open(args.roots))["roots"] if r["nerve"] in args.levels]
    PR.PER_ROOT = PER_ROOTLET*len(recs[0]["paths"]["rootlets"])
    index, report, bodies = [], {}, {}
    for rec in sorted(recs, key=lambda r: (r["kind"], int(r["nerve"][1:]), r["side"])):
        tract, level, side = TRACT[rec["kind"]], rec["nerve"], rec["side"]
        key = "%s %s %s" % (tract, level, side)
        dorsal = tract == "dr"
        # trunk bundle
        mid = trunk_midline(rec, old[(tract, level, side)], centre)
        if (tract, level, side) not in bodies:
            bodies[(tract, level, side)] = PR.all_of(InsideTester(*read_stl(os.path.join(G, stl[(tract, level, side)]))), in_root)
        trunk_f, binfo = PR.bundle(mid, np.full(len(mid), rec["paths"]["radius"]), bodies[(tract, level, side)])
        trunk_f = [resample(f, STEP_MM) for f in trunk_f]
        # rootlet fibres, foot -> BLEND_MM before the confluence
        rl = []
        for k, q in enumerate(rec["paths"]["rootlets"]):
            q = resample(np.asarray(q, float), STEP_MM/2)
            t = np.gradient(q, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]
            c = np.array([centre(x) for x in q])
            radial = q - c; radial[:, 2] = 0
            b = np.cross(t, radial); b /= np.linalg.norm(b, axis=1)[:, None]
            L = arc(q)[-1]
            for j in range(PER_ROOTLET):
                off = (j - (PER_ROOTLET - 1)/2)*2*OFFSET_MM
                f = q + off*b
                cut = np.searchsorted(arc(f), arc(f)[-1] - BLEND_MM)
                rl.append(dict(rootlet=k, pts=f[:cut + 1], dir_in=unit(-(q[3] - q[0])), L=L))
        # pair rootlet fibres with trunk positions
        heads = np.array([r["pts"][-1] for r in rl])
        joins = np.array([at_arc(f, TRUNK_JOIN_MM)[0] for f in trunk_f])
        ri, ti = linear_sum_assignment(np.linalg.norm(heads[:, None] - joins[None], axis=2))
        kept, segs = 0, []
        for a_, b_ in zip(ri, ti):
            r, tf = rl[a_], trunk_f[b_]
            name = "%s_%s_%s_r%d_%02d" % (tract, level, side, r["rootlet"], a_ % PER_ROOTLET)   # src/neuron reads *_NN.json
            A = r["pts"][-1]
            tA = unit(r["pts"][-1] - r["pts"][-4])
            B, iB = at_arc(tf, TRUNK_JOIN_MM)
            tB = unit(tf[min(iB + 2, len(tf) - 1)] - tf[max(iB - 2, 0)])
            link = hermite(A, tA, B, tB, max(10, int(np.linalg.norm(B - A)/0.02)))
            outward = dedupe(np.vstack([r["pts"], link[1:], tf[iB:]]))       # foot -> distal end
            # into the cord: from the grey target to the foot, arriving along the rootlet's own direction
            F = outward[0]
            g = np.arange(-3, 3 + 1e-9, 0.05)
            U, W = np.meshgrid(g, g, indexing="ij")
            Q = np.column_stack([F[0] + U.ravel(), F[1] + W.ravel(), np.full(U.size, F[2])])
            ok = np.zeros(len(Q), bool)
            for tst in grey_in:
                ok |= tst(Q)
            c = centre(F)
            ok &= grey_tree.query(Q)[0] >= GREY_DEPTH_MM
            ok &= np.sign(Q[:, 0] - c[0]) == np.sign(F[0] - c[0])
            ok &= (Q[:, 1] > c[1]) if dorsal else (Q[:, 1] < c[1])
            if not ok.any():
                print("  %s: no grey target; dropped" % name)
                continue
            aim = F + r["dir_in"]*0.3
            if dorsal:
                aim[0] -= np.sign(F[0] - c[0])*DR_MEDIAL_MM
            T = Q[ok][np.argmin(np.linalg.norm(Q[ok] - aim, axis=1))]
            cord = hermite(T, unit(F - T), F, -r["dir_in"], max(10, int(np.linalg.norm(F - T)/0.02)))
            full = resample(dedupe(np.vstack([cord, outward[1:]])), STEP_MM)
            # checks: bends; root tets from the foot outwards
            s = np.arange(0, arc(full)[-1], 0.25)
            qq = np.column_stack([np.interp(s, arc(full), full[:, k]) for k in range(3)])
            u1, u0 = qq[2:] - qq[1:-1], qq[1:-1] - qq[:-2]
            bend = np.degrees(np.arccos(np.clip((u1*u0).sum(1)/np.linalg.norm(u1, axis=1)/np.linalg.norm(u0, axis=1), -1, 1)))
            if bend.max() > MAX_BEND_DEG:
                print("  %s: bends %.0f deg at %.1f mm; dropped" % (name, bend.max(), s[1 + np.argmax(bend)]))
                continue
            Lc = arc(cord)[-1]
            ss = np.arange(0, arc(full)[-1], CHECK_MM)
            qq = np.column_stack([np.interp(ss, arc(full), full[:, k]) for k in range(3)])
            good, lab = tissue_ok(qq)
            if not good.all():
                w = ss[~good]
                print("  %s: crosses %s at %.2f-%.2f mm from the grey end (%d samples); dropped"
                      % (name, sorted(set(lab[~good]) - {""}) or ["outside the cord and the extract"], w.min(), w.max(), (~good).sum()))
                continue
            seg = dict(rootlet=r["rootlet"], intramedullary_mm=round(float(Lc), 2),
                       rootlet_mm=round(float(arc(r["pts"])[-1] + arc(link)[-1]), 2),
                       trunk_mm=round(float(arc(tf)[-1] - TRUNK_JOIN_MM), 2), max_bend_deg=round(float(bend.max()), 1),
                       foot_z_mm=round(float(F[2]), 2), grey_end_mm=np.round(T, 3).tolist())
            out = dict(name=name, units="mm", tract=tract, level=level, side=side, kind="abeta", anatomically_validated=False,
                       points=np.round(full, 4).tolist(),
                       allowed_tissues=["root", "csf", "white", "grey"], length_mm=round(float(arc(full)[-1]), 2),
                       points_from="grey matter (cord end)", segments=seg,
                       purpose="%s %s %s fibre: %s, rootlet %d, root, %s (src/atlas/place_rootlet_fibers.py)" % (
                           level, side, "dorsal root" if dorsal else "ventral root",
                           "dorsal horn" if dorsal else "ventral horn", r["rootlet"],
                           "to the DRG" if dorsal else "to the spinal nerve's end"))
            with open(os.path.join(args.out, name + ".json"), "w") as fh:
                json.dump(out, fh)
            index.append(dict(name=name, tract=tract, level=level, side=side, length_mm=out["length_mm"]))
            segs.append(seg)
            kept += 1
        report[key] = dict(kept=kept, of=len(rl), rootlets_with_fibres=len({s_["rootlet"] for s_ in segs}),
                           bundle=binfo, max_bend_deg=max((s_["max_bend_deg"] for s_ in segs), default=None),
                           length_mm=[round(min(x["intramedullary_mm"] + x["rootlet_mm"] + x["trunk_mm"] for x in segs), 1),
                                      round(max(x["intramedullary_mm"] + x["rootlet_mm"] + x["trunk_mm"] for x in segs), 1)] if segs else None)
        print("%-3s %-4s %-5s %2d/%d fibres on %d/%d rootlets | into cord %.2f-%.2f mm | max bend %s | length %s mm | bundle trimmed %s mm" % (
            tract, level, side, kept, len(rl), report[key]["rootlets_with_fibres"], len(rec["paths"]["rootlets"]),
            min((s_["intramedullary_mm"] for s_ in segs), default=0), max((s_["intramedullary_mm"] for s_ in segs), default=0),
            report[key]["max_bend_deg"], report[key]["length_mm"], binfo.get("trimmed_mm")), flush=True)
    with open(os.path.join(args.out, "root_fibers.json"), "w") as fh:
        json.dump(dict(geometry=os.path.relpath(G, ROOT), roots_design=args.roots, trunks=args.trunks, root_mesh=args.root_mesh,
                       roots=report, fibers=index, method=__doc__), fh, indent=1)


if __name__ == "__main__":
    main()
