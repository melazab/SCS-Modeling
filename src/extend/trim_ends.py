"""Clean end faces where several tissues end in one plane: the canal's two ends and each nerve's lateral end.

    src/extend/.venv/bin/python src/extend/trim_ends.py prepare SET_DIR     # before the partition (assembled set)
    src/extend/.venv/bin/python src/extend/trim_ends.py trim SET_DIR        # after it (conformal or preview set)

Where a lower tissue and a higher one end in the same plane (the CSF or fat around a canal vessel at the canal's
end; a nerve's dural cover around its core at the nerve's end), subtracting the higher from the lower leaves a
zero-thickness double layer over the higher body's end cap: coplanar faces of opposite orientation, which FreeCAD
draws as a smear (vessels at the canal ends, a cover over a nerve's end). Measured on the v16 preview: all 1,783 inward-facing triangles
of the CSF's and fat's end caps lie over a vessel's cap.
So the end caps are never made by the partition:
  prepare: each body that ends in such a plane is extended EXT_MM past it (its own cross-section, extruded), so the
           partition cuts through bodies, never along a shared plane; the planes go to trim_ends.json;
  trim:    after the partition every body is cut back by the same plane, inside a cylinder around the end only, so
           all the end caps come from one cut and meet edge to edge.
Planes: the canal ends from the CSF body's own end caps; a nerve's from its core's end face (fit_covers.end_face),
for free ends only: an end inside another nerve's root tissue or dural cover is a junction and is left whole.
"""
import glob
import json
import os
import sys

import manifold3d as m3
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402
import fit_covers as fc  # noqa: E402

PREFIX = "T8-10 - "
EXT_MM = 0.5
CANAL_R_MM = 20.0
NERVE_PAD_MM = 0.4
CUT_INSIDE_MM = 1e-3
CSF = "neuro_CSF-1__extended_up4"
CANAL_ENDERS = ("neuro_blood_in_fat-1__extended_up4", "neuro_blood_next_to_WM-1__extended_up4")
CORES = ("AprilDorsalRootsInside", "AprilDorsolBranchInside")
LAYERS = (("AprilDorsalRootsInside", ("AprilDorsalRootsMiddle", "AprilDorsalRootsOutsideMenginges")),
          ("AprilDorsolBranchInside", ("AprilDorsolBranchMiddle", "AprilDorsolBranchOutsidMenging")))


def plane_frame(p, n):
    """3x4 world->plane matrix (z along n, origin p) and its inverse"""
    x = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    x /= np.linalg.norm(x)
    y = np.cross(n, x)
    R = np.array([x, y, n])
    fwd = np.c_[R, -R @ p]
    inv = np.c_[R.T, p]
    return fwd, inv


def extend(M, p, n, ext=EXT_MM):
    """M with its cross-section at the plane (p, outward n) extruded ext past it"""
    fwd, inv = plane_frame(p, n)
    L = M.transform(fwd.tolist())
    cs = L.slice(-1e-3)
    if cs.is_empty():
        return M, 0.0
    prism = m3.Manifold.extrude(cs, ext + 2e-3).translate([0.0, 0.0, -1e-3])
    out = (L + prism).transform(inv.tolist())
    return out, float(cs.area())


def reaches(M, p, n, tol=0.05):
    """does M end at the plane (p, n): its extreme point along n lies within tol of it"""
    X = mk.manifold_tri(M).reshape(-1, 3)
    return abs(float((X @ n).max() - p @ n)) < tol


def cap_plane(M, frame, top):
    """the plane of a canal body's end cap: area-weighted, from triangles facing along the centreline"""
    tri = mk.manifold_tri(M)
    c = tri.mean(1)
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    a = 0.5 * np.linalg.norm(n, axis=1)
    n = n / np.maximum(2 * a, 1e-30)[:, None]
    s = frame.s_of(c)
    end = s.max() if top else s.min()
    t = frame.at(np.array([end]))[1][0] * (1 if top else -1)
    m = (np.abs(s - end) < 0.05) & (n @ t > 0.95)
    p = (c[m] * a[m, None]).sum(0) / a[m].sum()
    nn = (n[m] * a[m, None]).sum(0)
    return p, nn / np.linalg.norm(nn)


def prepare(d):
    frame = bc.Frame(json.load(open(os.path.join(d, "centreline.json"))))
    regions = []
    csf = mk.load_manifold(os.path.join(d, PREFIX + CSF + ".STL"))[0]
    for top in (False, True):
        p, n = cap_plane(csf, frame, top)
        regions.append(dict(name="canal %s" % ("top" if top else "bottom"), point=p.tolist(), normal=n.tolist(), radius=CANAL_R_MM))
        for stem in CANAL_ENDERS:
            f = os.path.join(d, PREFIX + stem + ".STL")
            if not os.path.exists(f):
                continue
            M = mk.load_manifold(f)[0]
            if reaches(M, p, n):
                M2, area = extend(M, p, n)
                os.remove(f)
                mk.write_stl(f, mk.manifold_tri(M2), b"src/extend/trim_ends.py")
                print("  %-44s extended %.1f mm past the canal %s (%.2f mm2 of cross-section)" % (stem[:44], EXT_MM, "top" if top else "bottom", area))
    # every nerve body with its sheath: a junction is an end inside another nerve's root tissue OR its dural cover
    nerves = {f: mk.load_manifold(f)[0] for f in glob.glob(os.path.join(d, PREFIX + "*.STL"))
              if mk.pipe_of(os.path.basename(f)[:-4]) in ("root", "dura", "drg")}
    for core_key, layer_keys in LAYERS:
        for f in sorted(glob.glob(os.path.join(d, PREFIX + "*%s*.STL" % core_key))):
            core = mk.load_manifold(f)[0]
            p, n = fc.end_face(core, frame)
            if not np.all(np.isfinite(p)):
                continue
            stem = os.path.basename(f)[len(PREFIX):-4]
            # only a free end. RADO's ventral roots end where they join the spinal nerve, inside its root tissue or
            # just inside its dural cover (0.2-0.4 mm from its core). v16c probed 0.3 mm beyond the end against root
            # tissue only, took six such junctions for free ends, and the cut notched the spinal nerve, its cover and
            # the sleeve around them, leaving gaps in the meninges. Probe the end point itself too,
            # against sheaths as well.
            own = {f} | {f.replace(core_key, lk) for lk in layer_keys}
            probes = [m3.Manifold.sphere(0.08, 16).translate((p + t * n).tolist()) for t in (0.0, 0.3)]
            inside = sorted({os.path.basename(g_)[len(PREFIX):-4] for g_, M in nerves.items() if g_ not in own
                             for q in probes if (q ^ M).volume() > 1e-6})
            if inside:
                print("  %-60s joins %s: a junction, not an open end" % (stem[:60], ", ".join(s[:40] for s in inside[:2])))
                continue
            touched = []
            for g_ in [f] + [f.replace(core_key, lk) for lk in layer_keys]:
                if not os.path.exists(g_):
                    continue
                M = core if g_ == f else mk.load_manifold(g_)[0]
                if reaches(M, p, n):
                    M2, area = extend(M, p, n)
                    os.remove(g_)
                    mk.write_stl(g_, mk.manifold_tri(M2), b"src/extend/trim_ends.py")
                    touched.append(os.path.basename(g_)[len(PREFIX):-4].split(" ")[-1])
            X = mk.manifold_tri(core).reshape(-1, 3)
            r = float(np.linalg.norm((X - p) - np.outer((X - p) @ n, n), axis=1)[np.abs((X - p) @ n) < 1.0].max())
            regions.append(dict(name="nerve end %s" % stem, point=p.tolist(), normal=n.tolist(), radius=r + 0.47 + NERVE_PAD_MM, layers=touched))
    json.dump(dict(ext_mm=EXT_MM, regions=regions), open(os.path.join(d, "trim_ends.json"), "w"), indent=1)
    print("trim_ends prepare: %d end planes" % len(regions))


def trim(d, spec=None):
    spec = spec or os.path.join(d, "trim_ends.json")
    regions = json.load(open(spec))["regions"]
    cutters = []
    for rg in regions:
        p, n = np.array(rg["point"]), np.array(rg["normal"])
        _, inv = plane_frame(p, n)
        # from 1 um inside the plane: the cut passes through every body, never along a cap already lying in the plane
        cyl = m3.Manifold.cylinder(EXT_MM + 5.0, rg["radius"], rg["radius"], 64).translate([0.0, 0.0, -CUT_INSIDE_MM]).transform(inv.tolist())
        bb = np.array(cyl.bounding_box()).reshape(2, 3)
        cutters.append((rg["name"], cyl, bb))
    changed = 0
    for f in sorted(glob.glob(os.path.join(d, "*.STL"))):
        M = mk.load_manifold(f)[0]
        bb = np.array(M.bounding_box()).reshape(2, 3)
        hit = [c for c in cutters if (c[2][0] <= bb[1]).all() and (bb[0] <= c[2][1]).all()]
        if not hit:
            continue
        M2 = M
        for name, cyl, _ in hit:
            M2 = M2 - cyl
        if abs(M2.volume() - M.volume()) < 1e-6:
            continue
        pieces = [c for c in M2.decompose() if c.volume() > 1e-4]
        M2 = m3.Manifold.compose(pieces) if pieces else M2
        os.remove(f)
        mk.write_stl(f, mk.manifold_tri(M2), b"src/extend/trim_ends.py")
        changed += 1
        print("  %-70s %.3f mm3 past its end plane cut" % (os.path.basename(f)[:70], M.volume() - M2.volume()))
    print("trim_ends trim: %d bodies cut back to their end planes" % changed)


if __name__ == "__main__":
    mode, d = sys.argv[1], sys.argv[2]
    prepare(d) if mode == "prepare" else trim(d, sys.argv[3] if len(sys.argv) > 3 else None)
