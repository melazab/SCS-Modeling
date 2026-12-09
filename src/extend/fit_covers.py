"""Every spinal nerve's dural cover, built one way on both sides, lying on the nerve.

    src/extend/.venv/bin/python src/extend/fit_covers.py [--roots DIR] [--bone DIR] [--out DIR] [--wall MM]

RADO wraps each right main root in a dural cover, "AprilRootMainRootL-k AprilDorsalRootsOutsideMengingesL-1", a
sheath from the sac (|u| 6 mm) out to the nerve's end (|u| 41 mm). It has no left counterpart at any level, in
its own STL_files or anywhere downstream, so the left nerves run bare past their sleeves. The cover is
added here, meeting the surrounding tissue as cleanly as on the right.

RADO's right nerve, cut across, is the same all along: a core of radius 0.60 mm, a "Middle" ring 0.61-0.85 mm out
to |u| 23 mm, and the cover, a ring 0.84-1.07 mm (a 0.23 mm wall) ending flush with the nerve, open, which past the
middle ring leaves an empty 0.24 mm gap around the core. Its ventral roots' covers leave the same gap (0.24 mm,
measured 2026-11-28). v16: does any tissue (CSF?) lie between the meninges and the spinal nerve, or does the cover follow RADO? Cramer
printed p. 51, the dural root sleeve becomes the nerve's epineurium at the foramen's lateral border, and the arachnoid ends
at the ganglion, so nothing lies between the nerve and its cover. Every cover, RADO's own included, is therefore
rebuilt here the same way, on the nerve, with RADO's outer surface; RADO's covers keep their extent (their lateral
end face), the dorsal covers RADO left out end at the nerve's own end face. Each left cover is built around its own nerve, not
mirrored from the right (the left nerves are longer, |u| 47-48 mm against 41, and not mirror images): the points
within --wall (0.47 mm) of the core, so its outer surface, the interface with the surrounding tissue, lies 1.07 mm
from the axis as on the right, while its inner side sits on the core with no gap; over the middle ring it keeps
RADO's 0.22 mm (where the middle bulges, the cover follows it rather than let nerve tissue through its surface). A signed distance field on a 0.06 mm grid, smoothed by one voxel and contoured by marching cubes,
gives a smooth closed sheath, cut flat at the nerve's own end face so it ends flush and open as on the
right; it is simplified to within 20 um (~8,000
triangles, as RADO's covers). The vertebrae are subtracted, as RADO's right covers touch no bone. The partition
keeps the nerve inside (roots outrank dura) and fuses each cover with its sleeve, as on the right. Written beside the roots (build_roots.py's directory) under
the right covers' name pattern with R for L, so fit_rami.py and fit_sleeves.py treat them like any dural body.
"""
import argparse
import glob
import json
import os
import sys
import time

import manifold3d as m3
import numpy as np
from scipy import ndimage as ndi
from skimage.draw import polygon as rasterize
from skimage.measure import marching_cubes

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

PREFIX = "T8-10 - "
# (root body glob, core, middle, cover): RADO's dorsal covers exist on its "L" files only, its ventral ones on both
FAMILIES = (("AprilRootMainRootR-*", "AprilDorsalRootsInsideR-1", "AprilDorsalRootsMiddleR-1", "AprilDorsalRootsOutsideMengingesR-1"),
            ("AprilRootMainRootL-*", "AprilDorsalRootsInsideL-1", "AprilDorsalRootsMiddleL-1", "AprilDorsalRootsOutsideMengingesL-1"),
            ("AprilRootBranchRootR-*", "AprilDorsolBranchInsideR-1", "AprilDorsolBranchMiddleR-1", "AprilDorsolBranchOutsidMengingR-1"),
            ("AprilRootBranchRootL-*", "AprilDorsolBranchInsideL-1", "AprilDorsolBranchMiddleL-1", "AprilDorsolBranchOutsidMengingL-1"))
H_MM = 0.06


def voxelize(M, lo, shape, h):
    """Inside mask of a closed manifold on the grid lo + (i + 0.5) h (z-slices, even-odd fill)."""
    V = np.zeros(shape, bool)                                  # (nz, ny, nx)
    for k in range(shape[0]):
        cs = M.slice(lo[2] + (k + 0.5) * h)
        for poly in cs.to_polygons():
            P = np.asarray(poly)
            if len(P) < 3:
                continue
            rr, cc = rasterize((P[:, 1] - lo[1]) / h - 0.5, (P[:, 0] - lo[0]) / h - 0.5, shape[1:])
            V[k, rr, cc] ^= True
    return V


def sheath(parts, h=H_MM):
    """Closed solid of the points within wall_i mm of any solid S_i, for parts = [(S_i, wall_i)], smooth."""
    bb = np.array([np.array(S.bounding_box()).reshape(2, 3) + [[-w], [w]] for S, w in parts])
    lo = bb[:, 0].min(0) - 4 * h
    shape = tuple(np.ceil((bb[:, 1].max(0) + 4 * h - lo) / h).astype(int)[::-1])
    f = None
    for S, wall in parts:
        inside = voxelize(S, lo, shape, h)
        sd = (ndi.distance_transform_edt(~inside) - ndi.distance_transform_edt(inside)) * h - wall
        f = sd if f is None else np.minimum(f, sd)
    f = ndi.gaussian_filter(f, 1.0)
    f = np.pad(f, 1, constant_values=f.max())                  # closed surface
    verts, faces, _, _ = marching_cubes(f, 0.0, spacing=(h, h, h), method="lewiner")
    P = verts[:, ::-1] + lo - h + 0.5 * h                      # (z, y, x) -> (x, y, z), undo the pad
    M = mk.manifold(P, faces[:, ::-1])
    if M.status() != m3.Error.NoError:                         # weld float cracks, as load_manifold does
        M = mk.manifold(*mk.weld(P[faces[:, ::-1]], 1e-6))
    return M


def end_face(core, frame):
    """(point, outward normal) of the nerve core's lateral end face: the core's triangles near its end farthest
    from the cord axis whose normals run along the nerve, area-weighted."""
    tri = mk.manifold_tri(core)
    c = tri.mean(1)
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]); area = 0.5 * np.linalg.norm(n, axis=1)
    n = n / np.maximum(2 * area, 1e-30)[:, None]
    p_, t_, eu, ev = frame.at(frame.s_of(c))
    far = c[np.abs(((c - p_) * eu).sum(1)).argmax()]
    near_end = np.linalg.norm(c - far, axis=1) < 6.0
    ax = np.linalg.svd(c[near_end] - c[near_end].mean(0), full_matrices=False)[2][0]
    ax = ax if (far - c[near_end].mean(0)) @ ax > 0 else -ax
    face = near_end & (n @ ax > 0.8)                     # RADO's ventral nerves bend near the end: up to 20 deg off the 6 mm axis
    p = (c[face] * area[face, None]).sum(0) / area[face].sum()
    m = (n[face] * area[face, None]).sum(0)
    return p, m / np.linalg.norm(m)


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"), help="for its centreline")
    ap.add_argument("--roots", default=os.path.join(g, "normal_t6_t11_roots"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"))
    ap.add_argument("--out", default=None, help="default: --roots")
    ap.add_argument("--wall", type=float, default=0.47)
    ap.add_argument("--wall-middle", type=float, default=0.22, help="over the middle ring, as RADO's right covers")
    ap.add_argument("--simplify", type=float, default=0.02, help="mm (20 um: ~8,000 triangles, like RADO's covers)")
    a = ap.parse_args()
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    out = a.out or a.roots
    os.makedirs(out, exist_ok=True)
    bone = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in sorted(glob.glob(os.path.join(a.bone, PREFIX + "V1-*.STL")))],
                                     m3.OpType.Add)
    report = {}
    jobs = [(fc, CORE, MIDDLE, COVER) for glob_, CORE, MIDDLE, COVER in FAMILIES
            for fc in sorted(glob.glob(os.path.join(a.roots, PREFIX + glob_ + " " + CORE + "*.STL")))]
    for fc, CORE, MIDDLE, COVER in jobs:
        t0 = time.time()
        stem = os.path.basename(fc)[len(PREFIX):-4]
        core = mk.load_manifold(fc)[0]
        S = core
        parts = [(core, a.wall)]
        fm = fc.replace(CORE, MIDDLE)
        if os.path.exists(fm):                                 # the middle ring stays inside, under RADO's 0.22 mm
            mid = mk.load_manifold(fm)[0]
            parts.append((mid, a.wall_middle))
        cover = sheath(parts).simplify(a.simplify)
        rado = os.path.join(a.set, PREFIX + stem.replace(CORE, COVER) + ".STL")
        # RADO's own cover keeps its extent: its lateral end face; a cover RADO left out ends with the nerve
        p_end, n_end = end_face(mk.load_manifold(rado)[0] if os.path.exists(rado) else core, frame)
        cover = cover.trim_by_plane((-n_end).tolist(), float(-(n_end @ p_end)))
        if not cover.is_empty():
            cover = cover - bone
        pieces = sorted(cover.decompose(), key=lambda c: -c.volume())
        cover = pieces[0]                                      # crumbs left by the bone cut
        name = stem.replace(CORE, COVER)
        mk.write_stl(os.path.join(out, PREFIX + name + ".STL"), mk.manifold_tri(cover), b"src/extend/fit_covers.py")
        report[name] = dict(volume_mm3=round(cover.volume(), 2), wall_mm3=round((cover - S).volume(), 2),
                            core_outside_mm3=round((core - cover).volume(), 3),
                            middle_outside_mm3=round((mid - cover).volume(), 3) if os.path.exists(fm) else None,
                            crumbs_dropped=len(pieces) - 1, triangles=int(cover.num_tri()))
        print("  %-62s %6.1f mm3 wall; outside it: core %.3f, middle %s mm3; %d triangles (%.0f s)"
              % (name, report[name]["wall_mm3"], report[name]["core_outside_mm3"], report[name]["middle_outside_mm3"],
                 report[name]["triangles"], time.time() - t0), flush=True)
    json.dump(report, open(os.path.join(out, "fit_covers.json"), "w"), indent=1)
    print("covers: %d nerve covers built on their nerves" % len(report))


if __name__ == "__main__":
    main()
