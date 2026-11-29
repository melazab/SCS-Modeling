"""Make the vertebrae and discs meet the epidural cylinder: fill the narrow gaps between them, smoothly.

    src/extend/.venv/bin/python src/extend/fit_bone_canal.py [--set DIR] [--bone DIR] [--canal DIR] [--out DIR]

The epidural space is one smooth cylinder about the dura (build_canal.py; Cramer printed p. 46, "the region
immediately beneath the bony and ligamentous elements forming the vertebral canal"; the bone
meets it). RADO's bone does not follow it: in 34% of directions the bone reaches into it (the
partition trims that bone to the cylinder's surface, fat outranking vertebra and disc) and in 55% a gap of up to
3.5 mm separates them, which the solve would fill with 0.004 S/m soft tissue. This step closes those gaps: a
morphological closing of (bone and discs together with the canal) by a ball of CLOSE_R_MM fills every gap
narrower than twice that, meeting both surfaces tangentially, and leaves the wide openings (the intervertebral
foramina, the gaps between the laminae) open. Only the part within SHELL_MM of the canal is kept; each piece goes to
the nearest vertebra or disc, is contoured smoothly (marching cubes on a GRID_MM grid, simplified to 10 um) and
united with it. The bone and discs come out whole, into --out, which assemble_set.py applies last; the originals
are never changed, so a re-run starts from them.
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
from scipy.spatial import cKDTree
from skimage.draw import polygon as rasterize
from skimage.measure import marching_cubes

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402
import build_roots as br  # noqa: E402

PREFIX = "T8-10 - "
CLOSE_R_MM = 1.75
SHELL_MM = 3.5
GRID_MM = 0.15
MIN_PIECE_MM3 = 0.5


def voxelize(M, lo, shape, h):
    V = np.zeros(shape, bool)                                   # (nz, ny, nx)
    for k in range(shape[0]):
        for poly in M.slice(lo[2] + (k + 0.5) * h).to_polygons():
            P = np.asarray(poly)
            if len(P) >= 3:
                rr, cc = rasterize((P[:, 1] - lo[1]) / h - 0.5, (P[:, 0] - lo[0]) / h - 0.5, shape[1:])
                V[k, rr, cc] ^= True
    return V


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"))
    ap.add_argument("--canal", default=os.path.join(g, "normal_t6_t11_canal"))
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_fit"))
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    canal = br.Canal(os.path.join(a.canal, "sections.npz"), frame)
    cyl = br.solid_from_contours(canal, "epidural_outer")
    files = sorted(glob.glob(os.path.join(a.bone, PREFIX + "V1-*.STL"))) + sorted(glob.glob(os.path.join(a.set, PREFIX + "T_disk*.STL")))
    bodies = [(os.path.basename(f), mk.load_manifold(f)[0]) for f in files]
    h = GRID_MM
    b = np.array(cyl.bounding_box()).reshape(2, 3)
    lo, hi = b[0] - SHELL_MM - 1.0, b[1] + SHELL_MM + 1.0
    shape = tuple(np.ceil((hi - lo) / h).astype(int)[::-1])
    box = m3.Manifold.cube((hi - lo).tolist()).translate(lo.tolist())
    print("grid %s (%.0fM voxels, %.2f mm)" % (shape, np.prod(shape) / 1e6, h), flush=True)
    canal_v = voxelize(cyl, lo, shape, h)
    bone_v = np.zeros(shape, bool)
    for fn, M in bodies:
        Mb = M ^ box
        if not Mb.is_empty():
            bone_v |= voxelize(Mb, lo, shape, h)
    A = canal_v | bone_v
    r = CLOSE_R_MM / h
    dil = ndi.distance_transform_edt(~A) <= r
    closed = ndi.distance_transform_edt(dil) > r
    del dil
    shell = ndi.distance_transform_edt(~canal_v) <= SHELL_MM / h
    G = closed & ~A & shell
    del closed, shell
    print("gap fill: %.0f mm3 before assignment (%.0f s)" % (G.sum() * h ** 3, time.time() - t0), flush=True)
    # each filled voxel to the nearest vertebra or disc surface
    samples, owner = [], []
    for i, (fn, M) in enumerate(bodies):
        P = mk.manifold_tri((M ^ box).refine_to_length(0.5)).reshape(-1, 3) if not (M ^ box).is_empty() else np.zeros((0, 3))
        samples.append(P)
        owner.append(np.full(len(P), i))
    samples, owner = np.vstack(samples), np.concatenate(owner)
    idx = np.argwhere(G)
    Xg = lo + (idx[:, ::-1] + 0.5) * h
    near = owner[cKDTree(samples).query(Xg, workers=-1)[1]]
    report = {}
    for i, (fn, M) in enumerate(bodies):
        sel = idx[near == i]
        vol = len(sel) * h ** 3
        if vol < MIN_PIECE_MM3:
            continue
        k0, k1 = sel.min(0) - 3, sel.max(0) + 4
        k0 = np.maximum(k0, 0)
        sub = np.zeros(tuple(k1 - k0), bool)
        sub[tuple((sel - k0).T)] = True
        # reach 1 voxel into its own bone and into the canal, so the union is solid and the partition trims at the cylinder
        own = (A[k0[0]:k1[0], k0[1]:k1[1], k0[2]:k1[2]])
        sub |= ndi.binary_dilation(sub) & own
        f = ndi.gaussian_filter(sub.astype(np.float32), 1.0)
        f = np.pad(f, 1)
        verts, faces, _, _ = marching_cubes(f, 0.5, spacing=(h, h, h), method="lewiner")
        P = verts[:, ::-1] + lo + (k0[::-1] - 1 + 0.5) * h
        Gm = mk.manifold(P, faces[:, ::-1])
        if Gm.status() != m3.Error.NoError:
            Gm = mk.manifold(*mk.weld(P[faces[:, ::-1]], 1e-6))
        if Gm.volume() < 0:
            Gm = mk.manifold(P, faces)
        Gm = Gm.simplify(0.01)
        Mn = M + Gm
        Mn = m3.Manifold.compose([c for c in Mn.decompose() if c.volume() > MIN_PIECE_MM3])
        mk.write_stl(os.path.join(a.out, fn), mk.manifold_tri(Mn), b"src/extend/fit_bone_canal.py")
        report[fn[len(PREFIX):-4]] = dict(filled_mm3=round(vol, 1), volume_before=round(M.volume(), 1), volume_after=round(Mn.volume(), 1),
                                          pieces=len(Mn.decompose()))
        print("  %-26s +%.1f mm3 (%.1f -> %.1f), %d piece(s)" % (fn[len(PREFIX):-4], vol, M.volume(), Mn.volume(), len(Mn.decompose())), flush=True)
    json.dump(report, open(os.path.join(a.out, "fit_bone_canal.json"), "w"), indent=1)
    print("bone: %d bodies meet the cylinder (%.0f s) -> %s" % (len(report), time.time() - t0, a.out))


if __name__ == "__main__":
    main()
