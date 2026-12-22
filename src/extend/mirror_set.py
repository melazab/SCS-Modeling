"""Enforce strict bilateral symmetry on an assembled T6-T11 set by mirroring right -> left across x = x0.

    src/extend/.venv/bin/python src/extend/mirror_set.py [--set DIR] [--keep-side right|left]

Every body in the assembled set is handled in place (symlinks are unlinked before writing so upstream build
directories are never mutated):
  - Lateral bodies on the discarded side are removed.
  - Lateral bodies on the kept side (default: right, x < x0, which carries complete native dural covers,
    uniform lateral DRG offset, and clean foramen clearances) are mirrored across the centerline sagittal
    plane x = x0 with triangle winding reversed to preserve outward normals.
  - Midline bodies straddling x = x0 (vertebrae, intervertebral discs, spinal cord, gray matter, CSF sac,
    dura, epidural space) are trimmed to the kept half-space, stripped of the flat cut cap on x = x0,
    mirrored across x = x0, and welded along the shared boundary into one watertight manifold.

Runs after assemble_set.py and before fit_sleeves.py, fit_nerves.py, trim_ends.py prepare, and root_csf.py
so downstream sleeve trimming, nerve-end planes, and root CSF splitting operate identically on both sides.
"""
import argparse
import glob
import json
import os
import re
import sys

import manifold3d as m3
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
PLANE_TOL_MM = 1e-4
SIDE_MARGIN_MM = 0.5
MEAN_MARGIN_MM = 1.0


def mirrored_filename(fn, keep_side):
    """Map a kept-side STL filename to its mirrored contralateral filename while preserving
    tissue_map.yaml classification, conform.py junction-blend keys, trim_ends.py layer pairs,
    and label_set.py root patterns."""
    assert fn.endswith(".STL"), fn
    stem = fn[:-4]
    if keep_side == "right":
        m = re.sub(r"-(T\d+)R spec_(dorsal|ventral)_root$", r"-\1L spec_\2_root", stem)
        if m != stem:
            return m + ".STL"
        if stem.endswith("_trunk_right"):
            return stem[:-len("_trunk_right")] + "_trunk_left.STL"
        return stem + "__mirrorL.STL"
    m = re.sub(r"-(T\d+)L spec_(dorsal|ventral)_root$", r"-\1R spec_\2_root", stem)
    if m != stem:
        return m + ".STL"
    if stem.endswith("_trunk_left"):
        return stem[:-len("_trunk_left")] + "_trunk_right.STL"
    return stem + "__mirrorR.STL"


def mirror_triangles(tri, x0):
    """Mirror (n, 3, 3) triangles across x = x0 and flip winding so outward normals are preserved."""
    out = np.asarray(tri, dtype=np.float64).copy()
    out[:, :, 0] = 2.0 * x0 - out[:, :, 0]
    return out[:, ::-1, :]


def symmetrize_midline(M, x0, keep_side):
    """Build a single watertight bilaterally symmetric manifold from the kept half of M."""
    if keep_side == "right":
        normal, offset = [-1.0, 0.0, 0.0], -x0      # keep x <= x0
    else:
        normal, offset = [1.0, 0.0, 0.0], x0        # keep x >= x0
    half = M.trim_by_plane(normal, offset)
    tri_h = mk.manifold_tri(half)
    on_plane = np.all(np.abs(tri_h[:, :, 0] - x0) < PLANE_TOL_MM, axis=1)
    tri_h = tri_h[~on_plane].copy()
    near = np.abs(tri_h[:, :, 0] - x0) < PLANE_TOL_MM
    tri_h[near, 0] = x0
    tri_m = mirror_triangles(tri_h, x0)
    tri = np.concatenate([tri_h, tri_m], axis=0)
    V, F = mk.weld(tri, 1e-5)
    S = mk.manifold(V, F)
    if S.status() != m3.Error.NoError:
        raise RuntimeError("symmetrize_midline failed: %s" % S.status())
    return S


def write_fresh(path, tri, header):
    if os.path.lexists(path):
        os.unlink(path)
    mk.write_stl(path, tri, header)


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    ap.add_argument("--keep-side", choices=("right", "left"), default="right")
    a = ap.parse_args()

    cl = json.load(open(os.path.join(a.set, "centreline.json")))
    x0 = float(np.median(np.asarray(cl["points_mm"], dtype=float)[:, 0]))
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))

    kept_lat, dropped_lat, midline = [], [], []
    for f in files:
        bn = os.path.basename(f)
        tri = mk.read_tri(f)
        dx = tri[:, :, 0] - x0
        is_right = dx.max() < SIDE_MARGIN_MM and dx.mean() < -MEAN_MARGIN_MM
        is_left = dx.min() > -SIDE_MARGIN_MM and dx.mean() > MEAN_MARGIN_MM
        if (a.keep_side == "right" and is_right) or (a.keep_side == "left" and is_left):
            kept_lat.append((f, bn, tri))
        elif (a.keep_side == "right" and is_left) or (a.keep_side == "left" and is_right):
            dropped_lat.append((f, bn))
        else:
            midline.append((f, bn))

    # Remove all lateral bodies on the discarded side first so renamed targets cannot collide.
    for f, _bn in dropped_lat:
        os.unlink(f)

    mirrored_names = []
    for f, bn, tri in kept_lat:
        new_bn = mirrored_filename(bn, a.keep_side)
        orig_pipe = mk.pipe_of(bn[:-4].split(" - ", 1)[-1])
        new_pipe = mk.pipe_of(new_bn[:-4].split(" - ", 1)[-1])
        assert new_pipe == orig_pipe, "tissue mismatch: %s (%s) -> %s (%s)" % (bn, orig_pipe, new_bn, new_pipe)
        mtri = mirror_triangles(tri, x0)
        V, F = mk.weld(mtri, 1e-6)
        M = mk.manifold(V, F)
        assert M.status() == m3.Error.NoError, "mirrored %s not manifold: %s" % (new_bn, M.status())
        write_fresh(os.path.join(a.set, new_bn), mk.manifold_tri(M), b"src/extend/mirror_set.py")
        mirrored_names.append(new_bn)

    mid_report = {}
    for f, bn in midline:
        M = mk.load_manifold(f)[0]
        S = symmetrize_midline(M, x0, a.keep_side)
        pieces = S.decompose()
        assert len(pieces) == 1, "%s split into %d pieces after mirroring" % (bn, len(pieces))
        write_fresh(f, mk.manifold_tri(S), b"src/extend/mirror_set.py")
        mid_report[bn] = dict(vol_before_mm3=round(M.volume(), 2), vol_after_mm3=round(S.volume(), 2),
                              triangles=int(S.num_tri()))

    report = dict(
        keep_side=a.keep_side,
        x0_mm=round(x0, 6),
        dropped_lateral=len(dropped_lat),
        kept_lateral=len(kept_lat),
        mirrored_lateral=len(mirrored_names),
        symmetrized_midline=len(mid_report),
        midline=mid_report,
    )
    json.dump(report, open(os.path.join(a.set, "mirror_set.json"), "w"), indent=1)
    print("mirror_set (%s -> opposite about x0=%.4f mm): %d midline symmetrized, %d lateral dropped, %d lateral mirrored"
          % (a.keep_side, x0, len(mid_report), len(dropped_lat), len(mirrored_names)))


if __name__ == "__main__":
    main()
