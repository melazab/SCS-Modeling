"""Fill RADO's two ~1 mm channels through each vertebral body (spec [bone]).

    src/extend/.venv/bin/python src/extend/fill_channels.py IN.STL OUT.STL [--h 0.1] [--close-mm 0.7]

Each RADO vertebra has genus 3: the vertebral foramen (canal) plus two thin
tunnels through the body that hold no vessel, so they are unlabelled space.
The body is voxelized from manifold3d slices, closed morphologically with a
ball a little wider than the channels, and the added voxels that form long thin
components (the tunnels) are meshed and unioned back. Elsewhere the closing
adds nothing that is kept, so the bone's own surface is untouched.
"""
import argparse
import os
import sys

import numpy as np
import manifold3d as m3
from scipy import ndimage as ndi
from skimage import measure
from skimage.draw import polygon as draw_polygon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402


def voxelize(M, h, pad):
    lo, hi = np.array(M.bounding_box()).reshape(2, 3)
    lo, hi = lo - pad, hi + pad
    shape = np.ceil((hi - lo) / h).astype(int) + 1
    G = np.zeros(shape, bool)
    for k in range(shape[2]):
        z = lo[2] + k * h
        for P in M.slice(z).to_polygons():
            P = np.asarray(P)
            rr, cc = draw_polygon((P[:, 0] - lo[0]) / h, (P[:, 1] - lo[1]) / h, shape[:2])
            G[rr, cc, k] ^= True
    return G, lo


def ball(r):
    n = int(np.ceil(r))
    z, y, x = np.mgrid[-n:n + 1, -n:n + 1, -n:n + 1]
    return x * x + y * y + z * z <= r * r


def fill(M, h=0.1, close_mm=0.7, min_mm3=5.0, max_mm3=120.0, min_elong=8.0):
    G, lo = voxelize(M, h, pad=2 * close_mm)
    C = ndi.binary_closing(G, structure=ball(close_mm / h), iterations=1)
    add = C & ~G
    lab, n = ndi.label(add)
    pieces = []
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        m = lab[sl] == i
        vol = m.sum() * h ** 3
        if not (min_mm3 <= vol <= max_mm3):
            continue
        idx = np.argwhere(m) * h
        ev = np.linalg.svd(idx - idx.mean(0), compute_uv=False)
        if ev[0] / max(ev[1], 1e-9) < min_elong:
            continue
        pieces.append((i, sl, vol, ev[0] / ev[1]))
    out, info = M, []
    for i, sl, vol, el in pieces:
        m = np.pad(lab[sl] == i, 4)
        m = ndi.binary_dilation(m, iterations=2) & np.pad(C[sl], 4)   # overlap the tunnel wall, stay inside the closed hull
        V, F, _n, _v = measure.marching_cubes(m.astype(np.float32), 0.5)
        V = (V - 4 + np.array([s.start for s in sl])) * h + lo
        Mf = mk.manifold(V, F[:, ::-1])
        if Mf.status() != m3.Error.NoError or Mf.volume() <= 0:
            Mf = mk.manifold(V, F)
        if Mf.status() == m3.Error.NoError and Mf.volume() > 0:
            out = out + Mf
            info.append(dict(volume_mm3=round(float(vol), 2), elongation=round(float(el), 1)))
    # voids the fill closed off against the tunnel wall: fill them too
    keep = [c for c in out.decompose() if c.volume() > 0 or c.volume() < -1.0]
    return m3.Manifold.compose(keep), info


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--h", type=float, default=0.1)
    ap.add_argument("--close-mm", type=float, default=0.7)
    a = ap.parse_args()
    M, _tol = mk.load_manifold(a.inp)
    M2, info = fill(M, a.h, a.close_mm)
    mk.write_stl(a.out, mk.manifold_tri(M2), b"src/extend/fill_channels.py")
    print("%s: genus %d -> %d, volume %.1f -> %.1f mm3, channels filled: %s" % (
        os.path.basename(a.inp), M.genus(), M2.genus(), M.volume(), M2.volume(), info))


if __name__ == "__main__":
    main()
