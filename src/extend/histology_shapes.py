"""Cord and gray-matter shapes from real tissue: Cramer & Darby 2014 Fig. 9-6
(Nolte 2002, myelin stain) at the T5, T10 and L2 segments.

    src/extend/.venv/bin/python src/extend/histology_shapes.py FIG9_6.jpg [--check DIR]

FIG9_6.jpg is the figure's photo as embedded in the PDF (book p. 356, PDF page
365): pdfimages -f 365 -l 365 -j Clinical_Anatomy...pdf fig9_6. The image is
not stored here, only the shapes derived from it, in data/histology_shapes.json:
for each segment the cord outline and the gray matter as contours in
normalized coordinates (u / half-width, v / half-depth; u = +left, v = +dorsal),
made left-right symmetric, plus the measured size and proportions.

White matter stains dark purple, gray matter nearly colorless, so gray matter is
segmented on color saturation (a brightness threshold also takes the paler band
of white matter under the pia). Threshold: per-panel Otsu on saturation inside
the cord. Kept: the connected H, plus islands near the center (Clarke's
nucleus), minus the dorsal median septum. Each shape is symmetrized by averaging
its signed distance with its mirror image, then lightly smoothed.
Scale: 0.01944 mm per image pixel, from the figure's 'actual size' outline of
T10 (8.30 mm wide); the C8 outline gives the same scale within 1.1%.
"""
import argparse
import json
import os

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure
from skimage.filters import threshold_otsu
from skimage.morphology import disk, opening

MM_PER_PX = 0.01944
PANELS = {"T5": (100, 1230, 620, 1594), "T10": (800, 20, 1259, 400), "L2": (815, 455, 1259, 830)}
HERE = os.path.dirname(os.path.abspath(__file__))


def sdf(mask, h=1.0):
    return (ndi.distance_transform_edt(~mask) - ndi.distance_transform_edt(mask)) * h


def midline_tilt(rgb):
    """Angle (deg) of the ventral median fissure from vertical, from the notch
    pixels of the convex hull in the ventral middle of the section."""
    L = ndi.gaussian_filter(rgb.mean(2), 1.0)
    T = ndi.binary_fill_holes(L < 236)
    lab, n = ndi.label(T)
    T = lab == (int(np.argmax(ndi.sum(T, lab, range(1, n + 1)))) + 1)
    rr, cc = np.nonzero(T)
    hull = np.zeros_like(T)
    hull[rr.min():rr.max() + 1, cc.min():cc.max() + 1] = measure.regionprops(T.astype(int))[0].image_convex
    cy, cx = 0.5 * (rr.min() + rr.max()), 0.5 * (cc.min() + cc.max())
    W = cc.max() - cc.min()
    notch = hull & ~T
    notch[: int(cy)] = False
    notch[:, : int(cx - 0.12 * W)] = False
    notch[:, int(cx + 0.12 * W):] = False
    lab, n = ndi.label(notch)
    if not n:
        return 0.0
    k = int(np.argmax(ndi.sum(notch, lab, range(1, n + 1)))) + 1
    y, x = np.nonzero(lab == k)
    if np.ptp(y) < 10:
        return 0.0
    slope = np.polyfit(y, x, 1)[0]                 # dx per dy
    return float(np.degrees(np.arctan(slope)))


def segment(rgb):
    L = ndi.gaussian_filter(rgb.mean(2), 1.0)
    T = ndi.binary_fill_holes(L < 236)
    lab, n = ndi.label(T)
    T = lab == (int(np.argmax(ndi.sum(T, lab, range(1, n + 1)))) + 1)
    Te = ndi.binary_erosion(T, iterations=3)
    S = ndi.gaussian_filter(rgb.max(2) - rgb.min(2), 2.0)
    G = opening((S < threshold_otsu(S[Te])) & Te, disk(1))
    ys, xs = np.nonzero(T)
    cy, cx = 0.5 * (ys.min() + ys.max()), 0.5 * (xs.min() + xs.max())
    W, D = xs.max() - xs.min() + 1, ys.max() - ys.min() + 1
    lab, n = ndi.label(G)
    sizes = ndi.sum(G, lab, range(1, n + 1))
    main = int(np.argmax(sizes)) + 1
    keep = [main]
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        if i == main or sizes[i - 1] < 20:
            continue
        yc, xc = 0.5 * (sl[0].start + sl[0].stop), 0.5 * (sl[1].start + sl[1].stop)
        # Clarke's nucleus sits beside the midline; the septum sits on it
        if 0.04 * W < abs(xc - cx) < 0.25 * W and abs(yc - cy) < 0.2 * D:
            keep.append(i)
    G = np.isin(lab, keep)
    # the dorsal median septum is pale too: no gray on the dorsal midline
    yy, xx = np.mgrid[0:G.shape[0], 0:G.shape[1]]
    G &= ~((np.abs(xx - cx) < 0.03 * W) & (yy < cy - 0.03 * D))
    # join Clarke's islands to the horn base and fill pinholes (capillaries)
    G = ndi.binary_fill_holes(ndi.binary_closing(G, structure=disk(2), iterations=1)) & T
    return T, G, (cy, cx), (W, D)


def symmetric_sdf(mask, cx):
    """Signed distance (px) averaged with its mirror about column cx."""
    d = sdf(mask)
    # mirror about cx with linear interpolation along x
    h, w = d.shape
    xs = np.arange(w)
    xm = 2 * cx - xs
    dm = np.stack([np.interp(xm, xs, row, left=row[0], right=row[-1]) for row in d])
    return 0.5 * (d + dm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("image")
    ap.add_argument("--out", default=os.path.join(HERE, "data", "histology_shapes.json"))
    ap.add_argument("--check", default=None, help="write overlay PNGs here")
    ap.add_argument("--smooth-px", type=float, default=1.5)
    a = ap.parse_args()
    img = np.asarray(Image.open(a.image).convert("RGB")).astype(float)
    out = dict(source="Cramer & Darby 2014, Fig. 9-6 (from Nolte 2002), myelin-stained sections; shapes only",
               mm_per_px=MM_PER_PX, axes="u = +left (normalized by half-width), v = +dorsal (normalized by half-depth)",
               segments={})
    for name, (x0, y0, x1, y1) in PANELS.items():
        rgb = img[y0:y1, x0:x1]
        tilt = midline_tilt(rgb)
        if abs(tilt) > 0.5:                              # level the midline before mirroring
            rgb = np.stack([ndi.rotate(rgb[..., c], -tilt, reshape=False, order=1, mode="constant", cval=255.0)
                            for c in range(3)], axis=-1)
        T, G, (cy, cx), (W, D) = segment(rgb)
        dT = ndi.gaussian_filter(symmetric_sdf(T, cx), a.smooth_px)
        dG = ndi.gaussian_filter(symmetric_sdf(G, cx), a.smooth_px)
        cont = {}
        for nm, d in (("cord", dT), ("gray", dG)):
            cs = measure.find_contours(d, 0.0)
            C = max(cs, key=len)                         # (row, col)
            u = (C[:, 1] - cx) / (W / 2.0)
            v = (cy - C[:, 0]) / (D / 2.0)
            cont[nm] = np.c_[u, v].round(4).tolist()
        Ts, Gs = dT < 0, (dG < 0) & (dT < 0)
        # ventral median fissure: deepest notch in the ventral midline band of the convex hull
        hull = measure.regionprops(Ts.astype(int))[0].image_convex
        rr, cc = np.nonzero(Ts)
        full = np.zeros_like(Ts)
        full[rr.min():rr.max() + 1, cc.min():cc.max() + 1] = hull
        notch = full & ~Ts
        band = np.zeros_like(Ts)
        band[int(cy):, int(cx - 0.04 * W):int(cx + 0.04 * W) + 1] = True
        nr = np.nonzero((notch & band).any(1))[0]
        fis = (rr.max() - nr.min()) / float(D) if nr.size else 0.0
        out["segments"][name] = dict(
            midline_tilt_corrected_deg=round(tilt, 1),
            width_mm=round(W * MM_PER_PX, 2), depth_mm=round(D * MM_PER_PX, 2),
            gray_fraction=round(float(Gs.sum() / Ts.sum()), 3),
            fissure_depth_fraction=round(float(fis), 3),
            contours_normalized=cont)
        print("%-3s tilt %+.1f deg  %.2f x %.2f mm  gray %.3f  fissure %.2f of depth  (%d cord / %d gray contour points)" % (
            name, tilt, W * MM_PER_PX, D * MM_PER_PX, Gs.sum() / Ts.sum(), fis, len(cont["cord"]), len(cont["gray"])))
        if a.check:
            os.makedirs(a.check, exist_ok=True)
            vis = rgb.copy()
            for M, col in ((Ts, (0, 200, 0)), (Gs, (255, 140, 0))):
                vis[M ^ ndi.binary_erosion(M)] = col
            Image.fromarray(vis.astype(np.uint8)).resize(((x1 - x0) * 2, (y1 - y0) * 2), Image.NEAREST).save(
                os.path.join(a.check, "histology_shape_%s.png" % name))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(out, open(a.out, "w"), indent=1)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
