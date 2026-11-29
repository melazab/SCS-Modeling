"""Cord and gray-matter template traced from Cramer & Darby Fig. 9-4 (segment T6).

    src/extend/.venv/bin/python src/extend/textbook_shapes.py FIG9_4.png [--out src/extend/data/cord_template_t6.json]

FIG9_4.png: pdfimages -f 359 -l 359 -j Clinical_Anatomy_of_the_Spine_Spinal_Cord_and_ANS_3e_2014.pdf fig9_4,
then inverted (the PDF stores ink amount: 0 = white). Fig. 9-4 is a line drawing (Cummings 1994): the left
half of the T6 section is plain gray fill (the right half carries the laminae), so the left half is traced
and mirrored, and the template is exactly symmetric. The drawing takes each dorsal horn to the surface at the
dorsolateral sulcus (between the dashed lines of Lissauer's tract), as this model requires (its dorsal rootlets
enter the gray matter).

Written (normalized: the cord's bounding box spans u, v in [-1, 1]; v = +dorsal; contours counter-clockwise,
starting at the most dorsal crossing of u = 0, evenly resampled):
  cord          the outline, with the drawn (narrow) ventral fissure filled in
  fissure_top   the deep end of the drawn fissure, normalized v
  gray[k]       the gray matter with its horns slimmed to width factor lam[k] about their own midlines;
                the commissure and the cap under the pia keep the drawn width (blended smoothly), and each
                dorsal horn cap runs 0.12 mm (nominal) past the pia so the 3D cut leaves no white sliver
  gray_fraction[k]  gray area / cord area (anisotropic scaling keeps this ratio)
  cap[side]     the middle of each dorsal horn's contact with the pia (the DREZ), normalized
Drawn gray is generous (textbook schematics enlarge it): at T8, PAM50's 6.3 mm2 needs lam ~ 0.67.
"""
import argparse
import json
import os

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure
from skimage.morphology import skeletonize

HERE = os.path.dirname(os.path.abspath(__file__))
PAD, Y0 = 30, 690
MM_PER_PX = 8.4 / 772.0          # nominal (T8 cord width over the traced width), for mm-based widths only
LAMS = [round(x, 3) for x in np.arange(0.35, 1.6001, 0.025)]
CAP_LAM_MIN = 0.67               # the horn's head keeps >= 2/3 of its drawn width
CAP_CHORD_MM = 0.90              # ... and meets the pia over >= 0.9 mm: a 0.6 mm rootlet foot sits on gray only


def canonical(P, n):
    P = np.asarray(P, float)
    area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
    if area < 0:
        P = P[::-1]
    Q = np.vstack([P, P[:1]])
    best, kb, tb = -np.inf, 0, 0.0
    for k in range(len(P)):
        a, b = Q[k], Q[k + 1]
        if (a[0] <= 0 < b[0]) or (b[0] <= 0 < a[0]):
            t = -a[0] / (b[0] - a[0]); v = a[1] + t * (b[1] - a[1])
            if v > best:
                best, kb, tb = v, k, t
    start = Q[kb] + tb * (Q[kb + 1] - Q[kb])
    P = np.vstack([start, Q[kb + 1:-1], Q[:kb + 1]])
    Q = np.vstack([P, P[:1]])
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]
    t = np.linspace(0, s[-1], n, endpoint=False)
    return np.c_[np.interp(t, s, Q[:, 0]), np.interp(t, s, Q[:, 1])]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("image")
    ap.add_argument("--out", default=os.path.join(HERE, "data", "cord_template_t6.json"))
    a = ap.parse_args()
    A = np.asarray(Image.open(a.image).convert("L")).astype(float)
    T = np.pad(A[Y0:1411, 0:905], PAD, constant_values=255)
    P = lambda y, x: (y - Y0 + PAD, x + PAD)                          # noqa: E731  page (row, col) -> crop
    dark = T < 110
    r0, c0 = P(1250, 360); r1, c1 = P(1300, 440)
    xs = np.nonzero(dark[r0:r1, c0:c1])[1] + c0
    xm = int(round(0.5 * (xs.min() + xs.max())))
    S = np.hstack([T[:, :xm], T[:, :xm][:, ::-1]])                      # the plain left half, mirrored
    dk = S < 110
    lab, _ = ndi.label(~dk)
    ext = lab == lab[0, 0]
    cord_open = ndi.binary_opening(ndi.binary_fill_holes(~ext) & ~(lab == lab[P(1270, 0)[0], xm]), iterations=2)
    # the cord with the drawn fissure filled (the build cuts its own slot of the spec's width)
    fis_col = np.abs(np.arange(S.shape[1]) - xm + 0.5) < 14
    rows = np.nonzero(cord_open.any(1))[0]
    cord = ndi.binary_closing(cord_open | (fis_col[None, :] & (np.arange(S.shape[0])[:, None] >= rows.min())
                                            & ndi.binary_fill_holes(ndi.binary_closing(cord_open, iterations=12))), iterations=2)
    cord = ndi.binary_fill_holes(cord)
    # deep end of the drawn fissure: the highest row of the opening on the midline
    fy = np.nonzero(~cord_open[:, xm] & cord[:, xm])[0]
    shade = (S > 180) & (S < 248)
    lg, _ = ndi.label(shade)
    gray = np.zeros_like(shade)
    for sd in [P(1170, 240), (P(1110, 0)[0], xm - 40), P(1000, 270)]:
        if lg[sd] > 0:
            gray |= lg == lg[sd]
    gray = ndi.binary_fill_holes(ndi.binary_closing(gray, iterations=2))
    gray = ndi.binary_dilation(gray, iterations=2) & cord
    rim = cord & ~ndi.binary_erosion(cord, iterations=6)
    gray |= rim & ndi.binary_dilation(gray, iterations=8)
    gray &= cord
    # normalization: cord bounding box -> [-1, 1]
    yy, xx = np.nonzero(cord)
    cx, cy = 0.5 * (xx.min() + xx.max()), 0.5 * (yy.min() + yy.max())
    hx, hy = 0.5 * (xx.max() - xx.min()), 0.5 * (yy.max() - yy.min())
    norm = lambda c: np.c_[(c[:, 1] - cx) / hx, -(c[:, 0] - cy) / hy]   # noqa: E731  (row, col) -> (u, v), dorsal up

    def contour(mask, sigma):
        f = ndi.gaussian_filter(mask.astype(float), sigma)
        c = max(measure.find_contours(f, 0.5), key=len)
        return norm(c)

    cord_c = canonical(contour(cord, 2.0), 640)
    fissure_top = float(-(fy.min() - cy) / hy) if len(fy) else -0.6
    # --- width factor family: slim each part toward its own midline (skeleton), keep the commissure and the cap
    depth = ndi.distance_transform_edt(cord) * MM_PER_PX
    sk = skeletonize(gray)
    half = ndi.distance_transform_edt(gray)
    dsk, ind = ndi.distance_transform_edt(~sk, return_indices=True)
    R_at = half[ind[0], ind[1]]
    U_mm = (np.arange(S.shape[1])[None, :] - cx) * MM_PER_PX * np.ones(S.shape)
    ramp = lambda x, a_, b_: np.clip((b_ - x) / (b_ - a_), 0.0, 1.0)  # noqa: E731
    keep_comm = ramp(np.abs(U_mm), 0.30, 0.80)                         # the commissure keeps its drawn thickness
    in_cap = ramp(depth, 0.35, 0.70)                                   # the head of the dorsal horn, under the pia
    cap = gray & (depth < 0.20)
    signed = (ndi.distance_transform_edt(cord) - ndi.distance_transform_edt(~cord)) * MM_PER_PX   # + inside
    # the DREZ: middle of each cap's contact with the pia, and the outward normal there
    cy_, cx_ = np.nonzero(cap & rim)
    gy, gx = np.gradient(-signed)
    caps, heads = {}, {}
    for side, m in (("left", cx_ > cx), ("right", cx_ < cx)):          # u = +left: image right of the midline
        c = np.c_[cy_[m], cx_[m]].mean(0)
        caps[side] = norm(c[None])[0].round(5).tolist()
        r_, c_ = int(round(c[0])), int(round(c[1]))
        nrm = np.array([gy[r_, c_], gx[r_, c_]]); nrm /= np.linalg.norm(nrm)
        zone = (np.hypot(np.arange(S.shape[0])[:, None] - c[0], np.arange(S.shape[1])[None, :] - c[1]) * MM_PER_PX) < 1.3
        heads[side] = (nrm, zone, c)
    cord_area = float(cord.sum())
    grays, fracs = [], []
    for lam in LAMS:
        lam_cap = max(lam, CAP_LAM_MIN)
        lam_f = np.maximum(lam + (1.0 - lam) * keep_comm, lam + (lam_cap - lam) * in_cap)
        if lam <= 1.0:
            g = gray & (dsk <= lam_f * R_at)
        else:                                                       # fuller than drawn (lumbar enlargement)
            g = (dsk <= lam_f * R_at) & cord & (ndi.distance_transform_edt(~gray) <= (lam - 1.0) * R_at.max())
        # slimming pulls each horn's tip off the pia: carry the horn out along the surface normal at its own
        # width (its section 0.3-0.5 mm deep), to the pia and 0.12 mm past it (cut back by the cord in 3D)
        for side, (nrm, zone, c0) in heads.items():
            band = g & zone & (signed >= 0.30) & (signed <= 0.50)
            col = np.zeros_like(band)
            for t in np.arange(0.0, 0.75, MM_PER_PX * 0.7):
                col |= ndi.shift(band, (nrm[0] * t / MM_PER_PX, nrm[1] * t / MM_PER_PX), order=0)
            g |= col & (signed >= -0.12)
            # the head meets the pia over at least CAP_CHORD_MM, tapering into the neck 0.45 mm down
            tang = np.array([-nrm[1], nrm[0]])
            Yr = np.arange(S.shape[0])[:, None] - c0[0]; Xc = np.arange(S.shape[1])[None, :] - c0[1]
            d_n = -(Yr * nrm[0] + Xc * nrm[1]) * MM_PER_PX            # inward depth from the cap's middle
            d_t = (Yr * tang[0] + Xc * tang[1]) * MM_PER_PX
            by, bx = np.nonzero(band)
            bt = ((by - c0[0]) * tang[0] + (bx - c0[1]) * tang[1]) * MM_PER_PX
            band_w = float(np.ptp(bt)) if len(bt) > 1 else CAP_CHORD_MM
            tt_ = np.clip((d_n - 0.05) / 0.65, 0, 1)                # a gradual widening over 0.7 mm, no shoulder
            w = CAP_CHORD_MM - (CAP_CHORD_MM - min(band_w, CAP_CHORD_MM)) * tt_ ** 2 * (3 - 2 * tt_)
            g |= (d_n >= -0.12) & (d_n <= 0.70) & (np.abs(d_t) <= w / 2) & zone
        # close the notch where the carried-out head meets the slimmed neck (disc of 0.1 mm)
        r_c = 0.10 / MM_PER_PX
        g = ndi.distance_transform_edt(ndi.distance_transform_edt(~g) <= r_c) > r_c        # dilate, then erode
        g = (ndi.gaussian_filter(g.astype(float), 0.04 / MM_PER_PX) > 0.5)
        lab_g, ng = ndi.label(g)
        if ng > 1:
            g = lab_g == (1 + int(np.argmax(ndi.sum(g, lab_g, range(1, ng + 1)))))
        fracs.append(float((g & cord).sum() / cord_area))
        grays.append(canonical(contour(g, 1.0), 512).round(5).tolist())
    out = dict(source="Cramer & Darby 2014, Fig. 9-4 (segment T6, line drawing); left half traced, mirrored",
               normalized="cord bounding box -> u, v in [-1, 1]; v = +dorsal; u = +left",
               aspect_w_over_d=float(hx / hy), cord=cord_c.round(5).tolist(), fissure_top=fissure_top,
               lam=LAMS, gray=grays, gray_fraction=fracs, cap=caps,
               note="gray[k] runs ~0.12 mm (nominal) past the pia at each dorsal horn cap; cut it with the cord in 3D")
    json.dump(out, open(a.out, "w"))
    print("wrote %s: aspect %.3f, fissure top %.3f, gray fraction %.3f (lam %.2f) .. %.3f (lam %.2f), caps %s" % (
        a.out, hx / hy, fissure_top, fracs[0], LAMS[0], fracs[-1], LAMS[-1], caps))


if __name__ == "__main__":
    main()
