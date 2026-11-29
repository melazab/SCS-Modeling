"""PAM50 in-vivo cord and dural-sac profile per vertebral level, plus where each
spinal segment sits relative to the vertebrae (the two level rulers).

Needs nibabel, which src/extend/.venv does not have; run it with any Python that
does (the SCT or cad-dev venv), once. Its output JSON is what the build reads:

    /path/to/python-with-nibabel src/extend/pam50_profile.py \
        --pam50 ~/Repos/sct_7.3/data/PAM50/template --out src/extend/data/pam50_profile.json

PAM50 (De Leener et al. 2018, NeuroImage 165:170) is the average of 50 healthy
adults' MRI, straightened along the cord, 0.5 mm isotropic, LAS. Labels used:
PAM50_cord, PAM50_csf (subarachnoid space), PAM50_gm (probability, > 0.5),
PAM50_levels (cord labelled by vertebral level: 1 = C1 ... 8 = T1 ... 19 = T12,
20 = L1) and PAM50_spinal_levels (cord labelled by spinal segment: 1 = C1 ...
9 = T1 ... 20 = T12, 21 = L1 ...; from Frostell et al. 2016 / Cadotte et al.
2015). The dural sac is cord + CSF.

Per slice: cord and sac width (left-right), depth (anterior-posterior), area,
and the CSF thickness on the midline behind (dorsal) and in front of (ventral)
the cord. Per vertebral level: medians of those, and the mean signed distance
of the cord and of the sac over the level's slices, contoured (u = +left, v =
+dorsal, about the cord's own bounding-box centre).
"""
import argparse
import json
import os

import numpy as np
import nibabel as nib
from scipy import ndimage as ndi
from skimage import measure

VERT = {i: n for i, n in enumerate(["C1", "C2", "C3", "C4", "C5", "C6", "C7", "T1", "T2", "T3", "T4", "T5", "T6", "T7",
                                     "T8", "T9", "T10", "T11", "T12", "L1"], start=1)}
SEG = {i: n for i, n in enumerate(["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "T1", "T2", "T3", "T4", "T5", "T6",
                                    "T7", "T8", "T9", "T10", "T11", "T12", "L1", "L2", "L3", "L4", "L5", "S1", "S2",
                                    "S3", "S4", "S5"], start=1)}
KEEP_VERT = ["T4", "T5", "T6", "T7", "T8", "T9", "T10", "T11", "T12", "L1"]


def sdf(mask, h):
    """Signed distance in mm, negative inside."""
    return (ndi.distance_transform_edt(~mask) - ndi.distance_transform_edt(mask)) * h


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pam50", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    load = lambda f: nib.load(os.path.join(a.pam50, f))  # noqa: E731
    im = load("PAM50_cord.nii.gz")
    assert nib.aff2axcodes(im.affine) == ("L", "A", "S"), nib.aff2axcodes(im.affine)
    h = float(abs(im.affine[0, 0]))
    cord = np.asanyarray(im.dataobj) > 0
    csf = np.asanyarray(load("PAM50_csf.nii.gz").dataobj) > 0
    gm = np.asanyarray(load("PAM50_gm.nii.gz").dataobj) > 0.5
    vl = np.asanyarray(load("PAM50_levels.nii.gz").dataobj)
    sl = np.asanyarray(load("PAM50_spinal_levels.nii.gz").dataobj)
    sac = cord | csf
    nz = cord.shape[2]
    z_mm = (im.affine @ np.c_[np.zeros((nz, 3)), np.ones(nz)].T)[2] if False else im.affine[2, 2] * np.arange(nz) + im.affine[2, 3]
    # x index increases to the left (L), y index increases anteriorly (A): u = +left, v = +dorsal = -y
    slices = []
    for k in range(nz):
        c = cord[:, :, k]
        if c.sum() < 20:
            continue
        lab = vl[:, :, k][c]
        lab = lab[lab > 0]
        slab = sl[:, :, k][c]
        slab = slab[slab > 0]
        xs, ys = np.nonzero(c)
        x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
        xc, yc = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        s_ = sac[:, :, k]
        sx, sy = np.nonzero(s_)
        col = s_[int(round(xc)), :]
        ccol = c[int(round(xc)), :]
        cy = np.nonzero(ccol)[0]
        sy_mid = np.nonzero(col)[0]
        rec = dict(k=k, z_mm=round(float(z_mm[k]), 2),
                   vert=VERT.get(int(np.bincount(lab).argmax())) if lab.size else None,
                   seg=SEG.get(int(np.bincount(slab).argmax())) if slab.size else None,
                   cord_w=round((x1 - x0 + 1) * h, 2), cord_d=round((y1 - y0 + 1) * h, 2), cord_area=round(c.sum() * h * h, 2),
                   gm_frac=round(float((gm[:, :, k] & c).sum() / c.sum()), 3),
                   sac_w=round((sx.max() - sx.min() + 1) * h, 2), sac_d=round((sy.max() - sy.min() + 1) * h, 2),
                   sac_area=round(s_.sum() * h * h, 2))
        if cy.size and sy_mid.size:
            rec["dcsf_mid"] = round((cy.min() - sy_mid.min()) * h, 2)      # posterior = low y index
            rec["vcsf_mid"] = round((sy_mid.max() - cy.max()) * h, 2)
            rec["sac_centre_minus_cord_centre_v_mm"] = round(-(0.5 * (sy.min() + sy.max()) - yc) * h, 2)
        slices.append(rec)
    by_vert = {}
    for name in KEEP_VERT:
        rows = [r for r in slices if r["vert"] == name]
        if not rows:
            continue
        ks = [r["k"] for r in rows]
        med = {key: round(float(np.median([r[key] for r in rows if key in r])), 3)
               for key in ("cord_w", "cord_d", "cord_area", "gm_frac", "sac_w", "sac_d", "sac_area", "dcsf_mid", "vcsf_mid",
                           "sac_centre_minus_cord_centre_v_mm")}
        # mean signed distance over the level, about each slice's cord bbox centre, on a common grid
        G = 60
        acc_c = np.zeros((2 * G + 1, 2 * G + 1)); acc_s = np.zeros_like(acc_c); acc_g = np.zeros_like(acc_c)
        for k in ks:
            c = cord[:, :, k]
            xs, ys = np.nonzero(c)
            xc, yc = int(round(0.5 * (xs.min() + xs.max()))), int(round(0.5 * (ys.min() + ys.max())))
            win = (slice(xc - G, xc + G + 1), slice(yc - G, yc + G + 1))
            acc_c += sdf(c[win], h); acc_s += sdf(sac[:, :, k][win], h); acc_g += sdf((gm[:, :, k] & c)[win], h)
        n = len(ks)
        cont = {}
        for nm, acc in (("cord", acc_c), ("sac", acc_s), ("gm", acc_g)):
            cs = measure.find_contours(acc / n, 0.0)
            if not cs:
                print("  %s: no %s contour (mean distance %.2f..%.2f mm)" % (name, nm, (acc / n).min(), (acc / n).max()))
                continue
            C = max(cs, key=len)
            # array index (i = x, j = y) -> u = +left = +(i - G) * h, v = +dorsal = -(j - G) * h
            cont[nm] = [[round(float((p[0] - G) * h), 3), round(float(-(p[1] - G) * h), 3)] for p in C]
        segs = sorted({r["seg"] for r in rows if r["seg"]}, key=lambda s: list(SEG.values()).index(s))
        by_vert[name] = dict(n_slices=n, z_range_mm=[min(r["z_mm"] for r in rows), max(r["z_mm"] for r in rows)],
                             segments_present=segs, median=med, contours_uv_mm=cont)
    # where each spinal segment lies, in fractional vertebral position (0 at the level's lower end, 1 at its upper end)
    vz = {nm: v["z_range_mm"] for nm, v in by_vert.items()}
    segs = {}
    for s_name in SEG.values():
        zs = [r["z_mm"] for r in slices if r["seg"] == s_name]
        if not zs:
            continue
        zc = 0.5 * (min(zs) + max(zs))
        where = None
        for nm, (lo, hi) in vz.items():
            if lo - 0.25 <= zc <= hi + 0.25:
                where = dict(vertebra=nm, fraction=round((zc - lo) / max(hi - lo, 1e-6), 3))
        segs[s_name] = dict(z_range_mm=[min(zs), max(zs)], z_centre_mm=round(zc, 2), length_mm=round(max(zs) - min(zs) + 0.5, 2),
                            centre_in_vertebra=where)
    out = dict(source="PAM50 template (SCT 7.3): %s" % a.pam50.replace(os.path.expanduser("~"), "~"), voxel_mm=h,
               axes="u = +left, v = +dorsal (posterior), z = +superior; contours about each slice's cord bounding-box centre",
               vertebral_levels=by_vert, spinal_segments=segs,
               slices=[{k: v for k, v in r.items() if k != "k"} for r in slices if r["vert"] in KEEP_VERT])
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    json.dump(out, open(a.out, "w"), indent=1)
    for nm, v in by_vert.items():
        m = v["median"]
        print("%-3s n=%3d  cord %.2f x %.2f (%.1f mm2, gm %.2f)  sac %.2f x %.2f  dCSF %.2f vCSF %.2f  segments %s"
              % (nm, v["n_slices"], m["cord_w"], m["cord_d"], m["cord_area"], m["gm_frac"], m["sac_w"], m["sac_d"],
                 m["dcsf_mid"], m["vcsf_mid"], ",".join(v["segments_present"])))
    for s_name in ["T6", "T7", "T8", "T9", "T10", "T11", "T12", "L1", "L2"]:
        if s_name in segs:
            print("segment %-3s centre in %s" % (s_name, segs[s_name]["centre_in_vertebra"]), "length %.1f mm" % segs[s_name]["length_mm"])


if __name__ == "__main__":
    main()
