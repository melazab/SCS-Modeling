"""Cross-sections of the cord and canal at any level, built from the anatomy spec.

Each source supplies what it measures best (anatomy_spec.toml):
  - cord size per vertebral level: PAM50 (living adults, MRI)
  - cord outline and gray-matter shape: histology (Cramer & Darby Fig. 9-6,
    T5 / T10 / L2 segments), blended by the segment at that level
  - the segment at each level: PAM50 spinal levels
  - dural sac: PAM50's outline, stretched so the CSF behind and in front of the
    cord match the spec
  - dura thickness and epidural corridors: RADO
Features MRI cannot resolve are enforced as rules: the ventral median fissure
(depth from histology, width from the spec), a cap of white matter (Lissauer's
tract) over each dorsal horn tip, whose horn is extended to it, and a minimum
of white matter around the fissure.

Coordinates: u = +left, v = +dorsal, in mm, about the cord's bounding-box
centre. Contours are closed polylines, counter-clockwise in (u, v), starting at
the most dorsal point on u = 0.
"""
import json
import os
import tomllib

import numpy as np
from scipy import ndimage as ndi
from skimage import measure
from skimage.draw import polygon as draw_polygon

HERE = os.path.dirname(os.path.abspath(__file__))
SEG_ORDER = ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9",
             "T10", "T11", "T12", "L1", "L2", "L3", "L4", "L5", "S1"]
VERT_ORDER = ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9", "T10",
              "T11", "T12", "L1"]


def load_spec(path=None):
    with open(path or os.path.join(HERE, "anatomy_spec.toml"), "rb") as f:
        return tomllib.load(f)


def load_json(name):
    return json.load(open(os.path.join(HERE, "data", name)))


# ---------------------------------------------------------------- grids, SDFs, contours
class Grid:
    def __init__(self, half_u, half_v, h):
        self.h = h
        self.u = np.arange(-half_u, half_u + 0.5 * h, h)
        self.v = np.arange(-half_v, half_v + 0.5 * h, h)
        self.U, self.V = np.meshgrid(self.u, self.v)          # rows = v, cols = u

    def raster(self, poly):
        """Polygon (u, v) -> boolean mask."""
        r = (poly[:, 1] - self.v[0]) / self.h
        c = (poly[:, 0] - self.u[0]) / self.h
        M = np.zeros(self.U.shape, bool)
        rr, cc = draw_polygon(r, c, M.shape)
        M[rr, cc] = True
        return M

    def sdf(self, mask):
        return (ndi.distance_transform_edt(~mask) - ndi.distance_transform_edt(mask)) * self.h

    def contour(self, d, n=None, level=0.0):
        cs = measure.find_contours(d, level)
        C = max(cs, key=len)
        P = np.c_[self.u[0] + C[:, 1] * self.h, self.v[0] + C[:, 0] * self.h]
        return canonical(P, n)


def canonical(P, n=None):
    """Closed contour: counter-clockwise, starting at the most dorsal crossing of
    u = 0, resampled to n points evenly by arc length (n None: keep the points)."""
    P = np.asarray(P, float)
    if np.allclose(P[0], P[-1]):
        P = P[:-1]
    area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
    if area < 0:
        P = P[::-1]
    # crossings of u = 0
    Q = np.vstack([P, P[:1]])
    best, k_best, t_best = -np.inf, 0, 0.0
    for k in range(len(P)):
        a, b = Q[k], Q[k + 1]
        if (a[0] <= 0 < b[0]) or (b[0] <= 0 < a[0]):
            t = -a[0] / (b[0] - a[0])
            v = a[1] + t * (b[1] - a[1])
            if v > best:
                best, k_best, t_best = v, k, t
    if best == -np.inf:                                # does not cross u = 0: start at the most dorsal point
        P = np.roll(P, -int(np.argmax(P[:, 1])), axis=0)
    else:
        start = Q[k_best] + t_best * (Q[k_best + 1] - Q[k_best])
        P = np.vstack([start, Q[k_best + 1:-1], Q[:k_best + 1]])
        if np.linalg.norm(P[0] - P[-1]) < 1e-9:
            P = P[:-1]
    if n is None:
        return P
    Q = np.vstack([P, P[:1]])
    seg = np.linalg.norm(np.diff(Q, axis=0), axis=1)
    s = np.r_[0, np.cumsum(seg)]
    t = np.linspace(0, s[-1], n, endpoint=False)
    return np.c_[np.interp(t, s, Q[:, 0]), np.interp(t, s, Q[:, 1])]


def capsule_sdf(U, V, a, b, ra, rb):
    """Signed distance to a tapered capsule from a (radius ra) to b (radius rb)."""
    pa = np.stack([U - a[0], V - a[1]], -1)
    ba = np.asarray(b, float) - np.asarray(a, float)
    L2 = ba @ ba
    t = np.clip((pa @ ba) / L2, 0, 1)
    d = np.linalg.norm(pa - t[..., None] * ba, axis=-1)
    return d - (ra + t * (rb - ra))


# ---------------------------------------------------------------- level rulers
class Rulers:
    """Vertebral position <-> spinal segment, and PAM50 per-level targets, as
    functions of a continuous vertebral position x that grows caudally:
    x = i + (1 - f) for vertebra VERT_ORDER[i], where f is the fraction of the
    way from its lower (f = 0) to its upper (f = 1) boundary. So x = i at the
    top of vertebra i, i + 1 at its bottom (= the top of vertebra i + 1)."""

    def __init__(self, profile, spec):
        self.p = profile
        seg_x, seg_i = [], []
        for name, rec in profile["spinal_segments"].items():
            w = rec.get("centre_in_vertebra")
            if w and name in SEG_ORDER:
                seg_x.append(VERT_ORDER.index(w["vertebra"]) + 1.0 - w["fraction"])
                seg_i.append(SEG_ORDER.index(name))
        o = np.argsort(seg_x)
        self.seg_x, self.seg_i = np.array(seg_x)[o], np.array(seg_i)[o]
        lv = []
        for name, rec in profile["vertebral_levels"].items():
            c = rec["contours_uv_mm"]
            cord, sac = np.array(c["cord"]), np.array(c["sac"])
            mid_c = cord[np.abs(cord[:, 0]) < 0.6]
            mid_s = sac[np.abs(sac[:, 0]) < 0.6]
            lv.append(dict(x=VERT_ORDER.index(name) + 0.5, gm_frac=rec["median"]["gm_frac"],
                           cord_w=np.ptp(cord[:, 0]), cord_d=np.ptp(cord[:, 1]), cord_area=rec["median"]["cord_area"],
                           sac_w=np.ptp(sac[:, 0]),
                           dcsf=mid_s[:, 1].max() - mid_c[:, 1].max(), vcsf=mid_c[:, 1].min() - mid_s[:, 1].min(),
                           sac=sac, cord=cord))
        self.levels = sorted(lv, key=lambda r: r["x"])
        self.spec = spec

    def segment(self, x):
        return float(np.interp(x, self.seg_x, self.seg_i))

    def pam50(self, x, key):
        xs = [r["x"] for r in self.levels]
        return float(np.interp(x, xs, [r[key] for r in self.levels]))

    def cord_size(self, x):
        """Cord (width_mm, depth_mm) at vertebral position x from anatomy_spec.toml
        [cord.size] (per-level table when width_mm/depth_mm are declared, else PAM50)."""
        cs = self.spec["cord"]["size"]
        if "width_mm" in cs and "depth_mm" in cs:
            lvls = sorted([k for k in cs["width_mm"] if k in VERT_ORDER], key=VERT_ORDER.index)
            xs = [VERT_ORDER.index(k) + 0.5 for k in lvls]
            w = float(np.interp(x, xs, [float(cs["width_mm"][k]) for k in lvls]))
            d = float(np.interp(x, xs, [float(cs["depth_mm"][k]) for k in lvls]))
            return w, d
        return self.pam50(x, "cord_w"), self.pam50(x, "cord_d")

    def pam50_sac_shape(self, x):
        """PAM50 mean sac contour of the nearest level, normalized to its bounding box."""
        r = min(self.levels, key=lambda r: abs(r["x"] - x))
        S = canonical(r["sac"], 256)
        lo, hi = S.min(0), S.max(0)
        return (S - 0.5 * (lo + hi)) / (0.5 * (hi - lo))

    def dorsal_csf(self, x):
        pts = self.spec["canal"]["dorsal_csf"]["points"]          # [[vertebra boundary name, fraction, mm], ...]
        xs = [VERT_ORDER.index(p[0]) + 1.0 - p[1] for p in pts]       # fraction 0 = the vertebra's lower disc
        ys = [p[2] for p in pts]
        if len(xs) == 1:
            return ys[0]
        # linear, extrapolated with the end slopes
        if x <= xs[0]:
            return ys[0] + (x - xs[0]) * (ys[1] - ys[0]) / (xs[1] - xs[0])
        if x >= xs[-1]:
            return ys[-1] + (x - xs[-1]) * (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
        return float(np.interp(x, xs, ys))


# ---------------------------------------------------------------- histology shape family
class Histology:
    def __init__(self, data, use=None):
        self.seg = data["segments"]
        self.names = sorted([n for n in self.seg if use is None or n in use], key=SEG_ORDER.index)
        self.idx = np.array([SEG_ORDER.index(n) for n in self.names], float)

    def weights(self, seg_index):
        """Piecewise-linear weights over the measured segments (clamped)."""
        w = np.zeros(len(self.names))
        if seg_index <= self.idx[0]:
            w[0] = 1
        elif seg_index >= self.idx[-1]:
            w[-1] = 1
        else:
            k = int(np.searchsorted(self.idx, seg_index)) - 1
            t = (seg_index - self.idx[k]) / (self.idx[k + 1] - self.idx[k])
            w[k], w[k + 1] = 1 - t, t
        return w

    def blended(self, grid, W, D, seg_index):
        """Signed distances (mm) of the cord and the gray matter, each histology
        shape scaled to W x D, blended by segment."""
        w = self.weights(seg_index)
        dc = np.zeros(grid.U.shape)
        dg = np.zeros(grid.U.shape)
        fis = 0.0
        for wk, name in zip(w, self.names):
            if wk == 0:
                continue
            s = self.seg[name]
            c = np.array(s["contours_normalized"]["cord"]) * [W / 2, D / 2]
            g = np.array(s["contours_normalized"]["gray"]) * [W / 2, D / 2]
            dc += wk * grid.sdf(grid.raster(c))
            dg += wk * grid.sdf(grid.raster(g))
            fis += wk * s["fissure_depth_fraction"]
        return dc, dg, fis, dict(zip(self.names, w.round(3).tolist()))


# ---------------------------------------------------------------- the section
def cord_section(spec, hist, W, D, seg_index, h=0.02, n_cord=320, n_gray=448):
    cs = spec["cord"]
    cap = cs["lissauer_cap_mm"]["value"]
    min_white = cs["gray_matter"]["min_white_mm"]["value"]
    poke = cs["dorsal_horn"]["surface_overlap_mm"]["value"] if cap <= 0 else -cap
    fw = cs["ventral_fissure"]["width_mm"]["value"]
    white_fis = cs["ventral_fissure"]["white_matter_around_mm"]["value"]
    tip_r = cs["dorsal_horn"]["tip_radius_mm"]["value"]
    grid = Grid(W / 2 + 0.8, D / 2 + 0.8, h)
    dc, dg, fis_frac, wts = hist.blended(grid, W, D, seg_index)
    U, V = grid.U, grid.V
    # ventral median fissure: a slot of the spec's width up to the blended depth
    v_bot = V[dc < 0].min() if (dc < 0).any() else -D / 2
    depth = fis_frac * D
    slot = capsule_sdf(U, V, (0.0, v_bot - 1.0), (0.0, v_bot + depth - fw / 2), fw / 2, fw / 2)
    # the outer surface without any fissure: horn tips and rootlet lines are measured from it
    filled = (dc < 0) | ((np.abs(U) < 0.4) & (V >= v_bot) & (V <= v_bot + depth + 0.3))
    dc0 = grid.sdf(ndi.binary_fill_holes(filled))
    dc = np.maximum(dc, -slot)                         # carve the slot out of the cord
    # dorsal horns: extend each horn tip to the surface, leaving Lissauer's cap
    inside = -dc0                                      # depth below the outer surface (mm), > 0 in the cord
    dg = np.maximum(dg, dc + min_white)                # the blended H keeps min_white under the surface ...
    tips = []
    for sgn in (1, -1):
        m = (dg < 0) & (V > 0) & (U * sgn > 0.15 * W / 2)
        if not m.any():
            continue
        k = np.argmin(np.where(m, inside, np.inf))
        p = np.array([U.flat[k], V.flat[k]])
        # nearest surface point to the tip, and the cap point below it
        gy, gx = np.gradient(dc0, h)
        n = np.array([gx.flat[k], gy.flat[k]])
        n /= np.linalg.norm(n) + 1e-12
        q = p + n * (inside.flat[k] + poke)            # ... except each dorsal horn, run to the pia (poke past it) or to a cap
        dg = np.minimum(dg, capsule_sdf(U, V, p, q, tip_r * 1.4, tip_r))
        surf = p + n * inside.flat[k]
        tips.append(dict(side="left" if sgn > 0 else "right", tip=q.round(3).tolist(), entry=surf.round(3).tolist(),
                         extended_mm=round(float(inside.flat[k] + poke), 3)))
    # gray stays `white_fis` clear of the fissure
    dg = np.maximum(dg, white_fis - slot)
    cord = grid.contour(dc, n_cord)
    # keep the largest gray component only
    G = dg < 0
    lab, nl = ndi.label(G)
    if nl > 1:
        sizes = ndi.sum(G, lab, range(1, nl + 1))
        G = lab == (int(np.argmax(sizes)) + 1)
        dg = np.maximum(dg, grid.sdf(G))
    gray = grid.contour(dg, n_gray)
    area_c = 0.5 * abs(np.sum(cord[:, 0] * np.roll(cord[:, 1], -1) - np.roll(cord[:, 0], -1) * cord[:, 1]))
    area_g = 0.5 * abs(np.sum(gray[:, 0] * np.roll(gray[:, 1], -1) - np.roll(gray[:, 0], -1) * gray[:, 1]))
    # ventral rootlet line: the surface point nearest each ventral horn's ventrolateral corner
    vents = []
    for sgn in (1, -1):
        m = (dg < 0) & (V < 0) & (U * sgn > 0.1 * W / 2)
        if m.any():
            # the horn's most ventrolateral gray (45 deg below the lateral axis), then out along the normal
            k = np.argmax(np.where(m, sgn * U - V, -np.inf))
            gy, gx = np.gradient(dc0, h)
            n = np.array([gx.flat[k], gy.flat[k]]); n /= np.linalg.norm(n) + 1e-12
            vents.append(dict(side="left" if sgn > 0 else "right",
                              exit=(np.array([U.flat[k], V.flat[k]]) + n * inside.flat[k]).round(3).tolist()))
    return dict(cord=cord, gray=gray, width_mm=float(np.ptp(cord[:, 0])), depth_mm=float(np.ptp(cord[:, 1])),
                area_mm2=area_c, gray_fraction=area_g / area_c, fissure_depth_mm=depth, fissure_width_mm=fw,
                lissauer_cap_mm=cap, dorsal_entry=tips, ventral_exit=vents, histology_weights=wts, segment_index=seg_index)


class CordTemplate:
    """Cord and gray matter traced from Cramer & Darby Fig. 9-4, T6 (textbook_shapes.py): a normalized outline and
    a family of gray contours by width factor, each with its gray fraction."""

    def __init__(self, d):
        self.cord = np.array(d["cord"])
        self.lam = np.array(d["lam"])
        self.frac = np.array(d["gray_fraction"])
        self.gray = np.array(d["gray"])                       # (n_lam, n_pts, 2), corresponding points
        self.fissure_top = d["fissure_top"]
        self.cap = {k: np.array(v) for k, v in d["cap"].items()}
        self.source = d["source"]

    def gray_for(self, frac):
        """Gray contour (normalized) whose gray fraction is `frac`, between the two nearest widths."""
        lam = float(np.interp(frac, self.frac, self.lam))
        k = int(np.clip(np.searchsorted(self.lam, lam), 1, len(self.lam) - 1))
        w = (lam - self.lam[k - 1]) / (self.lam[k] - self.lam[k - 1])
        return lam, (1 - w) * self.gray[k - 1] + w * self.gray[k]


def cord_section_textbook(spec, tpl, W, D, gm_frac, seg_index, h=0.02, n_cord=320, n_gray=448):
    """The cord at width W, depth D (PAM50) with Fig. 9-4's shape: outline and gray scaled to the size, the gray
    slimmed or filled to the level's gray fraction, the ventral fissure cut at the spec's width to the drawn depth.
    Each dorsal horn reaches the pia at its drawn cap (the DREZ); the gray runs past the pia there and is cut by
    the cord in 3D. Elsewhere the gray keeps min_white of white under the pia, blended in around the caps."""
    cs = spec["cord"]
    fw = cs["ventral_fissure"]["width_mm"]["value"]
    white_fis = cs["ventral_fissure"]["white_matter_around_mm"]["value"]
    min_white = cs["gray_matter"]["min_white_mm"]["value"]
    sc = np.array([W / 2, D / 2])
    C = tpl.cord * sc
    lam, Gn = tpl.gray_for(gm_frac)
    G = Gn * sc
    grid = Grid(W / 2 + 0.8, D / 2 + 0.8, h)
    U, V = grid.U, grid.V
    dc0 = grid.sdf(grid.raster(C))                       # the outline without the fissure
    near = (np.abs(C[:, 0]) < 0.6) & (C[:, 1] < 0)
    v_bot = C[near, 1].min()
    f_top = tpl.fissure_top * D / 2
    slot = capsule_sdf(U, V, (0.0, v_bot - 1.0), (0.0, f_top - fw / 2), fw / 2, fw / 2)
    dc = np.maximum(dc0, -slot)
    dg = grid.sdf(grid.raster(G))
    caps = {k: v * sc for k, v in tpl.cap.items()}
    dcap = np.min([np.hypot(U - c[0], V - c[1]) for c in caps.values()], axis=0)
    t = np.clip((dcap - 0.55) / (1.1 - 0.55), 0.0, 1.0)
    req = min_white * t * t * (3 - 2 * t)                 # 0 at the caps, min_white from 1.1 mm away
    dg = np.where(dcap < 0.55, dg, np.maximum(dg, dc0 + req))   # at the caps the gray runs past the pia (cut in 3D)
    dg = np.maximum(dg, white_fis - slot)
    from scipy.ndimage import gaussian_filter1d
    # contours from a 0.02 mm grid step by a pixel: smooth them along their length (~0.06 mm), no other change
    cord = canonical(gaussian_filter1d(grid.contour(dc, 4 * n_cord), 4.0, axis=0, mode="wrap"), n_cord)
    Gm = dg < 0
    lab, nl = ndi.label(Gm)
    if nl > 1:
        Gm = lab == (int(np.argmax(ndi.sum(Gm, lab, range(1, nl + 1)))) + 1)
        dg = np.maximum(dg, grid.sdf(Gm))
    gray = canonical(gaussian_filter1d(grid.contour(dg, 4 * n_gray), 4.0, axis=0, mode="wrap"), n_gray)
    area = lambda P: 0.5 * abs(np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]))  # noqa: E731
    in_cord = (dg < 0) & (dc < 0)
    # the DREZ: where each cap meets the pia (nearest outline point), and 0.3 mm in along the normal
    gy, gx = np.gradient(dc0, h)
    tips = []
    for side, c in sorted(caps.items()):
        k = int(np.argmin(np.hypot(C[:, 0] - c[0], C[:, 1] - c[1])))
        e = C[k]
        i, j = int(round((e[1] - grid.v[0]) / h)), int(round((e[0] - grid.u[0]) / h))
        n = np.array([gx[i, j], gy[i, j]]); n /= np.linalg.norm(n) + 1e-12
        tips.append(dict(side=side, tip=(e - 0.3 * n).round(3).tolist(), entry=e.round(3).tolist(), extended_mm=0.0))
    vents = []
    for sgn in (1, -1):
        m = (dg < 0) & (V < 0) & (U * sgn > 0.1 * W / 2)
        if m.any():
            k = np.argmax(np.where(m, sgn * U - V, -np.inf))
            n = np.array([gx.flat[k], gy.flat[k]]); n /= np.linalg.norm(n) + 1e-12
            vents.append(dict(side="left" if sgn > 0 else "right",
                              exit=(np.array([U.flat[k], V.flat[k]]) + n * -dc0.flat[k]).round(3).tolist()))
    return dict(cord=cord, gray=gray, width_mm=float(np.ptp(cord[:, 0])), depth_mm=float(np.ptp(cord[:, 1])),
                area_mm2=area(cord), gray_fraction=float(in_cord.sum() * h * h / area(cord)), gray_target=gm_frac,
                width_factor=lam, fissure_depth_mm=float(f_top - v_bot), fissure_width_mm=fw, lissauer_cap_mm=0.0,
                dorsal_entry=tips, ventral_exit=vents, histology_weights=None, segment_index=seg_index,
                shape_source=tpl.source)


def offset_contour(P, d, h=0.05, n=None):
    """Outward offset of a closed contour by d (mm; d may be a function of the
    outward direction angle, as an array over the grid evaluated per cell)."""
    lo, hi = P.min(0), P.max(0)
    pad = (np.max(d) if np.ndim(d) else d) + 1.0
    grid = Grid(max(abs(lo[0]), abs(hi[0])) + pad, max(abs(lo[1]), abs(hi[1])) + pad, h)
    s = grid.sdf(grid.raster(P))
    return grid.contour(s - d, n)


def canal_section(spec, rulers, x, cord, n=288, ventral_wall=None, bone_polar=None):
    """Dural sac (CSF outer = dura inner), dura outer and epidural outer at
    vertebral position x, around the cord section `cord` (from cord_section)."""
    cn = spec["canal"]
    C = cord["cord"]
    top, bot = C[:, 1].max(), C[:, 1].min()
    dcsf = rulers.dorsal_csf(x)
    vcsf = rulers.pam50(x, "vcsf") if cn["ventral_csf"]["source"] == "pam50" else cn["ventral_csf"]["value"]
    vmin = cn["ventral_csf"]["min_mm"]["value"]
    vcsf = max(vcsf, vmin)
    t_dura = cn["dura_thickness_mm"]["value"]
    e_d, e_v = cn["epidural"]["dorsal_mm"]["value"], cn["epidural"]["ventral_mm"]["value"]
    e_v_full = e_v
    bone_gives_way = bool(cn["epidural"].get("ventral_bone_gives_way", {}).get("value"))
    if ventral_wall is not None:
        # in front of the cord the bone sets the room: the ventral CSF gives way first (down to its
        # minimum), then the ventral epidural; the canal then never cuts the backs of bodies and discs
        room = bot - ventral_wall
        vcsf = min(vcsf, max(vmin, room - t_dura - e_v))
        e_v = max(room - t_dura - vcsf, 0.3)
    sac_w = rulers.pam50(x, "sac_w")
    shape = rulers.pam50_sac_shape(x)                    # normalized to [-1, 1] in u and v
    v_hi, v_lo = top + dcsf, bot - vcsf
    S = np.c_[shape[:, 0] * sac_w / 2,
              np.where(shape[:, 1] >= 0, 0.5 * (v_hi + v_lo) + shape[:, 1] * 0.5 * (v_hi - v_lo),
                       0.5 * (v_hi + v_lo) + shape[:, 1] * 0.5 * (v_hi - v_lo))]
    if bone_polar is not None and not bone_gives_way:
        # fit the front half of the sac to the bodies and discs: wherever its dura would reach the bone,
        # pull it in, leaving the ventral epidural corridor on the midline and 0.3 mm at the sides, and at
        # least `csf_floor` of CSF around the cord (the backs of bodies and discs are concave, so a midline
        # fit alone let the dura clip their corners). When ventral_bone_gives_way is enabled, keep the
        # smooth anatomical sac profile without angular-sector denting and let the bony canal yield.
        th_b, R_b = bone_polar
        th = np.arctan2(S[:, 1], S[:, 0])
        r = np.hypot(S[:, 0], S[:, 1])
        Rb = np.interp(th, th_b, R_b, period=2 * np.pi)
        sector = (th < -np.radians(15)) & (th > -np.radians(165)) & np.isfinite(Rb)
        e_min = 0.3 + (e_v - 0.3) * np.cos(th + np.pi / 2) ** 2
        r_cord = np.array([float(np.interp(t_, np.arctan2(C[:, 1], C[:, 0]), np.hypot(C[:, 0], C[:, 1]), period=2 * np.pi)) for t_ in th])
        csf_floor = vmin if bone_gives_way else 0.4
        r_lim = np.maximum(Rb - t_dura - e_min, r_cord + csf_floor)
        deficit = np.where(sector, np.maximum(r - r_lim, 0.0), 0.0)
        from scipy.ndimage import gaussian_filter1d, maximum_filter1d
        deficit = gaussian_filter1d(maximum_filter1d(deficit, 9, mode="wrap"), 3.0, mode="wrap")
        S = S * ((r - deficit) / np.maximum(r, 1e-9))[:, None]
    sac = canonical(S, n)
    dura_out = offset_contour(sac, t_dura, n=n)
    # epidural: RADO's corridors behind and in front of the dura, blended around the sides
    lo, hi = dura_out.min(0), dura_out.max(0)
    grid = Grid(max(abs(lo[0]), abs(hi[0])) + max(e_d, e_v) + 1.5, max(abs(lo[1]), abs(hi[1])) + max(e_d, e_v) + 1.5, 0.05)
    s = grid.sdf(grid.raster(dura_out))
    ang = np.arctan2(grid.V - 0.5 * (lo[1] + hi[1]), grid.U)
    # The sac and dura above keep the room-limited ventral value. With ventral_bone_gives_way the epidural keeps
    # its full ventral thickness in front of the dura, and the bodies and discs give way: the partition carves them
    # (epidural outranks disc and vertebra), widening the vertebral canal ventrally. CSF and dura are unchanged.
    if cn["epidural"].get("ventral_bone_gives_way", {}).get("value"):
        e_v = e_v_full
    thick = e_v + (e_d - e_v) * 0.5 * (1 + np.sin(ang))
    epi_out = grid.contour(s - thick, n)
    return dict(sac=sac, dura_outer=dura_out, epidural_outer=epi_out, dorsal_csf_mm=dcsf, ventral_csf_mm=vcsf,
                sac_width_mm=sac_w, sac_depth_mm=v_hi - v_lo, dura_mm=t_dura, epidural_dorsal_mm=e_d, epidural_ventral_mm=e_v)


def histology(spec):
    return Histology(load_json("histology_shapes.json"), use=spec["cord"]["shape"].get("use"))


def rulers(spec):
    return Rulers(load_json("pam50_profile.json"), spec)


def textbook(spec):
    return CordTemplate(load_json(spec["cord"]["shape"]["template"]))


def section(spec, rulers, hist, x, ventral_wall=None, bone_polar=None, tpl=None):
    """Everything at vertebral position x. With cord.shape.source = "textbook" (and tpl, a CordTemplate) the cord
    is Fig. 9-4's shape at the spec's cord_size (Frostell 2016 or PAM50) and PAM50's gray fraction."""
    W, D = rulers.cord_size(x)
    seg = rulers.segment(x)
    if spec["cord"]["shape"].get("source") == "textbook":
        c = cord_section_textbook(spec, tpl or textbook(spec), W, D, rulers.pam50(x, "gm_frac"), seg)
    else:
        c = cord_section(spec, hist, W, D, seg)
    k = canal_section(spec, rulers, x, c, ventral_wall=ventral_wall, bone_polar=bone_polar)
    return c, k
