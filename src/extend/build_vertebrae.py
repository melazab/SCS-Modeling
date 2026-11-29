"""Thoracic vertebrae T6-T11 with Cramer & Darby posterior arches on RADO's bodies.

    src/extend/.venv/bin/python src/extend/build_vertebrae.py [--levels T8] [--h 0.25] [--out DIR]

RADO's posterior arch is block CAD: a flat-bottomed canal only 9.1-9.4 mm deep (its own
laminae sit inside its own dura, CSF and epidural fat), laminae shaped as a trough, block
superior articular processes, rod transverse processes, a straight spinous bar. Each arch
is rebuilt here from the textbook (Cramer & Darby 2014, ch. 6, Fig. 6-1) and the
literature, on RADO's vertebral body (kept: the discs, aorta and sympathetic chain fit it).

Cramer & Darby, ch. 6 (quoted):
  canal      "more rounded in shape than in any other region"; the smallest (Fig. 2-16)
  pedicles   "long and stout"; widening from T5 to T12
  laminae    "short from medial to lateral, broad from superior to inferior, and thick from
             anterior to posterior"; "no space exists between the laminae of adjacent
             vertebrae" -> shingled, each lamina's lower edge behind the next one's top
  transverse "project obliquely posteriorly", "behind the pedicles, intervertebral foramina
  processes  and articular processes"; shorter from T1 to T12
  articular  superior facets face "posteriorly, slightly superiorly, and laterally", in a
  processes  plane "60 to 75 degrees to the horizontal plane (25 to 40 degrees to the
             coronal plane)"; the inferior facets match, facing the opposite way
  spinous    T5-T8 "project dramatically inferiorly"; the last four more posteriorly

Numbers (sources in the tables below): canal depth from CT (Kang et al. 2012); spinous
process angle (Singh et al. 2011, Table 4) and size (Leng et al. 2021, Table 2); transverse
process length and base width (Singh et al. 2011, Table 4). Canal width keeps RADO's 16 mm,
widening to 17 mm at T11. Pedicle sizes are typical thoracic values (Singh 2011 Table 1 could
not be read): marked PROVISIONAL.

Placement rules: the canal's ventral wall is the body's back (unchanged); each pedicle sits
on the upper part of its body and stops 0.8 mm short of RADO's dorsal root ganglia above
and below it (the intervertebral foramen holds them); each facet joint lies behind the
ganglia (the foramen's back wall), 1 mm joint gap.

Built as signed distance fields in the canal's own coordinates (u lateral, v dorsal, s
along the cord), smooth-unioned (fillets), canal subtracted last, marching cubes at --h,
mapped back to the world through the centreline frame (so neighbouring levels line up).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402

PREFIX = "T8-10 - "
LEVELS = ["T6", "T7", "T8", "T9", "T10", "T11"]
FILE = {"T11": "V1-2", "T10": "V1-3", "T9": "V1-4", "T8": "V1-4__up1", "T7": "V1-4__up2", "T6": "V1-4__up3"}

# canal depth, midsagittal (CT; Kang et al. 2012, Korean J Spine 9:165: T1 16.1, T8 14.6, T12 16.7 mm), linear between
CANAL_DEPTH = {"T6": 15.03, "T7": 14.81, "T8": 14.60, "T9": 15.13, "T10": 15.65, "T11": 16.18}
# canal width: RADO's interpedicular 16 mm; lower thoracic canals widen toward the lumbar ones
CANAL_WIDTH = {"T6": 16.0, "T7": 16.0, "T8": 16.0, "T9": 16.2, "T10": 16.6, "T11": 17.0}
CANAL_N = 2.6                    # superellipse exponent: rounded (Cramer), fuller than an ellipse at the corners
# pedicle transverse width, sagittal height (mm) -- PROVISIONAL typical thoracic values, widening T5->T12 (Cramer)
PEDICLE = {"T6": (5.0, 11.5), "T7": (5.3, 12.0), "T8": (5.6, 12.5), "T9": (6.0, 13.5), "T10": (6.8, 14.5), "T11": (7.5, 15.5)}
LAMINA_T = 6.0                   # lamina thickness (Cramer: "thick from anterior to posterior")
SHINGLE_MM = 3.0                 # each lamina's lower edge runs this far below the next one's upper edge, behind it
# spinous process angle below the endplate plane (Singh et al. 2011, Asian Spine J 5:20, Table 4)
SP_ANGLE = {"T6": 58.91, "T7": 56.14, "T8": 50.26, "T9": 43.67, "T10": 35.66, "T11": 23.6}
# spinous process size (Leng et al. 2021, Folia Morphol 80:665, Table 2): centre length CL; cranio-caudal width at the
# root RW and centre CW; lateral thickness at the root RT, centre CT, tip TT (mm). Cranio-caudal widths are vertical
# extents: across the inclined process they are W cos(angle) (floored at 0.55 W).
SP_SIZE = {"T6": (29.94, 20.14, 16.07, 13.67, 6.36, 4.76), "T7": (29.64, 20.36, 15.39, 10.13, 5.73, 4.41),
           "T8": (30.75, 20.42, 15.62, 8.43, 5.95, 4.89), "T9": (23.07, 22.18, 16.93, 7.87, 6.22, 5.26),
           "T10": (23.09, 22.56, 17.37, 10.27, 6.93, 6.03), "T11": (22.51, 22.60, 18.56, 10.98, 7.87, 6.50)}
# transverse process length (Singh et al. 2011, Table 4); base width 10-12 mm (same table)
TP_LENGTH = {"T6": 19.4, "T7": 19.0, "T8": 18.9, "T9": 18.2, "T10": 16.2, "T11": 12.5}
TP_BASE_W, TP_TIP_W, TP_THICK = 10.0, 8.0, 5.0
TP_BACK_DEG, TP_UP_DEG = 40.0, 8.0     # obliquely posterior (Cramer); slight upward tilt
# articular facets (Cramer): plane 65 deg to the horizontal, 30 deg to the coronal plane
FACET_TO_HORIZONTAL, FACET_TO_CORONAL = 65.0, 30.0
FACET_W, FACET_H, FACET_T, FACET_GAP = 9.0, 10.0, 4.0, 1.0
SMOOTH_K = 1.2                   # fillet size of the smooth unions (mm)
DRG_CLEAR = 0.8


def smin(a, b, k):
    h = np.clip(0.5 + 0.5 * (b - a) / k, 0.0, 1.0)
    return b + (a - b) * h - k * h * (1.0 - h)


def smoothstep(x, a, b):
    t = np.clip((x - a) / (b - a), 0.0, 1.0)
    return t * t * (3 - 2 * t)


class Grid:
    def __init__(self, lo, hi, h):
        self.lo, self.h = np.asarray(lo, float), h
        self.n = np.ceil((np.asarray(hi, float) - self.lo) / h).astype(int) + 1
        self.u = self.lo[0] + np.arange(self.n[0]) * h
        self.v = self.lo[1] + np.arange(self.n[1]) * h
        self.s = self.lo[2] + np.arange(self.n[2]) * h
        self.U, self.V, self.S = np.meshgrid(self.u, self.v, self.s, indexing="ij")


def superellipse_sdf2(u, v, a, b, n, vc, h):
    """Signed distance (mm) to the superellipse |u/a|^n + |(v-vc)/b|^n = 1 on a 2D grid (EDT, h-accurate)."""
    inside = (np.abs(u / a) ** n + np.abs((v - vc) / b) ** n) <= 1.0
    return (ndi.distance_transform_edt(~inside) - ndi.distance_transform_edt(inside)) * h


def capsule_sdf(G, p0, d, L, ru, rn, nvec):
    """Tapered elliptical capsule from p0 along unit d for length L; radii (lateral ru, sagittal rn) are callables of
    t in [0, 1]. nvec is the cross-section's second axis (perpendicular to d, in the u-normal plane)."""
    X = np.stack([G.U - p0[0], G.V - p0[1], G.S - p0[2]], -1)
    t = np.clip(X @ d, 0.0, L)
    C = t[..., None] * d
    R = X - C
    tt = t / L
    au, an = ru(tt), rn(tt)
    du = R @ np.array([1.0, 0.0, 0.0])
    dn = R @ nvec
    dd = R @ d                                       # past the ends (rounded caps)
    q = np.sqrt((du / au) ** 2 + (dn / an) ** 2 + (dd / np.minimum(au, an)) ** 2)
    return (q - 1.0) * np.minimum(au, an)


def box_sdf(G, c, axes, half, r):
    """Rounded box centred at c with orthonormal axes (3x3, rows) and half extents."""
    X = np.stack([G.U - c[0], G.V - c[1], G.S - c[2]], -1) @ np.asarray(axes).T
    q = np.abs(X) - (np.asarray(half) - r)
    return np.linalg.norm(np.maximum(q, 0.0), axis=-1) + np.minimum(q.max(-1), 0.0) - r


def facet_axes(side):
    """Rows: facet normal (superior facet, facing posteriorly/up/laterally), in-plane horizontal, in-plane up."""
    az, el = np.radians(FACET_TO_CORONAL), np.radians(90.0 - FACET_TO_HORIZONTAL)
    n = np.array([side * np.sin(az) * np.cos(el), np.cos(az) * np.cos(el), np.sin(el)])
    hvec = np.array([np.cos(az), -side * np.sin(az), 0.0])
    hvec -= (hvec @ n) * n; hvec /= np.linalg.norm(hvec)
    up = np.cross(n, hvec); up *= np.sign(up[2])
    return np.stack([n, hvec, up])


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"), help="RADO vertebrae with filled channels (bodies)")
    ap.add_argument("--conformal", default=os.path.join(g, "normal_t6_t11_conformal"), help="for RADO's dorsal root ganglia")
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_vertebrae"))
    ap.add_argument("--levels", default=",".join(LEVELS))
    ap.add_argument("--h", type=float, default=0.25)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    frame = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))

    def to_canal(X):
        s = frame.s_of(X)
        p, t, eu, ev = frame.at(s)
        return np.c_[((X - p) * eu).sum(1), ((X - p) * ev).sum(1), s]

    def to_world(W):
        p, t, eu, ev = frame.at(W[:, 2])
        return p + W[:, :1] * eu + W[:, 1:2] * ev

    # bodies: extent and posterior wall per level, from RADO's (filled) vertebrae
    body = {}
    for lev in LEVELS:
        V, T = mk.weld(mk.read_tri(os.path.join(a.bone, PREFIX + FILE[lev] + ".STL")), 0)
        W = to_canal(V)
        b = W[:, 1] < -6.5
        s0, s1 = np.percentile(W[b & (np.abs(W[:, 0]) < 6), 2], [1, 99])
        band = (np.abs(W[:, 0]) < 4) & (W[:, 2] > s0 + 2) & (W[:, 2] < s1 - 2) & (W[:, 1] < 0)
        body[lev] = dict(V=V, T=T, W=W, s0=float(s0), s1=float(s1), vb=float(np.percentile(W[band, 1], 99)),
                         half_w=float(0.5 * np.ptp(W[b & (np.abs(W[:, 2] - 0.5 * (s0 + s1)) < 2), 0])))
    # dorsal root ganglia (RADO's), in canal coordinates, by side
    drg = []
    for f in glob.glob(os.path.join(a.conformal, PREFIX + "*.STL")):
        if mk.pipe_of(os.path.basename(f)[:-4]) != "drg":
            continue
        W = to_canal(mk.weld(mk.read_tri(f), 0)[0])
        for side in (-1, 1):
            m = (np.sign(W[:, 0]) == side) & (np.abs(W[:, 0]) > 8) & (np.abs(W[:, 0]) < 24)
            if m.sum() > 20:
                drg.append(dict(side=side, s0=float(W[m, 2].min()), s1=float(W[m, 2].max()), v1=float(W[m, 1].max())))

    report = {}
    order = LEVELS
    for lev in [l for l in order if l in a.levels.split(",")]:
        B = body[lev]
        i = order.index(lev)
        above = body[order[i - 1]] if i > 0 else None     # cranial neighbour (T6 has none in the model)
        below = body[order[i + 1]] if i + 1 < len(order) else None
        vb, s0, s1 = B["vb"], B["s0"], B["s1"]
        D, Wc = CANAL_DEPTH[lev], CANAL_WIDTH[lev]
        ca, cb, vc = Wc / 2, D / 2, vb + D / 2
        Wp, Hp = PEDICLE[lev]
        disc_below = (below["s1"], s0) if below else (s0 - 6.0, s0)
        disc_above = (s1, above["s0"]) if above else (s1, s1 + 5.5)
        CL, RW, CW, RT, CT, TT = SP_SIZE[lev]
        alpha = np.radians(SP_ANGLE[lev])
        lo = (-36.0, vb - 30.0, s0 - 42.0)
        hi = (36.0, vb + D + LAMINA_T + 36.0, s1 + 14.0)
        G = Grid(lo, hi, a.h)
        print("%s: body s %.1f-%.1f, back v %.2f; canal %.1f x %.1f; grid %s (%.0f M voxels)" % (
            lev, s0, s1, vb, Wc, D, tuple(G.n), np.prod(G.n) / 1e6), flush=True)

        # --- the canal (2D superellipse field, same at every s) and the lamina shingle flare
        dC2 = superellipse_sdf2(G.U[:, :, 0], G.V[:, :, 0], ca, cb, CANAL_N, vc, a.h)
        dC = np.repeat(dC2[:, :, None], G.n[2], axis=2)
        th = np.degrees(np.arctan2(G.V - vc, np.sqrt(G.U ** 2 + 0.5 ** 2)))   # 0 lateral, 90 dorsal midline (smooth at u = 0)
        # --- pedicles: per side, on the upper body, clear of the ganglia above and below
        ped_top, ped_bot = {}, {}
        for side in (-1, 1):
            top = s1 - 1.0
            for d_ in drg:
                if d_["side"] == side and disc_above[0] - 4 <= d_["s0"] <= disc_above[1] + 6:
                    top = min(top, d_["s0"] - DRG_CLEAR)
            bot = top - Hp
            for d_ in drg:
                if d_["side"] == side and disc_below[0] - 6 <= d_["s1"] <= disc_below[1] + 4:
                    bot = max(bot, d_["s1"] + DRG_CLEAR)
            ped_top[side], ped_bot[side] = top, bot
        side_of = np.where(G.U >= 0, 1, -1)
        pt = np.where(side_of > 0, ped_top[1], ped_top[-1])
        pb = np.where(side_of > 0, ped_bot[1], ped_bot[-1])
        lam_top = pt
        lam_bot = (below["s1"] - SHINGLE_MM) if below else (s0 - 5.5 - SHINGLE_MM)
        # flare: below the next lamina's top edge, this lamina moves out to sit behind it
        next_top = (below["s1"] - 1.0) if below else (s0 - 6.5)
        flare = (LAMINA_T + 0.8) * smoothstep(-(G.S - (next_top + 4.0)), 0.0, 5.0)
        # ring around the canal: pedicle wall at the sides, lamina behind; thickness blends with the angle
        Tr = Wp + (LAMINA_T - Wp) * smoothstep(th, 20.0, 60.0)
        dCe = dC - flare * smoothstep(th, 15.0, 45.0)
        ring = np.maximum(-dCe, dCe - Tr)
        ring = np.maximum(ring, (vb - 2.0) - G.V)                         # pedicle roots end 2 mm inside the body
        # axial extent: pedicles (lateral) vs laminae (dorsal), blended with the angle
        wl = smoothstep(th, 25.0, 55.0)
        ax_top = pt * (1 - wl) + lam_top * wl
        ax_bot = pb * (1 - wl) + lam_bot * wl
        ring = np.maximum(ring, np.maximum(G.S - ax_top, ax_bot - G.S))
        arch = ring
        # --- spinous process: from the back of the lamina at mid-height, down and back at Singh's angle
        root_s = 0.5 * (lam_top if np.isscalar(lam_top) else 0.5 * (ped_top[1] + ped_top[-1])) + 0.5 * (s0 + 4.0)
        p0 = np.array([0.0, vb + D + LAMINA_T - 2.5, root_s])
        dsp = np.array([0.0, np.cos(alpha), -np.sin(alpha)])
        nsp = np.cross(np.array([1.0, 0, 0]), dsp)
        ca_ = max(np.cos(alpha), 0.55)
        ru = lambda t: np.interp(t, [0, 0.5, 1], [RT / 2, CT / 2, TT / 2])            # noqa: E731
        rn = lambda t: np.interp(t, [0, 0.5, 1], [RW / 2 * ca_, CW / 2 * ca_, 0.95 * CW / 2 * ca_])  # noqa: E731
        arch = smin(arch, capsule_sdf(G, p0, dsp, CL + 2.5, ru, rn, nsp), SMOOTH_K)
        # --- transverse processes: from the pedicle-lamina junction, obliquely back, behind the foramina
        for side in (-1, 1):
            q0 = np.array([side * (ca + 0.6 * Wp), vc + 2.0, 0.5 * (ped_top[side] + ped_bot[side]) + 1.0])
            dtp = np.array([side * np.cos(np.radians(TP_BACK_DEG)), np.sin(np.radians(TP_BACK_DEG)), np.tan(np.radians(TP_UP_DEG))])
            dtp /= np.linalg.norm(dtp)
            ntp = np.cross(dtp, np.array([0.0, 0, 1])); ntp /= np.linalg.norm(ntp)   # thickness direction (roughly AP)
            L = TP_LENGTH[lev] + 2.5
            r_thick = lambda t: np.full_like(t, TP_THICK / 2)                               # noqa: E731
            r_w = lambda t: np.interp(t, [0, 1], [TP_BASE_W / 2, TP_TIP_W / 2])           # noqa: E731
            # cross-section axes: thickness along ntp, width along the column (s)
            X = np.stack([G.U - q0[0], G.V - q0[1], G.S - q0[2]], -1)
            tt = np.clip(X @ dtp, 0, L); R = X - tt[..., None] * dtp
            qq = np.sqrt((R @ ntp / r_thick(tt / L)) ** 2 + (R[..., 2] / r_w(tt / L)) ** 2 + ((X @ dtp - tt) / (TP_THICK / 2)) ** 2)
            tp = (qq - 1.0) * (TP_THICK / 2)
            e = np.stack([G.U - (q0[0] + (L - 1.5) * dtp[0]), G.V - (q0[1] + (L - 1.5) * dtp[1]), G.S - (q0[2] + (L - 1.5) * dtp[2])], -1)
            r3 = np.array([3.0, 3.6, 5.2])                                    # along, thickness, width: a flattened club
            qe = np.sqrt((e @ dtp / r3[0]) ** 2 + (e @ ntp / r3[1]) ** 2 + (e[..., 2] / r3[2]) ** 2)
            tip = (qe - 1.0) * r3.min()
            arch = smin(arch, smin(tp, tip, 1.5), SMOOTH_K)
        # --- articular processes: superior (this level, joint with the level above), inferior (joint with the one below)
        facets = {}
        for side in (-1, 1):
            Ax = facet_axes(side)
            nrm = Ax[0]
            v_drg = max([d_["v1"] for d_ in drg if d_["side"] == side] + [vc])
            uJ = side * (ca + 2.5)
            vJ = max(v_drg + DRG_CLEAR + FACET_T + FACET_GAP / 2, vc + 3.0)
            # superior facet: joint above this vertebra, 1 mm above the body's top; reaches ~6 mm above it
            sJ_up = disc_above[0] + 1.0
            cS = np.array([uJ, vJ, sJ_up]) - nrm * (FACET_GAP / 2 + FACET_T / 2)
            sap = box_sdf(G, cS, Ax, (FACET_T / 2, FACET_W / 2, FACET_H / 2), 1.9)
            arch = smin(arch, sap, 2.0)
            # inferior facet: joint below this vertebra (behind the lower vertebra's superior facet)
            sJ_dn = disc_below[0] + 1.0
            cI = np.array([uJ, vJ, sJ_dn]) + nrm * (FACET_GAP / 2 + FACET_T / 2)
            iap = box_sdf(G, cI, Ax, (FACET_T / 2, FACET_W / 2, FACET_H / 2), 1.9)
            arch = smin(arch, iap, 2.0)
            facets[side] = dict(joint_above=[uJ, vJ, sJ_up], joint_below=[uJ, vJ, sJ_dn], normal=nrm.tolist())
        # --- the body: RADO's, without its arch (dorsal of its back wall) and without its rod stubs
        lo_b = np.array([-B["half_w"] - 2, vb - 32, s0 - 3]); hi_b = np.array([B["half_w"] + 2, vb + 0.6, s1 + 3])
        gb = (G.U[:, 0, 0] >= lo_b[0]) & (G.U[:, 0, 0] <= hi_b[0])
        vb_ = (G.V[0, :, 0] >= lo_b[1]) & (G.V[0, :, 0] <= hi_b[1])
        sb_ = (G.S[0, 0, :] >= lo_b[2]) & (G.S[0, 0, :] <= hi_b[2])
        sub = np.ix_(gb, vb_, sb_)
        P = np.stack([G.U[sub], G.V[sub], G.S[sub]], -1).reshape(-1, 3)
        inside = mk.InsideTester(B["V"].astype(np.float64), B["T"])(to_world(P)).reshape(G.U[sub].shape)
        occ = np.zeros(G.U.shape, bool)
        occ[sub] = inside
        occ &= G.V < vb + 0.3
        r_open = 2.0                                                        # drops RADO's rod stubs; spherical, so no steps
        core = ndi.distance_transform_edt(occ) * a.h > r_open
        occ = (ndi.distance_transform_edt(~core) * a.h <= r_open) & occ
        lab, nlab = ndi.label(occ)
        if nlab > 1:
            sizes = ndi.sum(occ, lab, range(1, nlab + 1))
            occ = lab == (1 + int(np.argmax(sizes)))
        dB = (ndi.distance_transform_edt(~occ) - ndi.distance_transform_edt(occ)) * a.h
        dB = ndi.gaussian_filter(dB, 1.2)
        total = smin(dB, arch, SMOOTH_K)
        # the canal, cut cleanly (with the shingle flare, the next lamina's top stays outside this one)
        total = np.maximum(total, -(dC - 0.0))
        total = ndi.gaussian_filter(total, 0.5)
        # --- surface
        from skimage import measure
        pad = np.pad(total, 1, constant_values=10.0)
        verts, faces, _, _ = measure.marching_cubes(pad, 0.0, spacing=(a.h, a.h, a.h))
        verts = verts - a.h + np.asarray(lo)
        Vw = to_world(verts)
        M = mk.manifold(Vw, faces[:, ::-1].astype(np.int64))
        comps = sorted(M.decompose(), key=lambda c: -c.volume())
        if M.volume() < 0:
            M = mk.manifold(Vw, faces.astype(np.int64)); comps = sorted(M.decompose(), key=lambda c: -c.volume())
        M = comps[0]
        tri = mk.manifold_tri(M)
        mk.write_stl(os.path.join(a.out, PREFIX + FILE[lev] + ".STL"), tri, b"src/extend/build_vertebrae.py")
        report[lev] = dict(file=FILE[lev], volume_mm3=round(M.volume(), 1), genus=M.genus(), pieces_dropped=len(comps) - 1,
                           triangles=len(tri), body_s=[s0, s1], body_back_v=vb, canal_depth=D, canal_width=Wc,
                           pedicle_top={str(k): v for k, v in ped_top.items()}, pedicle_bottom={str(k): v for k, v in ped_bot.items()},
                           lamina_s=[float(lam_bot), float(np.mean(list(ped_top.values())))],
                           spinous=dict(angle_deg=SP_ANGLE[lev], length=CL, root=p0.tolist()), facets={str(k): v for k, v in facets.items()})
        print("  -> %s: %.0f mm3, genus %d, %d triangles, %d stray pieces dropped" % (
            FILE[lev], M.volume(), M.genus(), len(tri), len(comps) - 1), flush=True)
    rp = os.path.join(a.out, "build_vertebrae.json")
    old = json.load(open(rp)) if os.path.exists(rp) else {}
    old.update(report)
    json.dump(old, open(rp, "w"), indent=1)


if __name__ == "__main__":
    main()
