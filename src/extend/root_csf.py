"""The roots' CSF: RADO's root "Middle" layer is CSF from the sac out past the ganglion, epineurium after it.

    src/extend/.venv/bin/python src/extend/root_csf.py [--set DIR] [--rado DIR]     # DIR: the assembled set, edited in place

Each RADO root is three nested tubes: core, a "Middle" ring 0.24 mm thick, and a dural cover. Khadka et al. 2020
(Methods): "These nerves and roots were surrounded by meninges and CSF", and RADO's ganglia carry the same triple
(core, csf_coating, menging_coating). The tissue map has always read Middle as nerve root, so the roots left the
sac straight into nerve and dura, and each ganglion's CSF coating was a sealed pocket.

Here, per Middle body, at the plane through its ganglion's far pole (the ganglion it lies nearest; the pole is the
end of the ganglion's long axis farther from the dural sac):
  * the part on the cord side becomes CSF: continuous with the sac CSF and, for a dorsal root, with its ganglion's
    CSF coating, so the subarachnoid space runs along each root and around its ganglion (decided 2026-12-10;
    Cramer & Darby 3e p. 51 gives this as the less common case, the arachnoid usually ending just before the
    ganglion);
  * the part past the plane becomes dura: past the ganglion the root sleeve is the nerve's epineurium (Cramer
    p. 51; fit_covers.py builds every cover on the core for the same reason), so a nerve is its core and its
    cover, with no step where a ventral root joins it.
Both halves are written under names the tissue map already classifies (csf: "*csf_coating*"; dura:
"*menging_coating*"); each is checked with meshkit.pipe_of, and the Middle body leaves the set.

RADO ships one ganglion's CSF coating as "...csf_coating_l-1.stl" (lower-case extension); every build step globs
"*.STL", so it never entered the set and the T10 right ganglion had no coating. It is mapped here with the map
its own ganglion received (affine fit, vertex for vertex: the map moves vertices, it does not retriangulate).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
CSF_NAME = " root_csf_coating"           # -> csf (tissue map "*csf_coating*")
EPI_NAME = " epineurium_menging_coating"  # -> dura (tissue map "*menging_coating*")


def tissue(path):
    return mk.pipe_of(os.path.basename(path)[:-4].split(" - ", 1)[-1])


def recover_lowercase(set_dir, rado_dir):
    """RADO bodies with a non-.STL extension that the set lacks, mapped like a partner body of the same complex."""
    out = []
    for f in sorted(glob.glob(os.path.join(rado_dir, PREFIX + "*"))):
        if f.endswith(".STL") or not f.lower().endswith(".stl"):
            continue
        name = os.path.basename(f)[:-4]
        t = tissue(f)
        dst = os.path.join(set_dir, name + ".STL")
        if t is None or t == "lead" or os.path.exists(dst):
            continue
        complex_ = name[len(PREFIX):].split(" ", 1)[0]               # e.g. "AprilRootDGR_right-3"
        fit = None
        for src_p in sorted(glob.glob(os.path.join(rado_dir, PREFIX + complex_ + " *.STL"))):
            set_p = os.path.join(set_dir, os.path.basename(src_p))
            if not os.path.exists(set_p):
                continue
            a = mk.read_tri(src_p).reshape(-1, 3); b = mk.read_tri(set_p).reshape(-1, 3)
            if a.shape != b.shape:
                continue
            X = np.c_[a, np.ones(len(a))]
            T = np.linalg.lstsq(X, b, rcond=None)[0]
            rms = float(np.sqrt(np.mean((X @ T - b) ** 2)))
            if fit is None or rms < fit[1]:
                fit = (T, rms, os.path.basename(set_p))
        if fit is None or fit[1] > 0.02:
            raise SystemExit("%s: no partner body maps it (best %s)" % (name, fit and round(fit[1], 4)))
        tri = mk.read_tri(f)
        mapped = (np.c_[tri.reshape(-1, 3), np.ones(tri.size // 3)] @ fit[0]).reshape(-1, 3, 3)
        mk.write_stl(dst, mapped, b"src/extend/root_csf.py: recovered")
        M = mk.load_manifold(dst)[0]
        out.append(dict(file=os.path.basename(dst), tissue=t, mapped_like=fit[2], map_rms_mm=round(fit[1], 5),
                        volume_mm3=round(M.volume(), 2)))
        print("recovered %s (%s), mapped like %s, rms %.4f mm" % (os.path.basename(dst), t, fit[2], fit[1]))
    return out


def ganglia(set_dir, sac):
    G = []
    for f in sorted(glob.glob(os.path.join(set_dir, "*.STL"))):
        if tissue(f) != "drg":
            continue
        M = mk.load_manifold(f)[0]
        V = mk.manifold_tri(M).reshape(-1, 3)
        c = V.mean(0)
        ax = np.linalg.eigh(np.cov((V - c).T))[1][:, -1]
        t = (V - c) @ ax
        p1, p2 = c + t.max() * ax, c + t.min() * ax
        d1, d2 = (np.linalg.norm(sac - p, axis=1).min() for p in (p1, p2))
        near, far = (p1, p2) if d1 < d2 else (p2, p1)
        n = (far - near) / np.linalg.norm(far - near)
        G.append(dict(file=os.path.basename(f), c=c, far=far, n=n, V=V[::7]))
    return G


CSF_COLLAR_MARGIN_MM = 0.26              # radial CSF wall around each spec root trunk at the dural sac exit
DURA_COLLAR_MARGIN_MM = 0.52             # matching outer dural wall around the CSF exit collar
EXIT_IN_MM = 1.6                         # collar starts this far inside the sac along -exit_dir
EXIT_OUT_MM = 2.4                        # and extends this far outside the sac into RADO's Middle sleeve


def build_exit_collars(set_dir, roots_dir):
    """Add smooth coaxial CSF and outer-dura exit collars around each spec root trunk where it crosses
    the dural sac wall into RADO's Middle sheath, preventing any root core bulge from piercing CSF."""
    rj = os.path.join(roots_dir, "build_roots.json")
    if not os.path.isfile(rj):
        return []
    import build_roots as br
    data = json.load(open(rj))
    written = []
    for rec in data.get("roots", []):
        paths = rec.get("paths") or {}
        if "exit" not in paths or "exit_dir" not in paths:
            continue
        E = np.asarray(paths["exit"], float)
        dE = np.asarray(paths["exit_dir"], float)
        dE /= np.linalg.norm(dE)
        r_root = float(paths.get("radius", 0.58 if rec.get("kind") == "dorsal" else 0.46))
        # Straight coaxial exit segment spanning inside sac -> outside into Middle sleeve
        ts = np.linspace(-EXIT_IN_MM, EXIT_OUT_MM, 16)
        pts = E[None, :] + ts[:, None] * dE[None, :]
        # Gentle flare only on the inner sac-wall side, tapering flush to RADO's sleeve outside
        flare = 0.12 * np.clip(-ts / EXIT_IN_MM, 0.0, 1.0) ** 2
        r_csf = r_root + CSF_COLLAR_MARGIN_MM + flare
        r_dura = r_root + DURA_COLLAR_MARGIN_MM + flare
        tag = "%s%s_%s" % (rec["nerve"], "L" if rec["side"] == "left" else "R", rec["kind"])
        csf_m = br.tube_along(pts, r_csf, n=28)
        dura_m = br.tube_along(pts, r_dura, n=28)
        csf_fn = "%sexit_collar_%s%s.STL" % (PREFIX, tag, CSF_NAME)
        dura_fn = "%sexit_collar_%s%s.STL" % (PREFIX, tag, EPI_NAME)
        mk.write_stl(os.path.join(set_dir, csf_fn), mk.manifold_tri(csf_m), b"src/extend/root_csf.py: csf collar")
        mk.write_stl(os.path.join(set_dir, dura_fn), mk.manifold_tri(dura_m), b"src/extend/root_csf.py: dura collar")
        written.append(dict(tag=tag, csf_file=csf_fn, dura_file=dura_fn, r_csf_mm=round(r_root + CSF_COLLAR_MARGIN_MM, 3)))
    print("root_csf: wrote %d coaxial CSF + dura root-exit collars" % len(written))
    return written


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    ap.add_argument("--roots", default=os.path.join(g, "normal_t6_t11_roots"))
    ap.add_argument("--rado", default=os.path.join(mk.C.ROOT, "STL_files"))
    a = ap.parse_args()
    for nm, want in ((CSF_NAME, "csf"), (EPI_NAME, "dura")):
        assert mk.pipe_of("AprilRootBranchRootR-1 AprilDorsolBranchMiddleR-1" + nm) == want, nm
    report = dict(recovered=recover_lowercase(a.set, a.rado), middle=[], collars=[])
    sac_f = max((f for f in glob.glob(os.path.join(a.set, "*.STL")) if tissue(f) == "csf"), key=os.path.getsize)
    sac = mk.read_tri(sac_f).reshape(-1, 3)[::20]
    G = ganglia(a.set, sac)
    print("%d ganglia; sac = %s" % (len(G), os.path.basename(sac_f)))
    for f in sorted(glob.glob(os.path.join(a.set, PREFIX + "*Middle*.STL"))):
        if tissue(f) != "root":
            continue
        name = os.path.basename(f)[:-4]
        M = mk.load_manifold(f)[0]
        V = mk.manifold_tri(M).reshape(-1, 3)[::3]
        gi = min(range(len(G)), key=lambda i: np.linalg.norm(V[:, None, :] - G[i]["V"][None], axis=2).min())
        d = G[gi]
        off = float(d["far"] @ d["n"])
        prox = mk.drop_slivers(M.trim_by_plane((-d["n"]).tolist(), -off))   # x.n <= off: the cord side
        dist = mk.drop_slivers(M.trim_by_plane(d["n"].tolist(), off))
        rec = dict(middle=name[len(PREFIX):], ganglion=d["file"][len(PREFIX):], middle_mm3=round(M.volume(), 3),
                   csf_mm3=round(prox.volume(), 3), epineurium_mm3=round(dist.volume(), 3))
        for part, suffix in ((prox, CSF_NAME), (dist, EPI_NAME)):
            if not part.is_empty():
                mk.write_stl(os.path.join(a.set, name + suffix + ".STL"), mk.manifold_tri(part), b"src/extend/root_csf.py")
        os.unlink(f)                                                       # a symlink into the roots build: never edited
        report["middle"].append(rec)
        print("  %-60s CSF %6.2f  epineurium %6.2f mm3  (%s)" % (rec["middle"][:60], rec["csf_mm3"], rec["epineurium_mm3"], rec["ganglion"][:40]))
    report["collars"] = build_exit_collars(a.set, a.roots)
    json.dump(report, open(os.path.join(a.set, "root_csf.json"), "w"), indent=1)
    print("root_csf: %d Middle layers split (CSF to the ganglion's far pole, epineurium after), %d bodies recovered, %d exit collars"
          % (len(report["middle"]), len(report["recovered"]), len(report["collars"])))


if __name__ == "__main__":
    main()
