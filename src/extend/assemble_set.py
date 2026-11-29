"""Assemble the normal T6-T11 source set for conform.py from its three builds.

    src/extend/.venv/bin/python src/extend/assemble_set.py [--set DIR] [--canal DIR] [--roots DIR] [--out DIR]

  canal (build_canal.py): cord, gray, CSF, dura, epidural, canal vessels -- replace RADO's canal sweeps
  roots (build_roots.py): new roots, and RADO's root-complex parts and vessels cut at the new sac/dura
  set   (normal_spine.py): everything else (vertebrae, discs, DRG, sympathetic chain, ...)
Bodies a build dropped (RADO's rootlets, fully intradural parts) are left out.
Files are symlinked; centreline.json and manifest.json come from the set.
"""
import argparse
import glob
import json
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
# No vasculature (since v16c, 2026-11-29). Every tissue body is whole -- vessels only ever carved the others
# in the partition -- so leaving the blood bodies out gives each vessel's space back to the tissue it ran through;
# outside the column it is the solver's surrounding soft tissue. studies/normal_spine/quality/vessel_holes.py checks it.
VESSELS = False
REPLACED = ("neuro_GreyMater-1__extended_up4", "neuro_whitemater-1__extended_up4", "neuro_CSF-1__extended_up4",
            "neuro_Meninges-1__extended_up4", "neuro_EpiduralSpace-1__extended_up4", "neuro_blood_in_fat-1__extended_up4",
            "neuro_blood_next_to_WM-1__extended_up4")


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11"))
    ap.add_argument("--canal", default=os.path.join(g, "normal_t6_t11_canal"))
    ap.add_argument("--roots", default=os.path.join(g, "normal_t6_t11_roots"))
    ap.add_argument("--bone", default=os.path.join(g, "normal_t6_t11_bone"), help="fill_channels.py output: replaces the set's vertebrae")
    ap.add_argument("--fit", default=os.path.join(g, "normal_t6_t11_fit"), help="fit_bone_canal.py and build_foramen_fat.py: applied last")
    ap.add_argument("--out", default=os.path.join(g, "normal_t6_t11_assembled"))
    a = ap.parse_args()
    if os.path.isdir(a.out):
        shutil.rmtree(a.out)
    os.makedirs(a.out)
    names = lambda d: {os.path.basename(f) for f in glob.glob(os.path.join(d, "*.STL"))}  # noqa: E731
    canal, roots, base = names(a.canal), names(a.roots), names(a.set)
    stem_of = lambda d: d.split(": ", 1)[0]                # entries may carry a reason: "stem: why"  # noqa: E731
    dropped = {stem_of(d) for d in json.load(open(os.path.join(a.roots, "build_roots.json")))["dropped"]}
    fx = os.path.join(a.bone, "dropped.json")              # fit_rami.py: rami that reach no spinal nerve
    if os.path.exists(fx):
        dropped |= {stem_of(d) for d in json.load(open(fx))["dropped"]}
    src = {}
    for f in base:
        stem = f[:-4].split(" - ", 1)[-1]
        if any(f.startswith("T8-10 - " + r) for r in REPLACED) or stem in dropped:
            continue                                      # replaced by build_canal.py (RADO's aorta sweep stays)
        src[f] = os.path.join(a.set, f)
    for f in roots:
        src[f] = os.path.join(a.roots, f)                  # replaces the set's own version
    for f in (names(a.bone) if os.path.isdir(a.bone) else ()):
        src[f] = os.path.join(a.bone, f)
    for f in canal:
        src[f] = os.path.join(a.canal, f)
    for f in (names(a.fit) if os.path.isdir(a.fit) else ()):
        src[f] = os.path.join(a.fit, f)                    # bone and discs meeting the epidural cylinder; the foramina's fat
    if not VESSELS:
        src = {f: p for f, p in src.items() if mk.pipe_of(f[:-4]) != "blood"}
    for f, p in sorted(src.items()):
        os.symlink(os.path.abspath(p), os.path.join(a.out, f))
    for j in ("centreline.json", "manifest.json"):
        shutil.copy(os.path.join(a.set, j), os.path.join(a.out, j))
    by = {}
    for f in src:
        by.setdefault(mk.pipe_of(f[:-4]), 0)
        by[mk.pipe_of(f[:-4])] += 1
    json.dump(dict(set=a.set, canal=a.canal, roots=a.roots, bodies=len(src), by_tissue=by,
                   sources={f: os.path.relpath(p, a.out) for f, p in sorted(src.items())}),
              open(os.path.join(a.out, "assembled.json"), "w"), indent=1)
    print("assembled %d bodies -> %s: %s" % (len(src), a.out, by))


if __name__ == "__main__":
    main()
