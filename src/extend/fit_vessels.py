"""Join vessels outside the nerves, where RADO joins them inside one.

    src/extend/.venv/bin/python src/extend/fit_vessels.py [--set DIR]      # DIR: the assembled set, edited in place

RADO's segmental arteries (connection-*) and the longitudinal vessels that link them level to level
(newBloodAorta-*) all end inside the spinal nerve at each foramen: the vessels "meet" inside the nerve. The
partition gives the nerve priority, so each is cut off at the nerve's surface, and with the nerves hidden they
look stranded. Here each such meeting
(two or more vessels overlapping the nerves within MEET_MM of each other) is moved just outside the nerve:
  - the junction point goes from the vessels' mean entry point out along the shortest way out of the nerve tissue,
    to the vessels' radius plus CLEAR_MM beyond its surface;
  - each vessel's end is drawn to that point by a smooth local displacement (full within R_IN, none beyond R_OUT),
    so the tubes bend but keep their sections;
  - a sphere of the largest vessel's radius at the point joins them (merged into the largest vessel's body).
A vessel that meets nothing inside a nerve is left alone (its end on the nerve is a radicular artery reaching it).
The set is edited in place; decisions go to fit_vessels.json.
"""
import argparse
import glob
import json
import os
import sys

import manifold3d as m3
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402

PREFIX = "T8-10 - "
HIGHER = ("grey", "white", "drg", "sympathetic", "root")
CANAL_VESSELS = ("neuro_blood_in_fat-1", "neuro_blood_next_to_WM-1", "Thoracic_aorta")
MEET_MM, CLEAR_MM, R_IN, R_OUT = 6.0, 0.3, 1.5, 6.0


def fibonacci_dirs(n=400):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    H = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if mk.pipe_of(os.path.basename(f)[:-4]) in HIGHER],
                                  m3.OpType.Add)
    tester = mk.InsideTester(*mk.weld(mk.manifold_tri(H).astype(np.float64), 0))
    vessels = {}
    for f in files:
        name = os.path.basename(f)[len(PREFIX):-4]
        if mk.pipe_of(name) != "blood" or name.startswith(CANAL_VESSELS):
            continue
        M = mk.load_manifold(f)[0]
        V, T = mk.weld(mk.manifold_tri(M), 0)
        vessels[name] = dict(path=f, M=M, V=V.copy(), T=T, r=2 * M.volume() / max(M.surface_area(), 1e-9) * 1.0)
    # where each vessel enters nerve tissue
    entries = []
    for name, d in vessels.items():
        I = d["M"] ^ H
        for c in I.decompose():
            if c.volume() > 0.05:
                entries.append(dict(body=name, c=mk.manifold_tri(c).reshape(-1, 3).mean(0), vol=c.volume()))
    # meetings: entries of different vessels within MEET_MM of each other (single linkage)
    n = len(entries)
    group = list(range(n))
    def find(i):
        while group[i] != i:
            group[i] = group[group[i]]; i = group[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(entries[i]["c"] - entries[j]["c"]) < MEET_MM:
                group[find(i)] = find(j)
    clusters = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(entries[i])
    dirs = fibonacci_dirs()
    steps = np.arange(0.05, 6.0, 0.05)
    report, moved = [], set()
    disp = {name: np.zeros_like(d["V"]) for name, d in vessels.items()}
    spheres = {}
    for k, cl in enumerate(clusters.values()):
        bodies = sorted({e["body"] for e in cl})
        if len(bodies) < 2:
            continue
        J = np.average([e["c"] for e in cl], axis=0, weights=[e["vol"] for e in cl])
        # shortest way out of the nerve tissue from J
        X = J[None, None, :] + dirs[:, None, :] * steps[None, :, None]
        ins = tester(X.reshape(-1, 3)).reshape(len(dirs), len(steps))
        first_out = np.where(ins.all(1), np.inf, steps[np.argmax(~ins, axis=1)])
        kbest = int(np.argmin(first_out))
        r_v = max(vessels[b]["r"] for b in bodies)
        Jn = J + dirs[kbest] * (first_out[kbest] + r_v + CLEAR_MM)
        for e in cl:
            d = vessels[e["body"]]
            dist = np.linalg.norm(d["V"] - e["c"], axis=1)
            t = np.clip((R_OUT - dist) / (R_OUT - R_IN), 0.0, 1.0)
            w = t * t * (3 - 2 * t)
            disp[e["body"]] += w[:, None] * (Jn - e["c"])[None, :]
            moved.add(e["body"])
        big = max(bodies, key=lambda b: vessels[b]["M"].volume())
        spheres.setdefault(big, []).append((Jn, r_v))
        report.append(dict(junction=k, bodies=bodies, inside_nerve_at=J.round(2).tolist(), moved_to=Jn.round(2).tolist(),
                           way_out_mm=round(float(first_out[kbest]), 2), radius_mm=round(r_v, 2)))
        print("  junction %2d: %-60s out of the nerve by %.1f mm" % (k, ", ".join(b[:22] for b in bodies)[:60], first_out[kbest]))
    for name in sorted(moved | set(spheres)):
        d = vessels[name]
        M = mk.manifold(d["V"] + disp[name], d["T"])
        for c, r in spheres.get(name, []):
            M = M + m3.Manifold.sphere(r * 1.15, 24).translate(c.tolist())
        os.remove(d["path"])
        mk.write_stl(d["path"], mk.manifold_tri(M), b"src/extend/fit_vessels.py")
    left = sum((vessels[b]["M"] ^ H).volume() for b in moved)
    after = sum((mk.load_manifold(vessels[b]["path"])[0] ^ H).volume() for b in moved)
    json.dump(dict(junctions=report, inside_nerves_before_mm3=round(left, 2), inside_nerves_after_mm3=round(after, 2)),
              open(os.path.join(a.set, "fit_vessels.json"), "w"), indent=1)
    print("vessel junctions: %d moved out of the nerves; vessel volume inside nerve tissue %.2f -> %.2f mm3" % (
        len(report), left, after))


if __name__ == "__main__":
    main()
