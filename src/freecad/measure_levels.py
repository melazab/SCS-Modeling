"""Measure a set's vertebral levels for the Lead Designer: the z a lead's contact array is centred at "at T8".

Run with FreeCAD, for any set other than the extended model, after measure_corridor.py:

    SCS_GEOMETRY=normal_t6_t11_conformal freecadcmd src/freecad/measure_levels.py

It writes the set's lead_levels.yaml (anatomy.data_file), which build_lead_config.parse_defaults_file() lays over
lead_defaults.yaml's levels. The extended model's levels stay in lead_defaults.yaml, where they were derived from
RADO's own level step, so this refuses to write into src/freecad/ itself.

A LEVEL, MEASURED ALONG THE CORD
--------------------------------
  names     the set's own labels.json (src/extend/label_set.py), which uses the paper's naming: "Vertebra T10",
            "Disc T9-T10". They are the names the document's tree shows.
  position  a disc's volume centroid projected square onto the cord centreline (arc length s, as scs_levels.py);
            a vertebra's is the middle of its two discs, i.e. its BODY, which is how lead_defaults.yaml defines a
            level ("a vertebral body is the gap between two consecutive discs").
  z         where the channel's centre line (the set's epidural_corridor.json stations, at the midline) crosses
            the cord's normal plane at that s. The dorsal and the ventral channel cross it at different z, because
            the canal leans, so each gets its own table.
"""
import json
import os
import re
import sys

import numpy as np
import Mesh

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import anatomy  # noqa: E402
import scs_levels  # noqa: E402

OUT_NAME = "lead_levels.yaml"


def arc_length(point, S, P):
    """Arc length of the foot of the perpendicular from point to the centreline polyline (it lies in x = x0, so
    the (y, z) plane is enough); scs_levels.arc_length to the sample, refined onto the two segments beside it."""
    q = np.asarray(point, float)[1:]
    k = int(np.argmin(((P[:, 1:] - q) ** 2).sum(1)))
    best = None
    for a in (k - 1, k):
        if a < 0 or a + 1 >= len(P):
            continue
        d = P[a + 1, 1:] - P[a, 1:]
        t = float(np.clip((q - P[a, 1:]) @ d / (d @ d), 0.0, 1.0))
        dist = float(((q - (P[a, 1:] + t * d)) ** 2).sum())
        if best is None or dist < best[0]:
            best = (dist, S[a] + t * (S[a + 1] - S[a]))
    return float(best[1])


def channel_z(stations, s, S, P, T):
    """z where the channel's centre line (stations [z, y, ...]) crosses the cord's normal plane at s."""
    C = np.array([np.interp(s, S, P[:, k]) for k in (1, 2)])
    n = np.array([np.interp(s, S, T[:, k]) for k in (1, 2)])
    n /= np.linalg.norm(n)
    f = [(np.array([y, z]) - C) @ n for z, y in ((st[0], st[1]) for st in stations)]
    for i in range(len(f) - 1):
        if f[i] <= 0.0 <= f[i + 1]:
            w = f[i] / (f[i] - f[i + 1]) if f[i] != f[i + 1] else 0.0
            return stations[i][0] + w * (stations[i + 1][0] - stations[i][0])
    raise ValueError("the channel does not reach the cord's normal plane at s = %.1f mm" % s)


def main():
    if os.path.abspath(anatomy.DATA_DIR) == os.path.abspath(HERE):
        raise SystemExit("the extended model's levels are in lead_defaults.yaml; run this with SCS_GEOMETRY set to "
                         "another set (fem/scripts/geometry_sets.py)")
    centreline = anatomy.GS.path(anatomy.GEOMETRY, "centreline")
    cl = json.load(open(centreline))
    S, P, T = (np.asarray(cl[k], float) for k in ("s_mm", "points_mm", "tangents"))
    corridor = json.load(open(anatomy.data_file("epidural_corridor.json")))
    labels = json.load(open(os.path.join(anatomy.GS.path(anatomy.GEOMETRY, "stl"), "labels.json")))

    # disc positions along the cord, by the paper's names
    disc_s, vertebrae = {}, {}
    for fn, label in labels.items():
        stem = re.sub(r"__conformal(_\d+)?\.STL$", "", fn, flags=re.I)[len(anatomy.PREFIX):]
        m = re.match(r"^(Disc|Vertebra) (T\d+(?:-T\d+)?)$", label)
        if not m:
            continue
        if m.group(1) == "Disc":
            mesh = Mesh.Mesh(os.path.join(anatomy.STL_DIR, anatomy.PREFIX + stem + ".STL"))
            disc_s[m.group(2)] = arc_length(scs_levels.volume_centroid(*mesh.Topology), S, P)
        else:
            vertebrae[m.group(2)] = stem

    def level_number(name):
        return int(name[1:])

    positions = {}            # name -> (s, how)
    for name in sorted(vertebrae, key=level_number):
        n = level_number(name)
        above, below = "T%d-T%d" % (n - 1, n), "T%d-T%d" % (n, n + 1)
        if above not in disc_s or below not in disc_s:
            raise SystemExit("no disc on both sides of %s (have %s)" % (name, ", ".join(sorted(disc_s))))
        positions[name] = (0.5 * (disc_s[above] + disc_s[below]), "body between discs %s and %s" % (above, below))
    for name in sorted(disc_s, key=lambda d: level_number(d.split("-")[0])):
        positions[name + "_disc"] = (disc_s[name], "disc centroid")

    rows = []
    for name, (s, how) in positions.items():
        z = {side: channel_z(corridor["sides"][side]["stations"], s, S, P, T) for side in ("dorsal", "ventral")}
        rows.append((name, s, how, z))

    out = os.path.relpath(anatomy.data_file(OUT_NAME), anatomy.REPO)
    lines = ["# Vertebral levels of the %s, for the Lead Designer: the z a dorsal (`levels`)" % anatomy.LABEL,
             "# or ventral (`ventral_levels`) lead's contact array is centred at to sit at that level.",
             "# MEASURED by src/freecad/measure_levels.py from this set's labels.json, centreline and",
             "# epidural_corridor.json -- regenerate it, do not edit it. It replaces lead_defaults.yaml's",
             "# levels for this set (build_lead_config.parse_defaults_file). Names are the paper's:",
             "# RADO's three vertebrae are T9-T11. s is the arc length along the cord, from its caudal end.",
             "levels:"]
    lines += ["  %s: %.2f%s# s %.1f mm, %s" % (name, z["dorsal"], " " * max(1, 14 - len(name) - len("%.2f" % z["dorsal"])), s, how)
              for name, s, how, z in rows]
    lines += ["", "ventral_levels:"]
    lines += ["  %s: %.2f" % (name, z["ventral"]) for name, s, how, z in rows]
    os.makedirs(anatomy.DATA_DIR, exist_ok=True)
    open(anatomy.data_file(OUT_NAME), "w").write("\n".join(lines) + "\n")
    sys.stdout.write("\n".join(lines) + "\n\nwrote %s\n" % out)


def run_as_freecadcmd_script():
    """True when a FreeCAD interpreter was handed THIS file to run (measure_corridor.py's guard)."""
    if len(sys.argv) < 2:
        return False
    if not os.path.basename(sys.argv[0]).lower().startswith("freecad"):
        return False
    return os.path.abspath(sys.argv[1]) == os.path.abspath(__file__)


if __name__ == "__main__":
    main()
elif run_as_freecadcmd_script():
    main()
