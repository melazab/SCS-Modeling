"""Which STL set the lead tools measure and check against.

The Lead Designer never reads anatomy from the open document: build_lead_config,
measure_corridor, measure_foramen and rado_drg_lead all load STL files from
disk by name. This module is the one place that says which directory, and where
the lead tools keep what they measured on it.

    rado_up4 (default)  fem/out/geometry/rado_up4, the extended T6-T12 model as
                        separate bodies -- the same bodies NBF_RADO-SCS.FCStd
                        shows, and the source of the fused set the FEM meshes
                        (fem/scripts/config.py). It keeps the per-foramen
                        blocks and ganglia a DRG lead is checked against, which
                        the fused set merges.
    rado                STL_files/, RADO's own T10-T12 bodies.
    normal_t6_t11       fem/out/geometry/normal_t6_t11_assembled, the normal
                        T6-T11 rebuild as separate bodies, before the partition
                        (src/extend/build_normal_set.sh). Its corridors and level
                        table are in src/freecad/sets/normal_t6_t11/.

It follows fem/scripts/config.py's switch, so the two cannot disagree: both read
SCS_GEOMETRY through fem/scripts/geometry_sets.py, which lists the sets. The
extended and normal sets are generated, not committed.
"""
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))


def _geometry_sets():
    """THIS checkout's fem/scripts/geometry_sets.py (pure Python, so it loads under freecadcmd).

    The copy config.py already imported is reused only when it is this same
    file: a FreeCAD whose SCS add-on points at another checkout has that
    checkout's copy loaded, and its paths would be the other checkout's."""
    path = os.path.join(REPO, "fem", "scripts", "geometry_sets.py")
    mod = sys.modules.get("geometry_sets")
    if mod is not None and os.path.realpath(getattr(mod, "__file__", "")) == os.path.realpath(path):
        return mod
    spec = importlib.util.spec_from_file_location("geometry_sets", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules.setdefault("geometry_sets", mod)
    return mod


GS = _geometry_sets()
GEOMETRY = GS.selected()                     # the SCS_GEOMETRY set this session works on
SETS = {rec["lead_set"]: GS.path(name, "lead_bodies") for name, rec in GS.SETS.items()}
NAME = GS.SETS[GEOMETRY]["lead_set"]
STL_DIR = SETS[NAME]
DATA_DIR = GS.path(GEOMETRY, "lead_data")    # corridors and levels measured on this set
LABEL = GS.SETS[GEOMETRY]["label"]
DRG_LEADS = GS.SETS[GEOMETRY]["drg_leads"]
PREFIX = "T8-10 - "


def data_file(name):
    """This set's copy of one of the lead tools' measured files (epidural_corridor.json, ...)."""
    return os.path.join(DATA_DIR, name)


def document_mismatch(doc):
    """None when the open document shows this session's anatomy (or names none); otherwise why it cannot be used."""
    return GS.document_mismatch(doc, GEOMETRY)


def require(stl_dir=None):
    stl_dir = stl_dir or STL_DIR
    if not os.path.isdir(stl_dir):
        build = GS.SETS[GEOMETRY]["build"]
        raise IOError("anatomy STL set missing: %s -- build it with %s, or set "
                      "SCS_GEOMETRY=rado for RADO's own STLs"
                      % (stl_dir, build or "fem/.venv/bin/python src/extend/extend_rado.py"))
    return stl_dir


def stl_name(stem, stl_dir=None):
    """Filename of RADO body `stem` in this set: "T8-10 - <stem>.STL", or the
    extended model's single continuous body "T8-10 - <stem>__extended_upN.STL"
    that replaces it. Exactly one must exist."""
    stl_dir = require(stl_dir)
    pat = re.compile(r"^%s%s(__extended_up\d+)?\.stl$" % (re.escape(PREFIX), re.escape(stem)), re.I)
    hits = sorted(f for f in os.listdir(stl_dir) if pat.match(f))
    if len(hits) != 1:
        raise IOError("%d files for %r in %s" % (len(hits), stem, stl_dir))
    return hits[0]


def names_matching(regex, stl_dir=None):
    """Sorted filenames in the set whose stem (prefix removed) matches."""
    stl_dir = require(stl_dir)
    pat = re.compile(regex)
    out = []
    for f in sorted(os.listdir(stl_dir)):
        if not f.lower().endswith(".stl") or not f.startswith(PREFIX):
            continue
        if pat.search(os.path.splitext(f)[0][len(PREFIX):]):
            out.append(f)
    return out


def level_copy(stem):
    """(source stem, k) for a level copy "<stem>__up<k>", else (stem, 0)."""
    m = re.match(r"^(.*)__up(\d+)$", stem)
    return (m.group(1), int(m.group(2))) if m else (stem, 0)


# RADO's top vertebra is T10 in disc naming (lead_defaults.yaml, "Vertebral
# levels"), so copy k sits at level T(10 - k); the template labels the copied
# ganglia "DRG L1 -- ganglion core [T9 level]" and so on.
TOP_LEVEL = 10


def level_of_copy(k):
    return "T%d" % (TOP_LEVEL - k)
