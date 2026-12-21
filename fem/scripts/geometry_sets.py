"""The anatomy sets: which STLs the FEM pipeline meshes and the lead tools measure.

ONE FreeCAD SESSION WORKS ON ONE SET:

    rado_up4_conformal       (default) the extended T6-T12 model, fused and overlap-free
                             (src/extend/extend_rado.py, then src/extend/conform.py)
    rado                     RADO's own T10-T12 STLs in STL_files/, shipped with the repository
    normal_t6_t11_conformal  the normal T6-T11 rebuild (src/extend/build_normal_set.sh)

A model document DECLARES the set it shows, in its own metadata: the document's Meta map holds META_KEY = the set's
name (src/extend/load_conformal.FCMacro writes it). Opening such a document is enough -- double-click it, or
`freecad NBF_RADO-SCS_model.FCStd` -- because the SCS add-on (fem/freecad_startup) reads the declaration from the
file before any document is open and selects that set (select_for_files). SCS_GEOMETRY set in the environment wins.

The set cannot change mid-session: config.py is imported when FreeCAD starts (the add-on loads the montage feature,
which imports it), and the macros, the cost server and the mesh workers all keep what it derives. A document that
declares a set of another family than the session's is refused by the macros (document_mismatch), with what to do.
A document that declares nothing -- a scratch document, or one older than the declaration -- is not checked.

Per set:
    label        how the panels name it
    stl          the fused set config.py classifies and the mesher meshes
    centreline   the cord centreline: the white-matter fiber direction (config.FIBRE_CENTRELINE) and the cord frame
    lead_set     the name src/freecad/anatomy.py reports to the lead tools
    lead_bodies  the separate bodies the lead tools measure (ganglia and foraminal blocks are merged in the fused set)
    lead_data    where the lead tools keep this set's measured corridors and level table
    drg_leads    whether a DRG lead can be placed: RADO's DRG lead is carried from RADO's own ganglion to the target
                 by the extended model's exact level step, which holds only for RADO's geometry and its copies
    atlas        the PAM50 tract atlas built on this set's cord (SCS Tract visualizer), or None
    family       sets sharing one anatomy and its coordinates (RADO's own STLs are the middle of the extended model),
                 so a document of one may be used with any of them
    build        how to build the set when it is missing

The registry is deliberately NOT part of the model signature (artifacts.model_signature). The files a set resolves to
are hashed, so adding a set here never invalidates another set's meshes or solutions.
"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT = "rado_up4_conformal"
META_KEY = "SCS_GEOMETRY"          # in a FreeCAD document's Meta map: the set the document shows

SETS = {
    "rado_up4_conformal": dict(
        label="fused T6-T12 set (rado_up4_conformal)",
        stl="fem/out/geometry/rado_up4_conformal",
        centreline="fem/out/geometry/rado_up4/centreline.json",
        lead_set="rado_up4", lead_bodies="fem/out/geometry/rado_up4", lead_data="src/freecad",
        drg_leads=True, atlas="fem/out/atlas", family="extended",
        build="src/extend/extend_rado.py, then src/extend/conform.py (src/extend/README.md)"),
    "rado": dict(
        label="RADO's own T10-T12 STLs (STL_files)",
        stl="STL_files",
        centreline="fem/out/geometry/rado_up4/centreline.json",
        lead_set="rado", lead_bodies="STL_files", lead_data="src/freecad",
        drg_leads=True, atlas="fem/out/atlas", family="extended",
        build=None),
    "normal_t6_t11_conformal": dict(
        label="normal T6-T11 set (normal_t6_t11_conformal)",
        stl="fem/out/geometry/normal_t6_t11_conformal",
        centreline="fem/out/geometry/normal_t6_t11_conformal/centreline.json",
        lead_set="normal_t6_t11", lead_bodies="fem/out/geometry/normal_t6_t11_assembled",
        lead_data="src/freecad/sets/normal_t6_t11",
        drg_leads=False, atlas="fem/out/atlas_normal", family="normal",
        build="src/extend/build_normal_set.sh"),
}

# Default FreeCAD model document per anatomy set (relative to ROOT). Kept outside
# SETS so callers validating SETS's schema are unaffected.
DEFAULT_DOCUMENTS = {
    "normal_t6_t11_conformal": "NBF_RADO-SCS_model.FCStd",
    "rado_up4_conformal": "NBF_RADO-SCS_extended.FCStd",
    "rado": "NBF_RADO-SCS.FCStd",
}


def default_document(name):
    """Absolute path to a set's default .FCStd document if present on disk, else None."""
    rel = DEFAULT_DOCUMENTS.get(name)
    if not rel:
        return None
    full = os.path.join(ROOT, rel)
    return full if os.path.isfile(full) else None


def selected(environ=None):
    """The set this process works on: SCS_GEOMETRY, or the default."""
    environ = os.environ if environ is None else environ
    name = environ.get("SCS_GEOMETRY", DEFAULT)
    if name not in SETS:
        raise ValueError("SCS_GEOMETRY=%r is not one of %s" % (name, ", ".join(SETS)))
    return name


def path(name, key):
    """Absolute path of one of a set's directories or files, or None when the set has none."""
    rel = SETS[name][key]
    return os.path.join(ROOT, rel) if rel else None


def missing_message(name):
    """Why a set's STLs are not there, and how to get them."""
    rec = SETS[name]
    how = ("Build it with %s" % rec["build"]) if rec["build"] else "It ships with the repository"
    return ("anatomy set %r is not built (%s missing). %s, or set SCS_GEOMETRY=rado for RADO's own STLs."
            % (name, path(name, "stl"), how))


def declared(doc):
    """The set an open FreeCAD document declares in its Meta map, or None."""
    meta = getattr(doc, "Meta", None) or {}
    return meta.get(META_KEY) or None


def declared_in_file(fcstd):
    """The set a saved .FCStd declares, read from the Document.xml in its zip without FreeCAD and without loading
    the document (the add-on asks before any document is open). None if it declares none or cannot be read."""
    import xml.etree.ElementTree as ET
    import zipfile
    try:
        with zipfile.ZipFile(fcstd) as z:
            root = ET.fromstring(z.read("Document.xml"))
    except (OSError, KeyError, zipfile.BadZipFile, ET.ParseError):
        return None
    props = root.find("Properties")          # the document's own; each object's are under ObjectData
    for prop in (props if props is not None else []):
        if prop.get("name") == "Meta":
            for item in prop.iter("Item"):
                if item.get("key") == META_KEY:
                    return item.get("value") or None
    return None


def select_for_files(paths, environ=None):
    """When FreeCAD starts with documents to open, select the set they declare (SCS_GEOMETRY in `environ`), unless
    SCS_GEOMETRY is already set. Returns (set or None, what happened, for the console)."""
    environ = os.environ if environ is None else environ
    found = {}
    for p in paths:
        if str(p).lower().endswith(".fcstd") and os.path.isfile(p):
            name = declared_in_file(p)
            if name:
                found[os.path.basename(p)] = name
    if not found:
        return None, ""
    names = sorted(set(found.values()))
    if "SCS_GEOMETRY" in environ:
        return None, "SCS_GEOMETRY=%s is set, so it is used (the documents declare %s)" % (
            environ["SCS_GEOMETRY"], ", ".join(names))
    unknown = [n for n in names if n not in SETS]
    if unknown:
        return None, "documents declare an unknown anatomy set %s; using %s" % (", ".join(unknown), DEFAULT)
    if len(names) > 1:
        return None, "documents declare different anatomy sets (%s); using %s" % (
            ", ".join("%s: %s" % kv for kv in sorted(found.items())), DEFAULT)
    environ["SCS_GEOMETRY"] = names[0]
    return names[0], "declared by %s" % ", ".join(sorted(found))


def document_mismatch(doc, geometry=None):
    """None when the document may be used in this session; otherwise why not and what to do.

    Judged only by what the document declares (declared): a document that declares nothing is not checked."""
    geometry = geometry or selected()
    shows = declared(doc)
    if shows is None:
        return None
    label = getattr(doc, "Label", "") or getattr(doc, "Name", "") or "this document"
    if shows not in SETS:
        return ("This document (%s) declares an anatomy set %r that this repository does not know (%s=%s in its "
                "Meta); known: %s." % (label, shows, META_KEY, shows, ", ".join(SETS)))
    if SETS[shows]["family"] == SETS[geometry]["family"]:
        return None
    return ("This document (%s) declares the %s, but this FreeCAD session reads the %s from disk, so a lead placed, "
            "meshed or solved here would sit in the other anatomy. Quit FreeCAD and open the document on its own "
            "(double-click it, or `freecad <file>` with SCS_GEOMETRY unset): FreeCAD then starts on the set it "
            "declares." % (label, SETS[shows]["label"], SETS[geometry]["label"]))
