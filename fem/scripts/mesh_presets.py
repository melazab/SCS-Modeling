"""Starting mesh settings for the FreeCAD panels.

PILOT_FINE is what the 10/23-10/24 pilot meshes used (lead runs 3a3f7162,
dorsal, and c7ff997a, ventral; their params.json): every near size 0.1 mm
except bone and discs at 0.5 mm, H_MIN 0.1, H_MAX 0.5, the whole model (no
crop). The lead-spacing study (studies/lead_spacing/study.json) meshes every
set with it, so the two-lead sets compare with the single-lead pilots.

The Mesh Generator starts from it when a document has no mesh settings of its
own, and the Potential Visualizer falls back to it. It is deliberately NOT
build_mesh.DEFAULT_PARAMS: build_mesh.py is in the provenance signature
(artifacts.model_signature), so changing its defaults would make every
existing mesh and solution stale. Scripts that call build_mesh directly keep
build_mesh.DEFAULT_PARAMS.

Plateau and growth per region are build_mesh.DEFAULT_PARAMS' own; only the
near sizes, the clamps and the crop differ.
"""
import copy

PILOT_FINE = dict(
    H_MIN=0.10,
    H_MAX=0.50,
    FIELDS=[
        # (name, h_near, plateau_mm, growth), as in build_mesh.DEFAULT_PARAMS
        ["dura",   0.10, 0.40, 1.0],
        ["lead",   0.10, 0.80, 0.8],
        ["white",  0.10, 1.00, 0.6],
        ["canal",  0.10, 1.00, 0.5],
        ["fine",   0.10, 0.20, 0.8],
        ["coarse", 0.50, 0.50, 1.0],
    ],
    GRID=0.25,
    MARGIN=1.0,
    CROP_MM=0.0,
)


def panel_defaults():
    """A fresh copy of PILOT_FINE (callers may edit it)."""
    return copy.deepcopy(PILOT_FINE)
