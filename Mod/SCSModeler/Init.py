"""SCSModeler FreeCAD workbench startup (headless and GUI).

Resolves the SCS-Modeling repository root, configures sys.path and
SCS_MODELING_REPO, and delegates anatomy-set selection and FeaturePython
registration to fem/freecad_startup/scs_bootstrap.py.
"""
import os
import sys


def _initialize():
    # FreeCAD may execute Init.py with __file__ pointing at its own loader,
    # whereas an imported module in Mod/SCSModeler always has its real path.
    try:
        import scs_commands
        wb_dir = os.path.dirname(os.path.realpath(scs_commands.__file__))
    except Exception:
        wb_dir = os.path.dirname(os.path.realpath(__file__))
    repo = os.environ.get("SCS_MODELING_REPO") or os.path.dirname(
        os.path.dirname(wb_dir)
    )
    os.environ.setdefault("SCS_MODELING_REPO", repo)

    if wb_dir not in sys.path:
        sys.path.insert(0, wb_dir)
    for rel in (("fem", "scripts"), ("fem", "freecad_startup"), ("src", "freecad")):
        path = os.path.join(repo, *rel)
        if path not in sys.path:
            sys.path.insert(0, path)

    import scs_bootstrap

    if "scs_montage_feature" not in sys.modules:
        scs_bootstrap.initialize()


_initialize()
del _initialize
