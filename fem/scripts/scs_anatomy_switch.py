"""Switch FreeCAD's active anatomy set live without restarting.

FreeCAD started with a document picks that document's anatomy set at startup
(scs_bootstrap). Switching later -- either from the SCS Modeler toolbar or by
opening/activating a document that declares a different anatomy family --
reloads config.py, anatomy.py, and loaded downstream lead/FEM helper modules
in place, tears down anatomy-bound SCS dock panels (stopping any live
mesh_cost_server child process cleanly), and optionally opens or activates
that set's default .FCStd model document.

relaunch_command() is retained for backward compatibility with callers/tests.
"""
import importlib
import os
import subprocess
import sys

_observer = None
# Wait (up to two minutes) until this FreeCAD has exited -- a zombie counts as exited -- then start the new one.
RELAUNCH = ('alive() { [ -d /proc/$SCS_PARENT ] && ! grep -qs "^State:[[:space:]]*Z" /proc/$SCS_PARENT/status; }; '
            'i=0; while alive && [ $i -lt 600 ]; do sleep 0.2; i=$((i+1)); done; alive || exec "$@"')

ANATOMY_DOCKS = (
    "SCS_MeshGeneratorDock",
    "SCS_PotentialVisualizerDock",
    "SCS_LeadDesignerDock",
    "SCS_CrossSectionViewerDock",
    "SCS_TractVisualizerDock",
)

# Order matters: config and anatomy must reload before modules that read their
# attributes at import time. scs_montage_feature is intentionally NOT reloaded
# because open App::FeaturePython proxies hold references to its classes.
_RELOAD_ORDER = (
    "config",
    "anatomy",
    "build_lead_config",
    "measure_corridor",
    "measure_foramen",
    "measure_levels",
    "rado_drg_lead",
    "scs_montage",
)


def session_set():
    config = sys.modules.get('config')
    if config is not None:
        return config.GEOMETRY
    import geometry_sets
    return geometry_sets.selected()


def mismatch(doc):
    """(declared set, session set) when the document needs another anatomy family, else None."""
    import geometry_sets as GS
    want, have = GS.declared(doc), session_set()
    if not want or want not in GS.SETS or GS.SETS[want]['family'] == GS.SETS[have]['family']:
        return None
    return want, have


def relaunch_command(path, want, argv=None, pid=None):
    """(argv, env) of the helper that starts FreeCAD on `path` with SCS_GEOMETRY=`want` once this one has exited
    (it gives up after two minutes, e.g. when the quit was cancelled)."""
    argv = sys.argv if argv is None else argv
    keep = [a for a in argv[1:] if a == '--single-instance']
    env = dict(os.environ, SCS_GEOMETRY=want, SCS_PARENT=str(os.getpid() if pid is None else pid))
    return ['sh', '-c', RELAUNCH, 'scs-relaunch', argv[0]] + keep + [path], env


def _qt_widgets():
    try:
        from PySide import QtWidgets
        return QtWidgets
    except ImportError:
        try:
            from PySide6 import QtWidgets
            return QtWidgets
        except ImportError:
            from PySide2 import QtWidgets
            return QtWidgets


def active_busy_reason():
    """Return a user-facing reason if an open SCS panel has an uninterruptible local job running, else None."""
    try:
        import FreeCAD
        if not getattr(FreeCAD, "GuiUp", False):
            return None
        import FreeCADGui
        QtWidgets = _qt_widgets()
        mw = FreeCADGui.getMainWindow()
        if mw is None:
            return None
    except Exception:
        return None

    mesh_dock = mw.findChild(QtWidgets.QDockWidget, "SCS_MeshGeneratorDock")
    if mesh_dock is not None and mesh_dock.widget() is not None:
        panels = getattr(mesh_dock.widget(), "panels", {}) or {}
        for panel in panels.values():
            runner = getattr(panel, "mesh_runner", None)
            if runner is not None and runner.is_running():
                # Cluster/job-service-owned jobs survive dock teardown; unowned local runs do not.
                try:
                    import scs_job_service
                    if not scs_job_service.service().owns(runner):
                        return "A local mesh build is currently running in SCS Mesh Generator."
                except Exception:
                    return "A mesh build is currently running in SCS Mesh Generator."

    viz_dock = mw.findChild(QtWidgets.QDockWidget, "SCS_PotentialVisualizerDock")
    if viz_dock is not None and viz_dock.widget() is not None:
        w = viz_dock.widget()
        if hasattr(w, "busy") and w.busy():
            return "A FEM solve is currently running in SCS Potential Visualizer."

    return None


def teardown_anatomy_docks():
    """Close and cleanly tear down open anatomy-bound SCS dock panels (stopping cost servers and observers)."""
    try:
        import FreeCAD
        if not getattr(FreeCAD, "GuiUp", False):
            return []
        import FreeCADGui
        QtWidgets = _qt_widgets()
        mw = FreeCADGui.getMainWindow()
        if mw is None:
            return []
    except Exception:
        return []

    closed = []
    for name in ANATOMY_DOCKS:
        dock = mw.findChild(QtWidgets.QDockWidget, name)
        if dock is None:
            continue
        w = dock.widget()
        if w is not None:
            for hook in ("on_dock_closing", "shutdown"):
                fn = getattr(w, hook, None)
                if callable(fn):
                    try:
                        fn()
                    except Exception:
                        pass
                    break
            dock.setWidget(None)
            w.deleteLater()
        dock.close()
        mw.removeDockWidget(dock)
        dock.deleteLater()
        closed.append(name)
    return closed


def reload_anatomy_modules(chosen):
    """Update SCS_GEOMETRY and reload config/anatomy/helper modules in place."""
    import geometry_sets as GS

    if chosen not in GS.SETS:
        raise ValueError("Unknown anatomy set %r (known: %s)" % (chosen, ", ".join(GS.SETS)))
    if not os.path.isdir(GS.path(chosen, "stl")):
        raise FileNotFoundError(GS.missing_message(chosen))

    had_env = "SCS_GEOMETRY" in os.environ
    prev_env = os.environ.get("SCS_GEOMETRY")
    os.environ["SCS_GEOMETRY"] = chosen

    # Clear cached field archives before reloading scs_montage.
    montage = sys.modules.get("scs_montage")
    if montage is not None and hasattr(montage, "_CACHE"):
        try:
            for _f, archive, _t in list(montage._CACHE.values()):
                if hasattr(archive, "close"):
                    archive.close()
            montage._CACHE.clear()
        except Exception:
            pass

    reloaded = []
    try:
        for mod_name in _RELOAD_ORDER:
            mod = sys.modules.get(mod_name)
            if mod is not None:
                importlib.reload(mod)
                reloaded.append(mod_name)
    except Exception:
        if had_env:
            os.environ["SCS_GEOMETRY"] = prev_env
        else:
            os.environ.pop("SCS_GEOMETRY", None)
        raise

    # Refresh scs_montage_feature's tissue table in place without replacing FeaturePython proxy classes.
    feat = sys.modules.get("scs_montage_feature")
    montage = sys.modules.get("scs_montage")
    if feat is not None and montage is not None and hasattr(feat, "PIPE_NAMES") and hasattr(montage, "TISSUES"):
        for t in montage.TISSUES:
            feat.PIPE_NAMES.setdefault(t, "SCS_%s_PotentialField" % t)

    # Persist preference for future FreeCAD GUI sessions.
    try:
        import FreeCAD
        if getattr(FreeCAD, "GuiUp", False):
            prefs = FreeCAD.ParamGet("User parameter:BaseApp/Preferences/Mod/SCSModeling")
            prefs.SetString("AnatomySet", chosen)
    except Exception:
        pass

    return reloaded


def open_or_activate_document(path):
    """Activate an already-open document matching `path`, or open it in FreeCAD."""
    if not path or not os.path.isfile(path):
        return None
    import FreeCAD
    target = os.path.realpath(path)
    for doc in FreeCAD.listDocuments().values():
        fn = getattr(doc, "FileName", "")
        if fn and os.path.realpath(fn) == target:
            FreeCAD.setActiveDocument(doc.Name)
            if getattr(FreeCAD, "GuiUp", False):
                import FreeCADGui
                FreeCADGui.ActiveDocument = FreeCADGui.getDocument(doc.Name)
            return doc
    return FreeCAD.openDocument(path)


def switch_live(chosen, open_document=False):
    """Switch the running FreeCAD session to `chosen` without restarting.

    Returns (chosen, opened_doc_path_or_None).
    """
    import geometry_sets as GS

    if chosen not in GS.SETS:
        raise ValueError("Unknown anatomy set %r" % (chosen,))
    if not os.path.isdir(GS.path(chosen, "stl")):
        raise FileNotFoundError(GS.missing_message(chosen))

    busy = active_busy_reason()
    if busy:
        raise RuntimeError(busy + " Stop or wait for it before switching anatomy sets.")

    closed = teardown_anatomy_docks()
    reload_anatomy_modules(chosen)

    if _observer is not None:
        _observer.asked.clear()

    try:
        import FreeCAD
        note = " (closed %d open SCS panel%s)" % (len(closed), "" if len(closed) == 1 else "s") if closed else ""
        FreeCAD.Console.PrintMessage(
            "SCS: switched anatomy set to %s -- %s%s\n"
            % (chosen, GS.SETS[chosen]["label"], note)
        )
    except Exception:
        pass

    opened = None
    if open_document:
        doc_path = GS.default_document(chosen) if open_document is True else str(open_document)
        if doc_path and os.path.isfile(doc_path):
            doc = open_or_activate_document(doc_path)
            if doc is not None:
                opened = doc_path
    return chosen, opened


def ask(name):
    import FreeCAD
    import FreeCADGui
    import geometry_sets as GS
    QtWidgets = _qt_widgets()
    doc = FreeCAD.listDocuments().get(name)
    found = mismatch(doc) if doc is not None else None
    if not found:
        return
    want, have = found
    mw = FreeCADGui.getMainWindow()
    title = 'Switch Anatomy Set'
    if not os.path.isdir(GS.path(want, 'stl')):
        QtWidgets.QMessageBox.warning(mw, title, GS.missing_message(want))
        return
    text = (
        '%s uses the %s, while this session is currently set to the %s.\n\n'
        'Switch this FreeCAD session to the %s now? '
        '(No restart required; open SCS tool panels will refresh.)'
        % (doc.Label, GS.SETS[want]['label'], GS.SETS[have]['label'], GS.SETS[want]['label'])
    )
    if QtWidgets.QMessageBox.question(
        mw, title, text,
        QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
        QtWidgets.QMessageBox.Yes,
    ) != QtWidgets.QMessageBox.Yes:
        return
    try:
        switch_live(want, open_document=False)
    except Exception as exc:
        QtWidgets.QMessageBox.warning(mw, title, str(exc))


class AnatomyObserver:
    """Checks opened/activated documents against the active anatomy set and offers a live switch."""

    def __init__(self):
        self.asked = set()

    def slotActivateDocument(self, doc):
        try:
            import geometry_sets
            # The first activation comes before the document's properties are read; only a declaration seen counts.
            if doc.Name in self.asked or not geometry_sets.declared(doc):
                return
            self.asked.add(doc.Name)
            if mismatch(doc):
                from PySide import QtCore
                QtCore.QTimer.singleShot(0, lambda n=doc.Name: ask(n))     # not inside FreeCAD's own signal
        except Exception as exc:
            import FreeCAD
            FreeCAD.Console.PrintWarning('SCS: anatomy set check failed: %s\n' % exc)

    def slotDeletedDocument(self, doc):
        self.asked.discard(doc.Name)


def install():
    global _observer
    import FreeCAD
    if _observer is None and FreeCAD.GuiUp:
        _observer = AnatomyObserver()
        FreeCAD.addDocumentObserver(_observer)
