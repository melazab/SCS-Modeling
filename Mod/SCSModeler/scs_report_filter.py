"""Temporary Report View filter suppressing repetitive mesh-defect load warnings.

Exact conformal boolean STLs can contain sub-micron sliver triangles that trigger
FreeCAD's Mesh::MeshKernel float32 weld check ("The mesh data structure has some
defects") dozens of times whenever an .FCStd model opens, even though every STL
is watertight and 0-non-manifold.

This is a deliberate UI workaround until upstream conformal STLs drop sub-micron
degenerate triangles prior to .FCStd import. Toggle off at any time by setting
User parameter:BaseApp/Preferences/Mod/SCSModeling -> SuppressMeshDefectWarnings
to False.
"""

SUPPRESSED_SUBSTRINGS = (
    "The mesh data structure has some defects",
)

_installed = False
_filtering = False
_handler_ref = None


def _qt_modules():
    try:
        from PySide import QtCore, QtGui, QtWidgets
        return QtCore, QtGui, QtWidgets
    except ImportError:
        try:
            from PySide6 import QtCore, QtGui, QtWidgets
            return QtCore, QtGui, QtWidgets
        except ImportError:
            from PySide2 import QtCore, QtGui, QtWidgets
            return QtCore, QtGui, QtWidgets


def _enabled():
    try:
        import FreeCAD
        prefs = FreeCAD.ParamGet("User parameter:BaseApp/Preferences/Mod/SCSModeling")
        return bool(prefs.GetBool("SuppressMeshDefectWarnings", True))
    except Exception:
        return True


def _scrub_report_view(rv):
    global _filtering
    if _filtering or rv is None or not _enabled():
        return 0
    _filtering = True
    removed = 0
    try:
        _, QtGui, _ = _qt_modules()
        doc = rv.document()
        if doc is None:
            return 0
        # Walk backwards so deleting a block never invalidates earlier block positions.
        block = doc.lastBlock()
        matches = []
        while block.isValid():
            text = block.text()
            if any(sub in text for sub in SUPPRESSED_SUBSTRINGS):
                matches.append(block)
            block = block.previous()
        if not matches:
            return 0
        cursor = QtGui.QTextCursor(doc)
        cursor.beginEditBlock()
        try:
            for blk in matches:
                cursor.setPosition(blk.position())
                if blk.next().isValid():
                    cursor.setPosition(blk.next().position(), QtGui.QTextCursor.KeepAnchor)
                elif blk.previous().isValid():
                    cursor.setPosition(blk.position() - 1)
                    cursor.setPosition(blk.position() + blk.length() - 1, QtGui.QTextCursor.KeepAnchor)
                else:
                    cursor.select(QtGui.QTextCursor.BlockUnderCursor)
                cursor.removeSelectedText()
                removed += 1
        finally:
            cursor.endEditBlock()
    finally:
        _filtering = False
    return removed


def _attach():
    global _installed, _handler_ref
    if _installed:
        return True
    try:
        import FreeCAD
        if not getattr(FreeCAD, "GuiUp", False):
            return False
        import FreeCADGui
        _, _, QtWidgets = _qt_modules()
        mw = FreeCADGui.getMainWindow()
        if mw is None:
            return False
        rv = mw.findChild(QtWidgets.QTextEdit, "Report view")
        if rv is None:
            return False
        _scrub_report_view(rv)

        def _on_changed():
            _scrub_report_view(rv)

        _handler_ref = _on_changed
        rv.document().contentsChanged.connect(_on_changed)
        _installed = True
        return True
    except Exception:
        return False


def install():
    """Install the Report View filter once the FreeCAD main window is ready."""
    if _attach():
        return
    try:
        QtCore, _, _ = _qt_modules()
        QtCore.QTimer.singleShot(0, _attach)
        QtCore.QTimer.singleShot(1000, _attach)
    except Exception:
        pass
