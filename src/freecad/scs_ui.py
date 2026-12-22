"""Shared widgets and visual helpers for the SCS panels, so they look and behave alike.

The rules they implement:

* One piece of state, one control. A thing that is either in the document or
  not gets a single checkable button whose text says the state ("Show tracts"
  / "Tracts shown"), green while on, never a Show button beside a Clear button.
* Theme-proof: the off state is painted from the widget's own palette and the
  on state paints its own green and white, so both read on FreeCAD's light and
  dark stylesheets.
* Explanations go in tooltips; the panel itself carries one subtle gray hint line.
* Mutually exclusive choices are a segmented row of buttons, not a combo box
  hiding two options.

Import from a macro with the repo's src/freecad on sys.path.
"""
try:
    from PySide import QtCore, QtGui, QtWidgets
except ImportError:                                     # pragma: no cover
    try:
        from PySide6 import QtCore, QtGui, QtWidgets
    except ImportError:
        from PySide2 import QtCore, QtGui, QtWidgets

# A mid green dark enough for white text to clear 4.5:1 (lead_designer's).
ON_BG, ON_HOVER, ON_BORDER, ON_FG = "#2e7d32", "#388e3c", "#1b5e20", "#ffffff"
WARN_FG = "#c62828"


def _palette(widget):
    pal = widget.palette()
    col = lambda role: pal.color(role).name()
    return (col(QtGui.QPalette.Button), col(QtGui.QPalette.ButtonText), col(QtGui.QPalette.Mid),
            col(QtGui.QPalette.Midlight), col(QtGui.QPalette.Dark))


def toggle_style(widget, radius=4, padding="5px 10px"):
    face, text, edge, lit, off = _palette(widget)
    return ("""
        QPushButton { background: %s; color: %s; border: 1px solid %s;
                      border-radius: %dpx; padding: %s; }
        QPushButton:hover { background: %s; }
        QPushButton:pressed { background: %s; }
        QPushButton:disabled { color: %s; }
        QPushButton:checked { background: %s; color: %s; border: 1px solid %s; font-weight: 600; }
        QPushButton:checked:hover { background: %s; }
        QPushButton:checked:pressed { background: %s; }
    """ % (face, text, edge, radius, padding, lit, edge, off,
           ON_BG, ON_FG, ON_BORDER, ON_HOVER, ON_BORDER))


# The action a panel exists for (Generate mesh, Solve, Plot field, Check fit):
# filled so it reads as a primary button at a glance. Blue, distinct from the
# toggles' green; red while it would abort.
ACT_BG, ACT_HOVER, ACT_BORDER = "#1565c0", "#1976d2", "#0d47a1"
STOP_BG, STOP_HOVER, STOP_BORDER = "#c62828", "#d32f2f", "#8e0000"


def action_style(widget, stop=False):
    _face, _text, _edge, _lit, off = _palette(widget)
    bg, hover, border = (STOP_BG, STOP_HOVER, STOP_BORDER) if stop else (ACT_BG, ACT_HOVER, ACT_BORDER)
    return ("QPushButton { background: %s; color: #ffffff; border: 1px solid %s; border-radius: 4px;"
            " padding: 5px 12px; font-weight: 600; }"
            " QPushButton:hover { background: %s; }"
            " QPushButton:pressed { background: %s; }"
            " QPushButton:disabled { background: transparent; color: %s; border: 1px solid %s; }"
            % (bg, border, hover, border, off, off))


def subtle_button_style(widget, radius=4, padding="3px 9px"):
    """Theme-safe compact styling for secondary buttons (Align view, Only, bulk actions)."""
    face, text, edge, lit, off = _palette(widget)
    return ("""
        QPushButton { background: %s; color: %s; border: 1px solid %s;
                      border-radius: %dpx; padding: %s; }
        QPushButton:hover { background: %s; }
        QPushButton:pressed { background: %s; }
        QPushButton:disabled { color: %s; }
    """ % (face, text, edge, radius, padding, lit, edge, off))


class StateToggle(QtWidgets.QPushButton):
    """A checkable button naming its state: off_text while off, on_text (bold,
    green) while on. set_state() changes it without firing toggled, for
    syncing to the document."""

    def __init__(self, off_text, on_text, tooltip="", parent=None):
        super().__init__(off_text, parent)
        self.off_text, self.on_text = off_text, on_text
        self.setCheckable(True)
        self.setMinimumHeight(28)
        self.setCursor(QtCore.Qt.PointingHandCursor)
        self.setStyleSheet(toggle_style(self))
        self.setToolTip(tooltip)
        self.toggled.connect(self._relabel)

    def _relabel(self, on):
        self.setText(self.on_text if on else self.off_text)

    def set_state(self, on):
        if self.isChecked() != on:
            self.blockSignals(True)
            self.setChecked(on)
            self.blockSignals(False)
        self._relabel(on)


class Segmented(QtWidgets.QWidget):
    """Exclusive choice as seamlessly joined buttons. changed(int) fires with the index."""
    changed = QtCore.Signal(int)

    def __init__(self, labels, tooltips=None, parent=None):
        super().__init__(parent)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        self.group = QtWidgets.QButtonGroup(self)
        self.group.setExclusive(True)
        n = len(labels)
        for i, text in enumerate(labels):
            b = QtWidgets.QPushButton(text)
            b.setCheckable(True)
            b.setMinimumHeight(26)
            b.setCursor(QtCore.Qt.PointingHandCursor)
            left = 4 if i == 0 else 0
            right = 4 if i == n - 1 else 0
            face, fg, edge, lit, off = _palette(b)
            # Omit right border on non-final segments so adjacent buttons share one crisp 1px seam.
            right_border = ("1px solid %s" % edge) if i == n - 1 else "none"
            b.setStyleSheet("""
                QPushButton {
                    background: %s; color: %s;
                    border: 1px solid %s; border-right: %s;
                    border-top-left-radius: %dpx; border-bottom-left-radius: %dpx;
                    border-top-right-radius: %dpx; border-bottom-right-radius: %dpx;
                    padding: 3px 10px;
                }
                QPushButton:hover { background: %s; }
                QPushButton:disabled { color: %s; }
                QPushButton:checked {
                    background: %s; color: %s;
                    border: 1px solid %s; font-weight: 600;
                }
                QPushButton:checked:hover { background: %s; }
            """ % (face, fg, edge, right_border, left, left, right, right,
                   lit, off, ON_BG, ON_FG, ON_BORDER, ON_HOVER))
            if tooltips:
                b.setToolTip(tooltips[i])
            self.group.addButton(b, i)
            lay.addWidget(b, 1)
        self.group.button(0).setChecked(True)
        self.group.idClicked.connect(self.changed.emit) if hasattr(self.group, "idClicked") \
            else self.group.buttonClicked[int].connect(self.changed.emit)

    def index(self):
        return self.group.checkedId()

    def set_index(self, i):
        self.group.button(i).setChecked(True)


def dock_margins(layout, margin=8, spacing=6):
    """Apply consistent spacing and margins across SCS dock panels."""
    layout.setContentsMargins(margin, margin, margin, margin)
    layout.setSpacing(spacing)


def divider(parent=None):
    """A subtle horizontal hairline separating logical control groups."""
    line = QtWidgets.QFrame(parent)
    line.setFrameShape(QtWidgets.QFrame.HLine)
    line.setFrameShadow(QtWidgets.QFrame.Plain)
    line.setFixedHeight(1)
    line.setStyleSheet("background: rgba(128, 128, 128, 60); border: none;")
    return line


def style_table(table, row_height=22):
    """Apply clean, cohesive CAD table presentation (theme-safe)."""
    table.setAlternatingRowColors(True)
    table.setShowGrid(False)
    table.verticalHeader().setVisible(False)
    table.verticalHeader().setDefaultSectionSize(row_height)
    table.horizontalHeader().setHighlightSections(False)


def _to_qcolor(color):
    if isinstance(color, QtGui.QColor):
        return color
    if isinstance(color, str):
        return QtGui.QColor(color)
    r, g, b = color[:3]
    if max(r, g, b) <= 1.0:
        return QtGui.QColor(int(round(r * 255)), int(round(g * 255)), int(round(b * 255)))
    return QtGui.QColor(int(round(r)), int(round(g)), int(round(b)))


def color_pixmap(color, transparency=0.0, size=12):
    """Crisp rounded tissue color swatch with subtle border (reads on light and dark themes).

    Translucent materials show a subtle diagonal translucent split so glass-like
    shells (e.g., CSF, dura) are immediately distinguishable from opaque tissues.
    """
    pm = QtGui.QPixmap(size, size)
    pm.fill(QtCore.Qt.transparent)
    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.Antialiasing, True)
    qcol = _to_qcolor(color)
    rect = QtCore.QRectF(0.75, 0.75, size - 1.5, size - 1.5)
    if transparency and transparency > 0.05:
        # Subtle light/mid checker backing under translucent tint
        p.setPen(QtCore.Qt.NoPen)
        p.setBrush(QtGui.QColor(225, 225, 225))
        p.drawRoundedRect(rect, 2.5, 2.5)
        half = size / 2.0
        p.setBrush(QtGui.QColor(185, 185, 185))
        p.drawRect(QtCore.QRectF(0.75, 0.75, half - 0.75, half - 0.75))
        p.drawRect(QtCore.QRectF(half, half, half - 0.75, half - 0.75))
        tint = QtGui.QColor(qcol)
        tint.setAlphaF(max(0.28, 1.0 - min(float(transparency), 0.90) * 0.72))
        p.setBrush(tint)
        p.drawRoundedRect(rect, 2.5, 2.5)
    else:
        p.setPen(QtCore.Qt.NoPen)
        p.setBrush(qcol)
        p.drawRoundedRect(rect, 2.5, 2.5)
    p.setBrush(QtCore.Qt.NoBrush)
    p.setPen(QtGui.QPen(QtGui.QColor(60, 60, 60, 120), 1.0))
    p.drawRoundedRect(rect, 2.5, 2.5)
    p.end()
    return pm


def color_icon(color, transparency=0.0, size=12):
    """QIcon wrapper around color_pixmap for tables, trees, and checkboxes."""
    return QtGui.QIcon(color_pixmap(color, transparency=transparency, size=size))


def hint(text=""):
    """The panel's subtle gray status or hint line."""
    lab = QtWidgets.QLabel(text)
    lab.setWordWrap(True)
    lab.setStyleSheet("color: gray;")
    return lab


def swatch(hex_colour, size=12, transparency=0.0):
    lab = QtWidgets.QLabel()
    lab.setPixmap(color_pixmap(hex_colour, transparency=transparency, size=size))
    lab.setFixedSize(size, size)
    return lab


def attach_dock(mw, dock, area=QtCore.Qt.RightDockWidgetArea):
    """Attach a new SCS dock to `area`, tabifying cleanly with existing SCS docks
    there so multiple open panels share full height instead of squishing vertically."""
    peers = [
        d for d in mw.findChildren(QtWidgets.QDockWidget)
        if d is not dock
        and not d.isFloating()
        and mw.dockWidgetArea(d) == area
        and d.objectName().startswith("SCS_")
        and d.objectName().endswith("Dock")
    ]
    mw.addDockWidget(area, dock)
    if peers:
        target = next((d for d in peers if d.isVisible()), peers[0])
        mw.tabifyDockWidget(target, dock)


def doc_alive(name):
    """Is the document still open? Closing one leaves the panel's Python handle
    behind, and touching it raises ReferenceError (a panel's 1 s sync timer did,
    every second, after the model was closed)."""
    import FreeCAD
    return name in FreeCAD.listDocuments()


def close_dock(widget):
    """Close the dock a panel sits in."""
    d = widget.parentWidget()
    if isinstance(d, QtWidgets.QDockWidget):
        d.close()


class _DockCloseFilter(QtCore.QObject):
    """Call widget.shutdown() when a dock is closed via its titlebar X button."""

    def eventFilter(self, obj, event):
        if event.type() == QtCore.QEvent.Close and isinstance(obj, QtWidgets.QDockWidget):
            w = obj.widget()
            if w is not None and hasattr(w, "shutdown"):
                try:
                    w.shutdown()
                except Exception:
                    pass
        return False


def install_close_hook(dock):
    """Ensure closing `dock` stops its panel's timers cleanly (idempotent)."""
    if getattr(dock, "_scs_close_filter", None) is None:
        flt = _DockCloseFilter(dock)
        dock.installEventFilter(flt)
        dock._scs_close_filter = flt
