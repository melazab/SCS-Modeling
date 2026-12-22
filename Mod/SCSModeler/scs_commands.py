"""FreeCADGui commands for the SCSModeler workbench.

Safe to import in both headless (Init.py) and GUI (InitGui.py) sessions;
FreeCADGui and Qt imports are deferred until registration or activation.
"""
import os
import runpy


MODELING_COMMANDS = (
    "SCS_LeadDesigner",
    "SCS_MeshGenerator",
    "SCS_PotentialVisualizer",
    "SCS_JobManager",
)

INSPECT_COMMANDS = (
    "SCS_TissueVisibility",
    "SCS_CrossSectionViewer",
    "SCS_TractVisualizer",
    "SCS_SwitchAnatomy",
)


def workbench_dir():
    """Absolute path to Mod/SCSModeler/ following symlinks."""
    return os.path.dirname(os.path.realpath(__file__))


def repo_root():
    """Absolute path to the SCS-Modeling repository root."""
    return os.environ.get("SCS_MODELING_REPO") or os.path.dirname(
        os.path.dirname(workbench_dir())
    )


def icon_path(filename):
    """Absolute path to an icon under Mod/SCSModeler/resources/icons/."""
    return os.path.join(workbench_dir(), "resources", "icons", filename)


def macro_path(*rel_parts):
    """Absolute path to a macro file inside the repository."""
    return os.path.join(repo_root(), *rel_parts)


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


class _MacroCommand:
    """Base FreeCADGui command that executes a repository .FCMacro via runpy."""

    macro_rel = ()
    icon_file = ""
    menu_text = ""
    tooltip = ""

    def GetResources(self):
        return {
            "Pixmap": icon_path(self.icon_file),
            "MenuText": self.menu_text,
            "ToolTip": self.tooltip,
        }

    def IsActive(self):
        return True

    def Activated(self):
        import FreeCAD
        import FreeCADGui

        path = macro_path(*self.macro_rel)
        if not os.path.isfile(path):
            msg = "SCSModeler: macro not found at %s" % path
            FreeCAD.Console.PrintError(msg + "\n")
            QtWidgets = _qt_widgets()
            QtWidgets.QMessageBox.critical(
                FreeCADGui.getMainWindow(), self.menu_text, msg
            )
            return
        runpy.run_path(path, run_name="__main__")


class SCSLeadDesignerCommand(_MacroCommand):
    macro_rel = ("src", "freecad", "lead_designer.FCMacro")
    icon_file = "lead_designer.svg"
    menu_text = "Lead Designer"
    tooltip = "Design, check fit, and place SCS leads in the active document"


class SCSMeshGeneratorCommand(_MacroCommand):
    macro_rel = ("fem", "scripts", "SCS_Mesh_Generator.FCMacro")
    icon_file = "SCS_MeshGenerator.svg"
    menu_text = "Mesh Generator"
    tooltip = "Generate and inspect tetrahedral FEM meshes for the live lead"


class SCSPotentialVisualizerCommand(_MacroCommand):
    macro_rel = ("fem", "scripts", "SCS_Potential_Visualizer.FCMacro")
    icon_file = "SCS_PotentialVisualizer.svg"
    menu_text = "Potential Visualizer"
    tooltip = "Solve and visualize electrical potential fields for the live lead"


class SCSJobManagerCommand(_MacroCommand):
    macro_rel = ("fem", "scripts", "SCS_Job_Manager.FCMacro")
    icon_file = "SCS_JobManager.svg"
    menu_text = "Job Manager"
    tooltip = "Monitor and manage local and HPC meshing and FEM solve jobs"


class SCSTissueVisibilityCommand(_MacroCommand):
    macro_rel = ("src", "freecad", "tissue_visibility.FCMacro")
    icon_file = "tissue_visibility.svg"
    menu_text = "Tissue Visibility"
    tooltip = "Toggle visibility and isolate anatomical tissue groups"


class SCSCrossSectionViewerCommand(_MacroCommand):
    macro_rel = ("src", "freecad", "SCS_CrossSectionViewer.FCMacro")
    icon_file = "SCS_CrossSectionViewer.svg"
    menu_text = "Cross-Section Viewer"
    tooltip = "Inspect axial, sagittal, and coronal sections along the spinal cord"


class SCSTractVisualizerCommand(_MacroCommand):
    macro_rel = ("src", "freecad", "SCS_TractVisualizer.FCMacro")
    icon_file = "SCS_TractVisualizer.svg"
    menu_text = "Tract Visualizer"
    tooltip = "Display registered PAM50 white-matter tracts and fibers"


class SCSSwitchAnatomyCommand:
    """Prompt to select an anatomy geometry set and switch live without restarting FreeCAD."""

    def GetResources(self):
        return {
            "Pixmap": icon_path("SCS_SwitchAnatomy.svg"),
            "MenuText": "Switch Anatomy Set",
            "ToolTip": "Switch the active anatomy geometry set live (no restart required)",
        }

    def IsActive(self):
        return True

    def Activated(self):
        import FreeCADGui
        import geometry_sets as GS
        import scs_anatomy_switch
        import scs_ui

        QtWidgets = _qt_widgets()
        mw = FreeCADGui.getMainWindow()
        active = scs_anatomy_switch.session_set()
        keys = list(GS.SETS.keys())

        dlg = QtWidgets.QDialog(mw)
        dlg.setWindowTitle("Switch Anatomy Set")
        dlg.setMinimumWidth(460)
        layout = QtWidgets.QVBoxLayout(dlg)
        scs_ui.dock_margins(layout, margin=12, spacing=8)

        intro = QtWidgets.QLabel(
            "<b>Active anatomy set:</b> %s<br>"
            "<span style='color:gray;'>Select an anatomy geometry set for SCS tools. "
            "Switches live without restarting FreeCAD.</span>" % GS.SETS[active]["label"]
        )
        intro.setWordWrap(True)
        layout.addWidget(intro)
        layout.addWidget(scs_ui.divider(dlg))

        combo = QtWidgets.QComboBox(dlg)
        combo.setMinimumHeight(28)
        current_idx = 0
        for idx, key in enumerate(keys):
            label = GS.SETS[key]["label"]
            tags = []
            if key == active:
                tags.append("active")
                current_idx = idx
            if not os.path.isdir(GS.path(key, "stl")):
                tags.append("not built")
            if tags:
                label = "%s [%s]" % (label, ", ".join(tags))
            combo.addItem(label, key)
        combo.setCurrentIndex(current_idx)
        layout.addWidget(combo)

        open_cb = QtWidgets.QCheckBox(dlg)
        open_cb.setChecked(True)
        layout.addWidget(open_cb)

        status_lbl = scs_ui.hint()
        layout.addWidget(status_lbl)

        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel, dlg
        )
        ok_btn = buttons.button(QtWidgets.QDialogButtonBox.Ok)
        ok_btn.setText("Switch")
        ok_btn.setStyleSheet(scs_ui.action_style(ok_btn))
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)

        def refresh_state(_idx=None):
            key = combo.currentData()
            built = os.path.isdir(GS.path(key, "stl"))
            doc_path = GS.default_document(key)
            if doc_path:
                open_cb.setText("Open model document (%s)" % os.path.basename(doc_path))
                open_cb.setEnabled(True)
            else:
                rel = GS.DEFAULT_DOCUMENTS.get(key, "")
                open_cb.setText(
                    "Open model document (%s — not found on disk)" % rel
                    if rel else "No default model document configured"
                )
                open_cb.setEnabled(False)
            if not built:
                status_lbl.setText("Not built locally: " + GS.missing_message(key))
                ok_btn.setEnabled(False)
            elif key == active:
                status_lbl.setText(
                    "Already active. Click Switch to open/activate its model document."
                    if doc_path else "Already active."
                )
                ok_btn.setEnabled(bool(doc_path))
            else:
                status_lbl.setText(
                    "Open SCS tool panels will close and refresh with the new anatomy set."
                )
                ok_btn.setEnabled(True)

        combo.currentIndexChanged.connect(refresh_state)
        refresh_state()

        if dlg.exec() != QtWidgets.QDialog.Accepted:
            return

        chosen = combo.currentData()
        want_open = open_cb.isEnabled() and open_cb.isChecked()
        if chosen == active:
            if want_open:
                doc_path = GS.default_document(chosen)
                if doc_path:
                    scs_anatomy_switch.open_or_activate_document(doc_path)
            return

        try:
            _, opened = scs_anatomy_switch.switch_live(chosen, open_document=want_open)
            if mw is not None and mw.statusBar() is not None:
                extra = " — opened %s" % os.path.basename(opened) if opened else ""
                mw.statusBar().showMessage(
                    "SCS anatomy set: %s%s" % (GS.SETS[chosen]["label"], extra), 8000
                )
        except Exception as exc:
            QtWidgets.QMessageBox.warning(mw, "Switch Anatomy Set", str(exc))


COMMANDS = {
    "SCS_LeadDesigner": SCSLeadDesignerCommand,
    "SCS_MeshGenerator": SCSMeshGeneratorCommand,
    "SCS_PotentialVisualizer": SCSPotentialVisualizerCommand,
    "SCS_JobManager": SCSJobManagerCommand,
    "SCS_TissueVisibility": SCSTissueVisibilityCommand,
    "SCS_CrossSectionViewer": SCSCrossSectionViewerCommand,
    "SCS_TractVisualizer": SCSTractVisualizerCommand,
    "SCS_SwitchAnatomy": SCSSwitchAnatomyCommand,
}


def register_commands():
    """Register all SCSModeler GUI commands idempotently."""
    import FreeCADGui as Gui

    existing = set(Gui.listCommands())
    for name, cls in COMMANDS.items():
        if name not in existing:
            Gui.addCommand(name, cls())
