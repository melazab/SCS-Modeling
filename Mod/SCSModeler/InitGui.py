"""SCSModeler FreeCAD GUI workbench registration and startup observers."""
import FreeCADGui as Gui


def _install_observers():
    import scs_restore
    if getattr(scs_restore, "_observer", None) is None:
        scs_restore.install()
    import scs_anatomy_switch
    if getattr(scs_anatomy_switch, "_observer", None) is None:
        scs_anatomy_switch.install()
    import scs_report_filter
    scs_report_filter.install()


_install_observers()
del _install_observers


class SCSModelerWorkbench(Gui.Workbench):
    """Spinal Cord Stimulation modeling and FEM workbench."""

    import scs_commands as _scs_cmd

    MenuText = "SCS Modeler"
    ToolTip = (
        "Spinal cord stimulation lead design, tetrahedral meshing, "
        "FEM potential visualization, job management, and anatomy inspection"
    )
    Icon = _scs_cmd.icon_path("SCS_Modeler.svg")
    del _scs_cmd

    def Initialize(self):
        import scs_commands

        scs_commands.register_commands()
        self.appendToolbar("SCS Modeling", list(scs_commands.MODELING_COMMANDS))
        self.appendToolbar("SCS Inspect", list(scs_commands.INSPECT_COMMANDS))
        self.appendMenu(
            "SCS Modeler",
            list(scs_commands.MODELING_COMMANDS)
            + ["Separator"]
            + list(scs_commands.INSPECT_COMMANDS),
        )

    def Activated(self):
        pass

    def Deactivated(self):
        pass

    def GetClassName(self):
        return "Gui::PythonWorkbench"


Gui.addWorkbench(SCSModelerWorkbench())
