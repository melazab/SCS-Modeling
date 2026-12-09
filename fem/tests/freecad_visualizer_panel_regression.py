"""Run with runpy.run_path(..., run_name='__main__') inside FreeCAD's GUI.

Uses temporary empty documents and a job store in a temporary directory: a
second FreeCAD must never resume or poll the cluster jobs of the one in use.
Checks that SCS Potential Visualizer keeps one panel per model and follows the
active document, adopts a panel whose solve is running when the macro is
reopened, and adds nothing to a model it was not opened on.
"""
from pathlib import Path
import runpy
import sys
import tempfile


def run():
    import FreeCAD as App
    import FreeCADGui as Gui
    scripts = Path(__file__).resolve().parents[1] / 'scripts'
    sys.path.insert(0, str(scripts))
    import scs_jobs as J
    import scs_job_service
    with tempfile.TemporaryDirectory(prefix='scs-viz-ui-') as tmp:
        J.ROOT = Path(tmp) / 'jobs'
        J.Store.__init__.__defaults__ = (J.ROOT,)
        assert scs_job_service._SERVICE is None, 'the job service started before its store was isolated'
        assert scs_job_service.service().store.root == J.ROOT
        ui = runpy.run_path(str(scripts / 'SCS_Potential_Visualizer.FCMacro'), run_name='visualizer_panel_regression')
        from PySide import QtWidgets
        import shiboken6 as shiboken
        mw = Gui.getMainWindow()
        original = App.ActiveDocument
        documents = []
        try:
            a = App.newDocument('SCSVizTestA'); documents.append(a.Name)
            # The dock as the previous code left it: one panel, its solve running.
            dock = QtWidgets.QDockWidget('SCS Potential Visualizer', mw)
            dock.setObjectName(ui['OBJECT_NAME'])
            mw.addDockWidget(ui['QtCore'].Qt.RightDockWidgetArea, dock)
            pa = ui['PotentialVisualizerPanel'](a)
            pa.busy = lambda: True
            dock.setWidget(pa)

            b = App.newDocument('SCSVizTestB'); documents.append(b.Name)
            ui['show_panel']()
            stack = dock.widget()
            assert isinstance(stack, ui['DocumentVisualizerPanels'])
            assert stack.panels[a.Name] is pa and shiboken.isValid(pa), 'the running panel was not adopted'
            pb = stack.panels[b.Name]
            assert stack.currentWidget() is pb and pb.doc is b

            App.setActiveDocument(a.Name); stack.sync_document()
            assert stack.currentWidget() is pa
            App.setActiveDocument(b.Name); stack.sync_document()
            assert stack.currentWidget() is pb

            c = App.newDocument('SCSVizTestC'); documents.append(c.Name)
            stack.sync_document()
            assert stack.currentWidget() is stack.empty
            assert len(c.Objects) == 0, 'following the active document added objects to it'
            ui['show_panel']()
            assert dock.widget() is stack and stack.currentWidget() is stack.panels[c.Name]
            assert c.getObject(ui['MONTAGE_NAME']) is not None

            stack.source = 'older code'                      # a solve still running keeps the old panels
            ui['show_panel']()
            assert dock.widget() is stack
            pa.busy = lambda: False                          # nothing running: the new code takes over
            ui['show_panel']()
            fresh = dock.widget()
            assert fresh is not stack and isinstance(fresh, ui['DocumentVisualizerPanels'])
            assert set(fresh.panels) == {c.Name}

            App.setActiveDocument(a.Name); fresh.sync_document()
            assert fresh.currentWidget() is fresh.panels[a.Name]
            closed = a.Name
            App.closeDocument(closed); documents.remove(closed)
            fresh.sync_document()
            assert closed not in fresh.panels
            print('PASS: one panel per model, follows the active document, adopts a running solve, '
                  'leaves other models alone, document close')
        finally:
            dock = mw.findChild(QtWidgets.QDockWidget, ui['OBJECT_NAME'])
            if dock is not None:
                w = dock.widget()
                if w is not None and hasattr(w, 'on_dock_closing'):
                    w.on_dock_closing()
                dock.deleteLater()
            for name in documents:
                if name in App.listDocuments():
                    App.closeDocument(name)
            if original is not None and original.Name in App.listDocuments():
                App.setActiveDocument(original.Name)


if __name__ == '__main__':
    run()
