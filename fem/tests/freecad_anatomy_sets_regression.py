"""Every SCS panel under one anatomy set, in FreeCAD's GUI.

The session's set is SCS_GEOMETRY (fem/scripts/geometry_sets.py). In a document that declares that set the Lead
designer fits and shows its default lead, the Mesh generator and the Potential visualizer find it, and the
Cross-section viewer opens on the set's own committed model document; in a document that declares another set each
of them refuses, with the reason, instead of fitting or meshing a lead in anatomy the document does not show; a
document that declares nothing is accepted. The
Tract visualizer opens only where the PAM50 atlas was built. Uses an isolated job store and stage clock, temporary
documents, and the model document opened without saving.

usage, once per set (SCS_GEOMETRY unset for the extended model, rado, normal_t6_t11_conformal):
    SCS_GEOMETRY=<set> SCS_TEST_OUT=<dir> FREECAD_USER_HOME=<tmp> \\
        xvfb-run -a -s "-screen 0 1600x1200x24" freecad fem/tests/freecad_anatomy_sets_regression.py
It writes PASS or the failure to $SCS_TEST_OUT/result.txt and quits.
"""
import glob
import os
from pathlib import Path
import runpy
import signal
import sys
import tempfile
import time
import traceback


def run(out):
    import FreeCAD as App
    import FreeCADGui as Gui
    from PySide import QtWidgets
    repo = Path(__file__).resolve().parents[2]
    scripts = repo / 'fem' / 'scripts'
    sys.path.insert(0, str(scripts))
    sys.path.insert(0, str(repo / 'src' / 'freecad'))
    for site in glob.glob(str(repo / 'fem' / '.venv' / 'lib' / 'python*' / 'site-packages')):
        sys.path.append(site)                    # the SCSModeling workbench adds it in a real profile (scipy)
    import scs_jobs as J
    import scs_stages
    import scs_job_service
    tmp = Path(tempfile.mkdtemp(prefix='scs-sets-'))
    J.ROOT = tmp / 'jobs'
    J.Store.__init__.__defaults__ = (J.ROOT,)
    scs_stages.StageClock.__init__.__defaults__ = (tmp / 'stages.json',)
    assert scs_job_service._SERVICE is None, 'the job service started before its store was isolated'
    import geometry_sets as GS
    import anatomy
    geometry = GS.selected()
    normal = geometry == 'normal_t6_t11_conformal'
    app = QtWidgets.QApplication.instance()
    mw = Gui.getMainWindow()
    report = dict(geometry=geometry)

    boxes = []
    for kind in ('warning', 'critical', 'information'):
        setattr(QtWidgets.QMessageBox, kind,
                (lambda k: lambda *a, **kw: boxes.append((k, str(a[2] if len(a) > 2 else kw.get('text', ''))))
                 or QtWidgets.QMessageBox.Ok)(kind))

    def settle(seconds):
        end = time.time() + seconds
        while time.time() < end:
            app.processEvents()
            time.sleep(0.05)

    def activate(doc):
        App.setActiveDocument(doc.Name)
        Gui.ActiveDocument = Gui.getDocument(doc.Name)
        settle(0.2)

    # Each document declares its set in its metadata; the names say nothing, on purpose.
    own = App.newDocument('SCSSetTestOwn')
    own.Meta = {GS.META_KEY: geometry}
    other = App.newDocument('SCSSetTestOther')
    other.Meta = {GS.META_KEY: 'rado_up4_conformal' if normal else 'normal_t6_t11_conformal'}
    scratch = App.newDocument('SCSSetTestScratch')      # declares nothing: not checked
    assert GS.document_mismatch(own, geometry) is None and GS.document_mismatch(other, geometry)
    assert GS.document_mismatch(scratch, geometry) is None

    # -- Lead designer: fits and shows its default lead here, refuses the other set's document -------------
    activate(own)
    runpy.run_path(str(repo / 'src' / 'freecad' / 'lead_designer.FCMacro'), run_name='sets_regression')
    panel = mw.findChild(QtWidgets.QDockWidget, 'SCS_LeadDesignerDock').widget()
    hints = [w.text() for w in panel.findChildren(QtWidgets.QLabel) if w.text().startswith('Anatomy:')]
    assert bool(hints) == (geometry != GS.DEFAULT), hints
    assert panel.add_buttons['drg'].isEnabled() == anatomy.DRG_LEADS
    panel.check()
    assert panel.outcome is not None and panel.outcome['ok'], panel.detail.toPlainText()
    assert panel.do_preview() and own.getObject(panel.blc.PREVIEW_GROUP) is not None
    report['lead'] = panel.banner.text()
    activate(other)
    panel.check()
    assert panel.outcome is None and 'another anatomy' in panel.banner.text(), panel.banner.text()
    assert not panel.do_preview() and other.getObject(panel.blc.PREVIEW_GROUP) is None
    activate(scratch)
    panel.check()
    assert panel.outcome is not None and panel.outcome['ok'], panel.detail.toPlainText()

    # -- Mesh generator: finds the lead here; gated, with the reason, in the other document -----------------
    activate(own)
    mesh_ui = runpy.run_path(str(scripts / 'SCS_Mesh_Generator.FCMacro'), run_name='sets_regression')
    stack = mesh_ui['DocumentMeshPanels']()
    mine = stack.currentWidget()
    mine.refresh_gates()
    assert 'ready' in mine.lead_status.text(), mine.lead_status.text()
    activate(other)
    stack.sync_document()
    theirs = stack.currentWidget()
    theirs.refresh_gates()
    assert 'SCS_GEOMETRY' in theirs.lead_status.text(), theirs.lead_status.text()
    assert not theirs.btn_mesh.isEnabled()
    report['mesh_other'] = theirs.lead_status.text()[:80]
    for p in list(getattr(stack, 'panels', {}).values()):
        cost = getattr(p, 'cost', None)
        if cost is not None:
            cost.stop()

    # -- Potential visualizer: the same gate ----------------------------------------------------------------
    activate(own)
    viz_ui = runpy.run_path(str(scripts / 'SCS_Potential_Visualizer.FCMacro'), run_name='sets_regression')
    viz_ui['show_panel']()
    vstack = mw.findChild(QtWidgets.QDockWidget, viz_ui['OBJECT_NAME']).widget()
    vmine = vstack.panels[own.Name]
    vmine.refresh_gates()
    assert 'ready' in vmine.lead_status.text(), vmine.lead_status.text()
    activate(other)
    vstack.sync_document(create=True)
    vtheirs = vstack.panels[other.Name]
    vtheirs.refresh_gates()
    assert 'SCS_GEOMETRY' in vtheirs.lead_status.text(), vtheirs.lead_status.text()

    # -- Cross-section viewer: refuses the other document, opens on the set's own model document ------------
    del boxes[:]
    activate(other)
    xsec = repo / 'src' / 'freecad' / 'SCS_CrossSectionViewer.FCMacro'
    g = runpy.run_path(str(xsec), run_name='sets_regression')
    assert g['CENTRELINE'] == GS.path(geometry, 'centreline'), g['CENTRELINE']
    assert boxes and boxes[-1][0] == 'warning' and 'SCS_GEOMETRY' in boxes[-1][1], boxes
    model = repo / ('NBF_RADO-SCS_model.FCStd' if normal else 'NBF_RADO-SCS_extended.FCStd')
    real = App.openDocument(str(model))
    report['model_bodies'] = len(real.Objects)
    activate(real)
    del boxes[:]
    if os.path.isfile(GS.path(geometry, 'centreline')):
        runpy.run_path(str(xsec), run_name='sets_regression')
        settle(3.0)
        assert not [b for b in boxes if b[0] == 'critical'], boxes
        xdock = mw.findChild(QtWidgets.QDockWidget, 'SCS_CrossSectionViewerDock')
        assert xdock is not None and xdock.widget() is not None
        xpanel = xdock.widget()
        report['xsec_levels'] = sorted(getattr(xpanel, 'levels', {}) or {})
        if hasattr(xpanel, 'shutdown'):
            xpanel.shutdown()
    else:                                        # a fresh clone: the cord centreline is generated, not committed
        report['xsec_levels'] = 'centreline not built here'

    # -- Tract visualizer: only where the atlas was built ---------------------------------------------------
    del boxes[:]
    runpy.run_path(str(repo / 'src' / 'freecad' / 'SCS_TractVisualizer.FCMacro'), run_name='sets_regression')
    settle(2.0)
    atlas = GS.path(geometry, 'atlas')
    if atlas and os.path.isdir(atlas):
        assert not [b for b in boxes if b[0] == 'critical'], boxes
        tdock = mw.findChild(QtWidgets.QDockWidget, 'SCS_TractVisualizerDock')
        report['tracts'] = 'opened' if tdock is not None and tdock.widget() is not None else 'no dock'
    elif atlas:                                  # a fresh clone: the atlas is generated (src/atlas), not committed
        assert boxes and 'build_tract_bodies' in boxes[-1][1], boxes
        report['tracts'] = 'atlas not built here, said so'
    else:
        assert boxes and 'atlas' in boxes[-1][1], boxes
        report['tracts'] = 'refused: no atlas for this set'

    for doc in (own, other, scratch, real):
        App.closeDocument(doc.Name)              # never saved
    return report


def kill_children():
    """Workers the panels started (the cost server, a mesh) must not outlive the test FreeCAD."""
    me = str(os.getpid())
    for status in glob.glob('/proc/[0-9]*/status'):
        try:
            fields = dict(line.split(':', 1) for line in open(status) if ':' in line)
            if fields.get('PPid', '').strip() == me:
                os.kill(int(status.split('/')[2]), signal.SIGTERM)
        except (OSError, ValueError):
            pass


if os.environ.get('SCS_TEST_OUT') and 'FreeCADGui' in sys.modules:
    OUT = os.environ['SCS_TEST_OUT']
    os.makedirs(OUT, exist_ok=True)

    def go():
        import json
        try:
            text = 'PASS %s' % json.dumps(run(OUT))
        except Exception:
            text = 'FAIL\n' + traceback.format_exc()
        kill_children()
        with open(os.path.join(OUT, 'result.txt'), 'w') as f:
            f.write(text + '\n')
        os._exit(0)

    from PySide import QtCore
    QtCore.QTimer.singleShot(1000, go)
