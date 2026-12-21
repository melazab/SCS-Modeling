"""Cross-section viewer "Field on cut" in FreeCAD's GUI, against a real solve.

A temporary document holds the model's tissue STLs (config.TISSUE_BODIES), the
run's lead and an SCS_Montage pointing at the run's solution. For an axial, a
sagittal and a coronal cut the panel must: offer to compute when the image is
missing; after field_section.py makes it (run here, as the job would), paint
the tissue faces with it and keep the lead's own colours; recolour for another
quantity, limit or amplitude without a new image; and leave nothing behind
when it closes. Uses an isolated job store, so it never touches the jobs of a
FreeCAD in use. Screenshots (the live view, which shows the overlay; an
off-screen render does not) go to SCS_TEST_SHOTS.

usage (from a shell, the run small enough to cut locally in seconds):
    SCS_SECTION_RUN=<run dir> SCS_TEST_SHOTS=<dir> FREECAD_USER_HOME=<tmp> \\
        xvfb-run -a -s "-screen 0 1600x1200x24" freecad fem/tests/freecad_section_regression.py
It writes PASS or the failure to $SCS_TEST_SHOTS/result.txt and quits.
"""
import builtins
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import time
import traceback

COLOURS = dict(white=(0.95, 0.93, 0.85), grey=(0.6, 0.6, 0.6), csf=(0.6, 0.8, 1.0), dura=(0.9, 0.8, 0.5),
               epidural=(1.0, 0.95, 0.6), vertebra=(0.95, 0.95, 0.9), disc=(0.5, 0.7, 0.9), root=(1.0, 0.85, 0.3),
               drg=(1.0, 0.7, 0.2), blood=(0.8, 0.1, 0.1), sympathetic=(0.7, 0.5, 0.9))


def run(out):
    import FreeCAD as App
    import FreeCADGui as Gui
    import Mesh
    import numpy as np
    from PySide import QtWidgets
    repo = Path(__file__).resolve().parents[2]
    scripts = repo / 'fem' / 'scripts'
    sys.path.insert(0, str(scripts))
    import config as C
    import scs_jobs as J
    import scs_job_service
    run_dir = os.environ['SCS_SECTION_RUN']
    sol = os.path.join(run_dir, 'solution_bg.npz')
    app = QtWidgets.QApplication.instance()
    tmp = tempfile.mkdtemp(prefix='scs-xsec-')
    J.ROOT = Path(tmp) / 'jobs'
    J.Store.__init__.__defaults__ = (J.ROOT,)
    assert scs_job_service._SERVICE is None

    def note(text):
        with open(os.path.join(out, 'progress.txt'), 'a') as f:
            f.write('%.1f %s\n' % (time.time() - T0, text))

    def settle(panel, seconds=0.5, limit=60.0):
        end, give_up = time.time() + seconds, time.time() + limit
        while (time.time() < end or panel.face_job is not None or panel.pending or panel.busy
               or panel.face_timer.isActive()):
            app.processEvents()
            time.sleep(0.01)
            if time.time() > give_up:
                raise AssertionError('the panel did not settle: job %s pending %s busy %s'
                                     % (panel.face_job is not None, panel.pending, panel.busy))

    def shot(name):
        Gui.getMainWindow().resize(1500, 1100)
        view = Gui.ActiveDocument.ActiveView
        view.redraw()
        app.processEvents()
        mdi = Gui.getMainWindow().findChild(QtWidgets.QMdiArea)
        mdi.activeSubWindow().widget().grab().save(os.path.join(out, name))
        panel.grab().save(os.path.join(out, 'panel_' + name))

    T0 = time.time()
    note('start')
    doc = App.newDocument('SCSSectionTest')
    App.setActiveDocument(doc.Name)
    for cls, paths in C.TISSUE_BODIES.items():
        for k, path in enumerate(paths):
            o = doc.addObject('Mesh::Feature', '%s_%d' % (cls, k))
            o.Mesh = Mesh.Mesh(path)
            o.Label = '%s %d' % (cls, k)
            o.ViewObject.ShapeColor = COLOURS.get(cls, (0.7, 0.7, 0.7))
    lead = os.path.join(run_dir, 'lead')
    for i in range(1, 9):
        o = doc.addObject('Mesh::Feature', 'SCS_MeshPreview_contact%d_mesh' % i)
        o.Mesh = Mesh.Mesh(os.path.join(lead, 'SCS Lead Electrode %d.stl' % i))
        o.Label = 'Lead 1 / contact %d (mesh)' % i
        o.ViewObject.ShapeColor = (0.75, 0.75, 0.78)
    o = doc.addObject('Mesh::Feature', 'SCS_MeshPreview_insulator_mesh')
    o.Mesh = Mesh.Mesh(os.path.join(lead, 'SCS Lead Insulator.stl'))
    o.Label = 'Lead insulation (mesh)'
    o.ViewObject.ShapeColor = (0.25, 0.25, 0.3)
    # The Mesh Generator's preview of the solver mesh shares the lead's name
    # prefix: it is tissue, and must be painted (it was not, 2026-11-05).
    o = doc.addObject('Mesh::Feature', 'SCS_MeshPreview_white_mesh')
    o.Mesh = Mesh.Mesh(C.TISSUE_BODIES['white'][0])
    o.Label = 'White matter (mesh)'
    m = doc.addObject('App::FeaturePython', 'SCS_Montage')
    for i in range(1, 9):
        m.addProperty('App::PropertyFloat', 'Contact%d_mA' % i, 'Montage')
    m.Contact3_mA, m.Contact5_mA = 1.0, -1.0
    for name, kind, value in (('WaveformMode', 'String', 'Static'), ('SolutionNpz', 'String', sol)):
        m.addProperty('App::Property' + kind, name, 'Montage')
        setattr(m, name, value)
    doc.recompute()
    Gui.SendMsgToActiveView('ViewFit')

    note('document built')
    g = runpy.run_path(str(repo / 'src' / 'freecad' / 'SCS_CrossSectionViewer.FCMacro'), run_name='xsec_regression')
    panel = builtins._SCS_XSEC_PANEL.get('panel')
    if panel is None:
        g['XsecPanel'](doc)                      # raises what show_panel() reported in a dialog
    import scs_sections as SS
    import field_views as FV
    from cord_frame import Frame
    contacts = FV.contacts_in_frame(run_dir, Frame(), {3: 1.0, 5: -1.0})
    cathode = [c for c in contacts if c['id'] == 5][0]

    def compute():
        """What Compute field here starts, run in the foreground."""
        state = panel.montage_now()
        assert not isinstance(state, str), state
        _sol, weights, mkey, _amp, _phase = state
        request = SS.write_request(run_dir, [panel.plane_spec()], weights, mkey)
        py = str(repo / 'fem' / '.venv' / 'bin' / 'python')
        r = subprocess.run([py, SS.SCRIPT, run_dir, '--background', '--request', request],
                           capture_output=True, text=True, timeout=600)
        assert r.returncode == 0, r.stderr[-2000:]

    def check_painted(where):
        settle(panel, 1.0)
        assert panel.section is not None, panel.field_status.text()
        assert panel.face_mode == panel.section.path, (panel.face_mode, panel.section.path)
        n_field = panel.overlay.field.getNumChildren() - 4          # light model, colour, complexity, texture
        n_plain = panel.overlay.faces.getNumChildren()
        rows = panel.sections[2]
        n_lead = sum(1 for r in rows if r[4] and r[0].Name.startswith(('SCS_MeshPreview_contact',
                                                                       'SCS_MeshPreview_insulator')))
        assert n_field > 0, where
        assert n_plain <= n_lead, (where, n_plain, n_lead)          # only the lead keeps its colours
        assert panel.compute.isHidden(), where
        return n_field, n_plain

    note('panel open')
    report = []
    panel.fill_toggle.setChecked(True)
    panel.set_s(cathode['s'])
    panel.field_toggle.setChecked(True)
    settle(panel)
    if os.environ.get('SCS_TEST_FRESH', '1') == '1':
        assert panel.section is None and not panel.compute.isHidden(), panel.field_status.text()
        assert panel.overlay.faces.getNumChildren() > 0      # tissue colours until there is an image
        note('axial: offered')
        compute()
        note('axial: computed')
    panel.refresh_field()
    report.append(('axial', check_painted('axial')))
    panel.look()
    shot('axial_V.png')
    note('axial shot')
    for q in ('E', 'd2s', 'd2z'):
        panel.quantity.setCurrentIndex(panel.quantity.findData(q))
        settle(panel)
        assert panel.field_shown is not None and panel.field_shown[2] == q
        shot('axial_%s.png' % q)
    # a new amplitude and a flipped phase recolour without a new image
    path = panel.section.path
    note('quantities shot')
    m.Contact3_mA, m.Contact5_mA = -2.0, 2.0
    panel.tick()
    note('ticked after amplitude change')
    settle(panel)
    assert panel.section is not None and panel.section.path == path and panel.compute.isHidden()
    m.Contact3_mA, m.Contact5_mA = 1.0, -1.0
    panel.auto_limit.setChecked(False)
    panel.limit.setValue(panel.limit.value() * 2)
    settle(panel)
    assert panel.field_shown[3] is False
    panel.auto_limit.setChecked(True)
    note('limit checks done')

    panel.orient_seg.set_index(1); panel.on_orient(1)
    panel.set_x(round(cathode['u'], 1))
    settle(panel)
    if panel.section is None:
        assert not panel.compute.isHidden()
        compute()
    panel.refresh_field()
    note('sagittal computed')
    report.append(('sagittal', check_painted('sagittal')))
    panel.quantity.setCurrentIndex(panel.quantity.findData('d2z'))
    settle(panel)
    panel.look()
    shot('sagittal_d2z.png')

    panel.orient_seg.set_index(2); panel.on_orient(2)
    panel.set_s(cathode['s'])
    panel.set_x(round(cathode['v_lo'] - 1.0, 1))
    settle(panel)
    if panel.section is None:
        assert not panel.compute.isHidden()
        compute()
    panel.refresh_field()
    note('coronal computed')
    report.append(('coronal', check_painted('coronal')))
    panel.look()
    shot('coronal_d2z.png')
    panel.quantity.setCurrentIndex(panel.quantity.findData('V'))
    settle(panel)
    shot('coronal_V.png')

    panel.field_toggle.setChecked(False)
    settle(panel)
    assert panel.section is None and panel.overlay.field.getNumChildren() == 0
    panel.shutdown()
    assert doc.getObject(SS.LEGACY_PIPE) is None
    return report


# FreeCAD runs a file named on its command line under the module's own name,
# not __main__.
if os.environ.get('SCS_SECTION_RUN') and 'FreeCADGui' in sys.modules:
    out = os.environ.get('SCS_TEST_SHOTS') or tempfile.mkdtemp(prefix='scs-xsec-shots-')
    os.makedirs(out, exist_ok=True)

    def go():
        import faulthandler
        faulthandler.dump_traceback_later(float(os.environ.get('SCS_TEST_STACK_AFTER', '120')), repeat=True,
                                          file=open(os.path.join(out, 'stacks.txt'), 'w'))
        try:
            report = run(out)
            text = 'PASS: field painted on axial, sagittal and coronal cuts %s' % json.dumps(report)
        except Exception:
            text = 'FAIL\n' + traceback.format_exc()
        with open(os.path.join(out, 'result.txt'), 'w') as f:
            f.write(text + '\n')
        os._exit(0)

    from PySide import QtCore
    QtCore.QTimer.singleShot(1000, go)
