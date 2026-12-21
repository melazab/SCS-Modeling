"""A rebuilt Mesh Generator panel adopts its document's running job.

Run in a FreeCAD of its own, never the session you work in (it builds panels
and a dock, and fakes jobs in a throwaway job store):

    SCS_ADOPT_OUT=/tmp/adopt.json FREECAD_USER_HOME=$(mktemp -d) \\
        xvfb-run -a freecad fem/tests/freecad_mesh_adopt_regression.py

Checks: a queued cluster job shows no stage running and its own caption; the
panel follows its progress; Abort cancels the adopted job and the panel gets
its own runner back; show_panel replaces an out-of-date panel while a job the
job service owns keeps running (the new panel adopts it, the old one is
detached), but keeps it when a running job is not owned (it would be orphaned).
"""
import json
import os
from pathlib import Path
import runpy
import sys
import tempfile
import time
import traceback

ROOT = Path(__file__).resolve().parents[2]
MACRO = ROOT / 'fem' / 'scripts' / 'SCS_Mesh_Generator.FCMacro'


def run():
    import FreeCAD as App
    from PySide import QtCore
    tmp = Path(tempfile.mkdtemp(prefix='scs-adopt-'))
    ui = runpy.run_path(str(MACRO), run_name='mesh_adopt_regression')
    import scs_jobs
    import scs_stages
    import scs_job_service
    # A throwaway job store and stage clock (the macro reloads scs_stages, so after it).
    scs_jobs.Store.__init__.__defaults__ = (str(tmp / 'jobs'),)
    scs_stages.StageClock.__init__.__defaults__ = (tmp / 'stages.json',)
    assert scs_job_service._SERVICE is None, 'a job service already exists in this FreeCAD'
    svc = scs_job_service.service()

    class FakeRunner(QtCore.QObject):
        tick = QtCore.Signal(float)
        progress = QtCore.Signal(int)
        stage_message = QtCore.Signal(str)
        finished_ok = QtCore.Signal(dict)
        failed = QtCore.Signal(str)
        aborted = QtCore.Signal(str)

        def __init__(self):
            super().__init__()
            self.running, self._last_progress, self.delegate, self.abort_calls = True, -1, object(), 0

        def is_running(self):
            return self.running

        def abort(self):
            self.abort_calls += 1

    def job(doc, ident, **extra):
        fake = FakeRunner()
        record = dict(id=ident, task='Mesh', state='running', args=[str(tmp / ident)],
                      document=dict(name=doc.Name, label=doc.Label, path=doc.FileName),
                      message='queued on fakehost (AssocGrpCpuLimit)', created=time.time() - 600,
                      progress=0, remote=dict(slurm_state='PENDING'), profile=dict(backend='slurm'))
        record.update(extra)
        svc.records[ident] = record
        svc.runners[ident] = fake
        return fake

    doc = App.newDocument('SCSAdoptTest')
    App.setActiveDocument(doc.Name)
    stack = None
    try:
        # 1. A queued job: adopted, nothing running yet, the caption says why.
        fake = job(doc, 'queued')
        stack = ui['DocumentMeshPanels']()
        panel = stack.currentWidget()
        assert panel.mesh_runner is fake, 'the panel did not adopt the running job'
        assert panel.mesh_state == 'running' and panel.btn_mesh.text() == 'Abort mesh', panel.btn_mesh.text()
        assert all(scs_stages.RUN_BG not in m.styleSheet() for m in panel.stages.marks)
        assert panel.stages.bar.isHidden()
        panel.on_mesh_tick(0)
        caption = panel.stages.caption.text()
        assert caption.startswith('Queued on fakehost (AssocGrpCpuLimit)'), caption
        assert panel._mesh_run_dir == str(tmp / 'queued')
        # 2. It starts: the first stage runs.
        fake.progress.emit(5)
        assert scs_stages.RUN_BG in panel.stages.marks[0].styleSheet()
        assert not panel.stages.bar.isHidden()
        # 3. Abort cancels the adopted job; its end gives the panel its own runner back.
        panel.btn_mesh.click()
        assert fake.abort_calls == 1 and panel.mesh_state == 'aborting'
        fake.running = False
        fake.aborted.emit('cancelled')
        assert panel.mesh_runner is panel._own_runner and panel.mesh_state == 'aborted'
        svc.runners.pop('queued')
        svc.records['queued']['state'] = 'cancelled'

        # 4. show_panel: an out-of-date panel is replaced while an owned job runs.
        running = job(doc, 'running', progress=40)
        running._last_progress = 40
        svc.records['running']['remote']['slurm_state'] = 'RUNNING'
        dock = ui['show_panel']()
        first = dock.widget()
        old_panel = first.currentWidget()
        assert old_panel.mesh_runner is running
        assert scs_stages.RUN_BG in old_panel.stages.marks[0].styleSheet()      # 40 % of the size field
        first.source = 'older code'
        ui['show_panel']()
        second = dock.widget()
        assert second is not first, 'an out-of-date panel was kept although its job is owned'
        new_panel = second.currentWidget()
        assert new_panel.mesh_runner is running and new_panel.mesh_state == 'running'
        old_pct = old_panel.stages._pct
        running.progress.emit(60)
        assert new_panel.stages._pct == 60 and old_panel.stages._pct == old_pct, 'old panel still attached'
        # 5. ... but kept when a running job is not owned by the job service.
        svc.runners.pop('running')
        second.source = 'older code'
        ui['show_panel']()
        assert dock.widget() is second, 'a panel with an unowned running job was replaced'

        # 6. A job that finished while no panel of its document watched (not
        #    the active document; FreeCAD restarted): its mesh is loaded anyway.
        run_dir = tmp / 'finished'
        run_dir.mkdir()
        (run_dir / 'params.json').write_text(json.dumps(dict(H_MIN=1.0, LEAD_DIR=str(run_dir / 'lead'))))
        order = ['contact1', 'insulator', 'white']
        n_tris = write_preview(run_dir / 'preview.vtp', {0: 2, 2: 3})
        report = dict(preview_vtp=str(run_dir / 'preview.vtp'), order=order, nodes=9, tets_classified=5,
                      tets_background_dropped=0, dura=dict(leak_pct=0.0), elapsed_s=60.0)
        other = App.newDocument('SCSDeliverTest')
        other.saveAs(str(tmp / 'SCSDeliverTest.FCStd'))
        before = time.time() - 100
        os.utime(other.FileName, (before, before))
        App.setActiveDocument(doc.Name)
        job(other, 'finished', state='completed', result=report, args=[str(run_dir)], updated=time.time() - 50)
        svc.runners.pop('finished')
        svc.changed.emit()
        settle()
        group = other.getObject('SCS_MeshPreviewGroup')
        assert group is not None and len(group.Group) == 2, 'the finished mesh was not loaded'
        assert group.MeshRunDirectory == os.path.abspath(str(run_dir))
        assert sum(o.Mesh.CountFacets for o in group.Group) == n_tris
        assert sorted(o.Name for o in group.Group) == ['SCS_MeshPreview_contact1_mesh', 'SCS_MeshPreview_white_mesh']
        # ... once: removed by hand, it does not come back.
        for o in list(group.Group):
            other.removeObject(o.Name)
        other.removeObject(group.Name)
        svc.changed.emit()
        settle()
        assert other.getObject('SCS_MeshPreviewGroup') is None, 'a removed mesh was loaded again'
        # A job that finished before the document was saved is what the saved
        # document kept: not loaded.
        kept = App.newDocument('SCSKeptTest')
        kept.saveAs(str(tmp / 'SCSKeptTest.FCStd'))
        App.setActiveDocument(doc.Name)
        job(kept, 'before_save', state='completed', result=report, args=[str(run_dir)], updated=time.time() - 50)
        svc.runners.pop('before_save')
        svc.changed.emit()
        settle()
        assert kept.getObject('SCS_MeshPreviewGroup') is None, 'a mesh older than the saved document was loaded'

        # 7. A job that appears after the panel was built (the job service
        #    resumes cluster jobs only once the event loop runs) is adopted.
        late_doc = App.newDocument('SCSLateTest')
        App.setActiveDocument(late_doc.Name)
        second.sync_document()
        late_panel = second.currentWidget()
        assert late_panel.doc is late_doc and late_panel.mesh_runner is late_panel._own_runner
        late = job(late_doc, 'late')
        svc.changed.emit()
        assert late_panel.mesh_runner is late and late_panel.mesh_state == 'running', 'the late job was not adopted'
        result = dict(ok=True, message='PASS: adopt, queued display, abort and release, panel replacement, '
                                       'finished mesh delivered once to an inactive document, late adoption')
    except Exception:
        result = dict(ok=False, message=traceback.format_exc())
    finally:
        for name in ('SCSAdoptTest', 'SCSDeliverTest', 'SCSKeptTest', 'SCSLateTest'):
            try:
                App.closeDocument(name)
            except Exception:
                pass
    return result


def settle(seconds=0.5):
    from PySide import QtWidgets
    end = time.time() + seconds
    while time.time() < end:
        QtWidgets.QApplication.processEvents()
        time.sleep(0.01)


def write_preview(path, facets):
    """A tiny preview.vtp like mesh_preview.py's: {tissue id: triangles}."""
    import vtk
    points, polys, tissue = vtk.vtkPoints(), vtk.vtkCellArray(), vtk.vtkIntArray()
    tissue.SetName('tissue_id')
    n = 0
    for tid, count in facets.items():
        for k in range(count):
            ids = []
            for corner in ((0, 0, 0), (1, 0, 0), (0, 1, 0)):
                ids.append(points.InsertNextPoint(corner[0] + 2*k, corner[1] + 3*tid, corner[2]))
            polys.InsertNextCell(3, ids)
            tissue.InsertNextValue(tid)
            n += 1
    poly = vtk.vtkPolyData()
    poly.SetPoints(points)
    poly.SetPolys(polys)
    poly.GetCellData().AddArray(tissue)
    writer = vtk.vtkXMLPolyDataWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(poly)
    writer.Write()
    return n


if __name__ == '__main__' or os.environ.get('SCS_ADOPT_OUT'):
    out = os.environ.get('SCS_ADOPT_OUT')
    try:
        result = run()
    except Exception:
        result = dict(ok=False, message=traceback.format_exc())
    if out:
        Path(out).write_text(json.dumps(result))
        os._exit(0 if result['ok'] else 1)
    print(result['message'])
