"""Stage marks: a cluster solve's surface basis is its own stage, local solves never show it."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS=Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(SCRIPTS))
import scs_stages as T


class StageTests(unittest.TestCase):
    def test_basis_follows_save(self):
        self.assertEqual(T.stage_of('Solve',96)[1],'Save')
        self.assertEqual(T.stage_of('Solve',97)[1],'Surface basis')
        self.assertEqual(T.stage_of('Solve',97,download=True)[1],T.DOWNLOAD)

    def test_batch_script_reports_the_basis_stage(self):
        pct=next(s for s,name,_r in T.SOLVE_STAGES if name=='Surface basis')
        text=(SCRIPTS.parent/'hpc'/'mesh_solve.sbatch').read_text()
        self.assertLess(text.index('PROGRESS %d'%pct),text.index('surface_basis.py'))

    def test_batch_script_stamps_progress(self):
        text=(SCRIPTS.parent/'hpc'/'mesh_solve.sbatch').read_text()
        stamp=next(l for l in text.splitlines() if l.startswith('stamp()'))
        out=subprocess.run(['bash','-c',stamp+'\nprintf "a\\nPROGRESS 12\\nPROGRESS 12 x\\n" | stamp'],
                           capture_output=True,text=True,check=True).stdout.splitlines()
        self.assertEqual(out[0],'a')
        self.assertRegex(out[1],r'^PROGRESS_AT 12 \d+$')
        self.assertEqual(out[2:],['PROGRESS 12','PROGRESS 12 x'])
        self.assertEqual(text.count('| stamp'),4)          # mesh, solve, surface basis, section

    def test_stamped_stage_counts_from_when_it_began(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'stages.json'
            t=T.time.time()-7200                               # (the file drops entries a month old)
            T.StageClock(path).began('j','Solve',12,t)
            T.StageClock(path).began('j','Solve',22,t+600)     # same stage: the first time stays
            panel=T.StageClock(path)
            self.assertEqual(panel.update('j','Solve',22,now=t+5000)['since'],t)
            self.assertTrue(panel.text('j','Solve',22,now=t+3600).startswith('Contacts'))
            self.assertIn('1 h',panel.text('j','Solve',22,now=t+3600))
            T.StageClock(path).began('j','Solve',95,t+6000)    # the next stage
            self.assertEqual(T.StageClock(path).update('j','Solve',95,now=t+7000)['since'],t+6000)

    def test_late_marks(self):
        # Widgets need a QApplication, in a process of their own.
        env=dict(T.os.environ,QT_QPA_PLATFORM='offscreen')
        result=subprocess.run([sys.executable,'-c',WIDGET_SCRIPT%str(SCRIPTS)],env=env,
                              capture_output=True,text=True,timeout=60)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)


WIDGET_SCRIPT='''
import sys
sys.path.insert(0,%r)
try:
    from PySide import QtWidgets
except ImportError:
    from PySide6 import QtWidgets
app=QtWidgets.QApplication([])
import scs_stages as T
shown=lambda v:[m.text() for m in v.marks if not m.isHidden()]
local=T.StageView('Solve');local.start()
for pct in (0,5,12,22,95):local.progress(pct)
local.done('ok')
assert shown(local)==['Tissues','Elmer mesh','Contacts','Save'],shown(local)
remote=T.StageView('Solve');remote.start();remote.progress(95)
assert 'Surface basis' not in shown(remote),shown(remote)
remote.progress(97);remote.tick('')
basis,download=remote.marks[4],remote.marks[5]
assert not basis.isHidden() and basis.text().startswith('Surface basis'),basis.text()
assert T.DONE_BG in remote.marks[3].styleSheet() and T.RUN_BG in basis.styleSheet()
assert remote.bar.minimum()==remote.bar.maximum()==0
remote.tick('HPC: fetching results')
assert not download.isHidden() and not basis.isHidden()
remote.done('ok')
assert not basis.isHidden() and not download.isHidden()
remote.start()
assert basis.isHidden() and download.isHidden()
mesh=T.StageView('Mesh');mesh.start();mesh.progress(92)
assert shown(mesh)==[name for _s,name,_r in T.MESH_STAGES],shown(mesh)
# Queued on the cluster: no stage is running, no bar, the caption says why.
queued=T.StageView('Mesh');queued.start('starting')
queued.tick('queued on case-hpc (AssocGrpCpuLimit)')
assert all(T.RUN_BG not in m.styleSheet() and T.DONE_BG not in m.styleSheet() for m in queued.marks)
assert [m.text() for m in queued.marks][:5]==[name for _s,name,_r in T.MESH_STAGES]
assert queued.bar.isHidden(),'bar shown while queued'
assert queued.caption.text().startswith('Queued on case-hpc (AssocGrpCpuLimit) \u00b7 '),queued.caption.text()
queued.progress(0);queued.tick('')
assert T.RUN_BG in queued.marks[0].styleSheet() and not queued.bar.isHidden()
assert queued.marks[0].text().startswith('Size field')
# A job that fails before it starts marks no stage as failed.
early=T.StageView('Mesh');early.start();early.failed('sbatch refused')
assert all(T.FAIL_BG not in m.styleSheet() for m in early.marks)
'''


if __name__=='__main__':
    unittest.main()
