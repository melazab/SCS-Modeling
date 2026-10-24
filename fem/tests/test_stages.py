"""Stage marks: a cluster solve's surface basis is its own stage, local solves never show it."""
from pathlib import Path
import subprocess
import sys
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
'''


if __name__=='__main__':
    unittest.main()
