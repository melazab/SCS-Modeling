"""mesh_cost: the anatomy cache gives the same model as the full computation,
bit for bit, and the recalibrated memory/time reproduce the Pioneer pilots."""
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import config as C
import mesh_cost as M
from mesh_geometry import REGION_CLASSES

FACES = [(0, 1, 3), (0, 3, 2), (4, 6, 7), (4, 7, 5), (0, 4, 5), (0, 5, 1),
         (2, 3, 7), (2, 7, 6), (0, 2, 6), (0, 6, 4), (1, 5, 7), (1, 7, 3)]


def box_stl(path, lo, hi):
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    v = np.array([[lo[0] if i & 4 == 0 else hi[0], lo[1] if i & 2 == 0 else hi[1],
                   lo[2] if i & 1 == 0 else hi[2]] for i in range(8)])
    with open(path, 'wb') as f:
        f.write(b'box'.ljust(80, b'\0') + struct.pack('<I', len(FACES)))
        for a, b, c in FACES:
            f.write(struct.pack('<12fH', 0, 0, 0, *v[a], *v[b], *v[c], 0))
    return str(path)


PARAMS = dict(H_MIN=.2, H_MAX=1.5, FIELDS=[('dura', .3, .4, 1.), ('lead', .25, .8, .8), ('white', .4, 1., .6),
                                          ('canal', .5, 1., .5), ('fine', .3, .2, .8), ('coarse', 1., .5, 1.)])


class AnatomyCacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix='scs-cost-'))
        classes = [c for cs in REGION_CLASSES.values() for c in cs]
        bodies = {}
        for i, cls in enumerate(classes):
            # Nested and offset boxes spanning z 0..30, x/y 0..20.
            d = .6 * i
            bodies[cls] = [box_stl(self.tmp / ('%s.stl' % cls), (d, d, 0), (20 - d / 2, 20 - d, 30 - d))]
        self.bodies = bodies
        for p in (patch.dict(C.TISSUE_BODIES, bodies, clear=False),
                  patch.object(M, 'CACHE_DIR', str(self.tmp / 'cache'))):
            p.start()
            self.addCleanup(p.stop)

    def tearDown(self):
        import shutil
        shutil.rmtree(self.tmp, ignore_errors=True)

    def lead(self, x=9., z=10., name='a'):
        d = self.tmp / ('lead_' + name)
        d.mkdir(exist_ok=True)
        contacts = {k: box_stl(d / ('c%d.stl' % k), (x, 9, z + 4 * k), (x + 1.2, 10.2, z + 4 * k + 3))
                    for k in (1, 2)}
        return contacts, box_stl(d / 'ins.stl', (x + .1, 9.1, z - 2), (x + 1.1, 10.1, z + 14))

    def model(self, lead, **kw):
        return M.CostModel(*lead, grid=1.0, **kw)

    def assertSameModel(self, a, b):
        np.testing.assert_array_equal(a.points, b.points)
        self.assertEqual(sorted(a.dists), sorted(b.dists))
        for name in a.dists:
            np.testing.assert_array_equal(a.dists[name], b.dists[name], err_msg=name)
        for crop in (0, 3., 8.):
            p = dict(PARAMS, CROP_MM=crop)
            self.assertEqual(a.estimate(p), b.estimate(p), 'crop %g' % crop)
            np.testing.assert_array_equal(a.extent.box(crop, 1.0), b.extent.box(crop, 1.0))

    def test_cached_model_is_the_full_model(self):
        lead = self.lead()
        full = self.model(lead, cache=False)
        first = self.model(lead)                  # builds the cache
        self.assertSameModel(first, full)
        with patch.object(M, '_clouds', side_effect=AssertionError('read the anatomy again')):
            again = self.model(lead)
        self.assertTrue(again.cache_hit)
        self.assertSameModel(again, full)
        # Another lead reuses the same anatomy and still matches its own full model.
        moved = self.lead(x=6., z=7., name='b')
        with patch.object(M, '_clouds', side_effect=AssertionError('read the anatomy again')):
            cached = self.model(moved)
        self.assertTrue(cached.cache_hit)
        self.assertSameModel(cached, self.model(moved, cache=False))

    def test_a_lead_outside_the_cached_box_is_computed_in_full(self):
        self.model(self.lead())                   # cache built
        outside = self.lead(x=19.5, z=24., name='out')
        m = self.model(outside)
        self.assertFalse(m.cache_hit)
        self.assertSameModel(m, self.model(outside, cache=False))

    def test_a_held_lock_times_out_into_the_full_computation(self):
        import fcntl
        lead = self.lead()
        key = M._anatomy_key(M.DENSIFY_FACTOR, 1.0, 1.0)[:24]
        (self.tmp / 'cache').mkdir()
        with open(self.tmp / 'cache' / ('anatomy_%s.npz.lock' % key), 'w') as held, \
                patch.object(M, 'LOCK_WAIT_S', 1):
            fcntl.flock(held, fcntl.LOCK_EX)
            m = self.model(lead)
        self.assertFalse(m.cache_hit)
        self.assertSameModel(m, self.model(lead, cache=False))

    def test_changed_anatomy_gets_its_own_cache(self):
        lead = self.lead()
        self.model(lead)
        box_stl(self.bodies['dura'][0], (0, 0, 0), (20, 20, 28))
        m = self.model(lead)
        self.assertEqual(len(list((self.tmp / 'cache').glob('anatomy_*.npz'))), 2)
        self.assertSameModel(m, self.model(lead, cache=False))


class CalibrationTests(unittest.TestCase):
    def test_pilot_meshes(self):
        # 3a3f7162: 413.9 M tets, 141.0 GB peak, 51 min on 24 smp cores.
        n = 413.9e6
        likely = M.RAM_BASE_GB + n * M.BYTES_PER_TET / 1e9
        self.assertAlmostEqual(likely, 140.6, delta=1.)
        est = dict(n_tets=n, ram_gb_lo=likely, ram_gb_hi=M.RAM_MARGIN * likely, mesh_seconds=n / M.TETS_PER_SEC,
                   cluster_job_seconds=M.CLUSTER_JOB_BASE_S + n / M.CLUSTER_TETS_PER_SEC)
        self.assertAlmostEqual(est['cluster_job_seconds'] / 60, 50.7, delta=1.)
        sev, text = M.describe(est, 600., 'HPC allocation')
        self.assertEqual(sev, 'ok')
        self.assertIn('414 M tets', text)
        self.assertIn('141–211 GB RAM', text)
        self.assertIn('job ~51 min', text)
        sev, text = M.describe(est, 30.)
        self.assertEqual(sev, 'danger')
        self.assertIn('gmsh ~', text)


if __name__ == '__main__':
    unittest.main()
