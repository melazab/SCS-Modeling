"""field_section.images and scs_sections against fields known exactly.

A linear potential is exact in P1 and in gradient recovery, and its second
differences vanish; a quadratic one along x has d2V/dx2 = 2 a everywhere, and
its second difference over D is exact for any D once V is exact, so on a cube
whose nodes carry x^2 the error is the P1 interpolation error, O(h^2)."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import field_section as FS
import scs_sections as SS


def cube(n=8, size=10.0):
    """[0, size]^3 mm, n^3 cells, six tetrahedra each (Kuhn: conforming)."""
    g = np.linspace(0.0, size, n + 1)
    X, Y, Z = np.meshgrid(g, g, g, indexing='ij')
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    idx = lambda i, j, k: (i * (n + 1) + j) * (n + 1) + k
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    tets = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for p in perms:
                    c = [i, j, k]
                    path = [tuple(c)]
                    for ax in p:
                        c[ax] += 1
                        path.append(tuple(c))
                    tets.append([idx(*q) for q in path])
    return nodes, np.array(tets, np.int64)


def axial(z=5.0, extent=(2.0, 8.0, 2.0, 8.0)):
    return SS.spec('axial_test', 'axial', (0.0, 0.0, z), (0, 0, 1), (1, 0, 0), (0, 1, 0), extent)


class ImageTests(unittest.TestCase):
    def setUp(self):
        self.nodes, self.tets = cube()
        self.labels = np.zeros(len(self.tets), np.int16)

    def images(self, V, plane, delta=1.0):
        return FS.images(self.nodes, self.tets, self.labels, V, plane, delta, 1e4, 0.05, None, log=lambda m: None)

    def test_linear_potential_is_exact(self):
        g = np.array([0.3, -0.2, 0.5])                      # V/mm
        vals, lab, u, v, step = self.images(self.nodes @ g, axial())
        uu, vv = np.meshgrid(u, v)
        np.testing.assert_allclose(vals['V'], 0.3 * uu - 0.2 * vv + 0.5 * 5.0, atol=1e-9)
        np.testing.assert_allclose(vals['E'], np.linalg.norm(g) * 1e3, rtol=1e-6)   # float32 images
        for q in ('d2x', 'd2y', 'd2z'):
            np.testing.assert_allclose(vals[q], 0.0, atol=1e-3)
        self.assertTrue((lab == 0).all())
        self.assertTrue(np.isnan(vals['d2s']).all())       # no cord frame given

    def test_quadratic_second_difference(self):
        """P1 interpolation of a x^2 is off by at most a h^2 / 4, so the second
        difference over D is within h^2 / (2 D^2) of 2a (relative)."""
        a, n, delta = 0.02, 16, 1.35                         # V/mm^2: d2V/dx2 = 2a 1e6 V/m^2
        self.nodes, self.tets = cube(n)
        self.labels = np.zeros(len(self.tets), np.int16)
        vals, *_ = self.images(a * self.nodes[:, 0] ** 2, axial(extent=(3.0, 7.0, 3.0, 7.0)), delta=delta)
        h = 10.0 / n
        err = np.abs(vals['d2x'] / (2 * a * 1e6) - 1).max()
        self.assertLess(err, h ** 2 / (2 * delta ** 2))
        np.testing.assert_allclose(vals['d2y'], 0.0, atol=1e-3)
        np.testing.assert_allclose(vals['E'] / 1e3, 2 * a * np.abs(np.meshgrid(*FS.grid(axial(extent=(3.0, 7.0, 3.0, 7.0)), 1e4, 0.05)[1:3])[0]), rtol=0.05)

    def test_grid_budget_and_extent(self):
        pts, u, v, step = FS.grid(axial(extent=(0.0, 100.0, 0.0, 50.0)), 1e4, 0.05)
        self.assertLessEqual(len(u) * len(v), 1.05e4)
        self.assertAlmostEqual(u[0], 0.0)
        self.assertLessEqual(u[-1], 100.0 + 1e-9)
        self.assertGreater(u[-1], 100.0 - step)
        np.testing.assert_allclose(pts[0, :, 0], u)
        np.testing.assert_allclose(pts[:, 0, 1], v)
        _, u, v, step = FS.grid(axial(extent=(0.0, 1.0, 0.0, 1.0)), 1e6, 0.05)
        self.assertAlmostEqual(step, 0.05)

    def test_outside_the_mesh_is_nan(self):
        vals, lab, *_ = self.images(self.nodes[:, 0], axial(extent=(-3.0, 3.0, 2.0, 4.0)))
        u = np.arange(lab.shape[1]) * 0.05 - 3.0
        self.assertTrue((lab[:, u < -0.01] == -1).all())
        self.assertTrue(np.isnan(vals['V'][:, u < -0.01]).all())
        self.assertTrue(np.isfinite(vals['V'][:, u > 0.01]).all())


class SectionFileTests(unittest.TestCase):
    def test_round_trip_display_and_texcoords(self):
        nodes, tets = cube()
        V = nodes @ np.array([0.3, -0.2, 0.5])
        labels = np.zeros(len(tets), np.int16)
        plane = axial()
        vals, lab, u, v, step = FS.images(nodes, tets, labels, V, plane, 1.0, 1e4, 0.05, None, log=lambda m: None)
        packed, scales = FS.pack(vals)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'x.npz')
            np.savez(path, **packed, label=lab, u=u.astype(np.float32), v=v.astype(np.float32), step_mm=step,
                     scales=json.dumps(scales), order=np.array(['white']), plane=json.dumps(plane), delta_mm=1.0)
            sec = SS.Section(path)
        np.testing.assert_allclose(sec.values('V'), vals['V'], rtol=2e-3)
        np.testing.assert_allclose(sec.display('V', -2.0), -2e-3 * vals['V'] * 1e3, rtol=2e-3)   # mV
        np.testing.assert_allclose(sec.display('E', -2.0), 2e-3 * vals['E'], rtol=2e-3)          # V/m, |amp|
        # pixel centres land on texel centres; the image's corners on 0 and 1
        tc = sec.texcoords([(u[0], v[0], 5.0), (u[-1], v[-1], 5.0), (u[0] - step / 2, v[0] - step / 2, 5.0)])
        np.testing.assert_allclose(tc[0], [0.5 / len(u), 0.5 / len(v)])
        np.testing.assert_allclose(tc[1], [1 - 0.5 / len(u), 1 - 0.5 / len(v)])
        np.testing.assert_allclose(tc[2], [0.0, 0.0], atol=1e-12)
        img = SS.rgba(sec, 'V', 1.0, 1.0)
        self.assertEqual(img.shape, (len(v), len(u), 4))
        self.assertEqual(img.dtype, np.uint8)

    def test_colours(self):
        self.assertAlmostEqual(float(SS.normalise(np.array([0.0]), 'V', 1.0)[0]), 0.5)
        self.assertAlmostEqual(float(SS.normalise(np.array([-5.0]), 'd2z', 1.0)[0]), 0.0)
        t = SS.normalise(np.array([10.0, 5.0, 0.0, 20.0, np.nan]), 'E', 10.0)
        np.testing.assert_allclose(t[:4], [1.0, 0.5, 0.0, 1.0])
        self.assertTrue(np.isnan(t[4]))
        lut = SS.lut()
        np.testing.assert_array_equal(lut[0], [0, 0, 255, 255])       # blue at the minimum
        np.testing.assert_array_equal(lut[-1], [255, 0, 0, 255])      # red at the maximum
        mid = lut[128]                                                 # ground is green
        self.assertTrue(mid[1] > 240 and mid[0] < 20 and mid[2] < 20, mid)

    def test_unit_montage(self):
        w, amp = SS.unit_montage({3: 1.5, 5: -1.5, 1: 0.0})
        self.assertEqual(w, {3: 1.0, 5: -1.0})
        self.assertEqual(amp, 1.5)
        w2, amp2 = SS.unit_montage({3: -0.5, 5: 0.5})            # the same pattern, phase-flipped
        self.assertEqual(SS.montage_key(w2), SS.montage_key({3: 1.0, 5: -1.0}))
        self.assertEqual(amp2, -0.5)
        self.assertNotEqual(SS.montage_key({3: 1.0, 5: -0.5, 6: -0.5}), SS.montage_key(w))
        with self.assertRaises(ValueError):
            SS.unit_montage({1: 0.0})

    def test_keys_and_extent(self):
        self.assertEqual(SS.axial_key(93.46), 'axial_s093.5')
        self.assertEqual(SS.sagittal_key(-1.25), 'sagittal_x-01.2')
        self.assertEqual(SS.coronal_key(93.46, 2.0), 'coronal_s093.5_v+02.0')
        self.assertEqual(FS.section_name('axial_s093.5', 'abc', True), 'axial_s093.5__abc_bg.npz')
        ext = SS.extent_of([np.array([[1.0, 2.0, 0.0], [3.0, -1.0, 0.0]])], (0, 0, 0), (1, 0, 0), (0, 1, 0), pad=1.0)
        self.assertEqual(ext, [0.0, 4.0, -2.0, 3.0])
        self.assertIsNone(SS.extent_of([], (0, 0, 0), (1, 0, 0), (0, 1, 0)))


if __name__ == '__main__':
    unittest.main()
