"""field_views: gradient recovery reproduces known derivatives, montages map
onto per-contact and case solutions, and the cord frame round-trips."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import field_views as F
from cord_frame import Frame


def kuhn_box(n, h):
    """A cube of n^3 cells of size h, each split into the six Kuhn tetrahedra."""
    idx = np.arange((n + 1) ** 3).reshape(n + 1, n + 1, n + 1)
    g = np.mgrid[0:n + 1, 0:n + 1, 0:n + 1].reshape(3, -1).T * h
    corner = lambda i, j, k, d: idx[i + d[0], j + d[1], k + d[2]]
    paths = [((1, 0, 0), (0, 1, 0), (0, 0, 1)), ((1, 0, 0), (0, 0, 1), (0, 1, 0)),
             ((0, 1, 0), (1, 0, 0), (0, 0, 1)), ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
             ((0, 0, 1), (1, 0, 0), (0, 1, 0)), ((0, 0, 1), (0, 1, 0), (1, 0, 0))]
    tets = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for p in paths:
                    c = np.zeros(3, int)
                    t = [corner(i, j, k, c)]
                    for step in p:
                        c = c + step
                        t.append(corner(i, j, k, c))
                    tets.append(t)
    return g.astype(float), np.array(tets)


class RecoveryTests(unittest.TestCase):
    def setUp(self):
        self.h, self.n = 0.25, 12
        self.nodes, self.tets = kuhn_box(self.n, self.h)
        lo, hi = 2 * self.h + 1e-9, self.n * self.h - 2 * self.h - 1e-9
        self.inner = np.all((self.nodes >= lo) & (self.nodes <= hi), axis=1)     # two rings in

    def test_linear_fields_are_exact_everywhere(self):
        V = 3 * self.nodes[:, 0] - 2 * self.nodes[:, 1] + 0.5 * self.nodes[:, 2]
        G = F.recover(self.nodes, self.tets, V)
        np.testing.assert_allclose(G, np.tile([3, -2, 0.5], (len(V), 1)), atol=1e-12)

    def test_quadratic_gradient_inside(self):
        x, y, z = self.nodes.T
        V = z ** 2 + 0.5 * x * z - y ** 2
        t = np.tile([0., 0., 1.], (len(V), 1))
        q = F.smooth_quantities(self.nodes, self.tets, V, t)
        exact_grad = np.column_stack([0.5 * z, -2 * y, 2 * z + 0.5 * x])
        G = F.recover(self.nodes, self.tets, V)
        one_in = np.all((self.nodes >= self.h - 1e-9) & (self.nodes <= (self.n - 1) * self.h + 1e-9), axis=1)
        np.testing.assert_allclose(G[one_in], exact_grad[one_in], atol=1e-9)
        np.testing.assert_allclose(q['Es'][one_in], -1e3 * exact_grad[one_in, 2], atol=1e-6)
        np.testing.assert_allclose(q['E'][one_in], 1e3 * np.linalg.norm(exact_grad[one_in], axis=1), rtol=1e-9)

    def test_second_difference_converges_on_an_irregular_mesh(self):
        from field import TetField
        f = lambda p: np.sin(1.3 * p[:, 2]) + 0.2 * p[:, 0] * p[:, 2] + 0.3 * p[:, 1] ** 2
        rng = np.random.default_rng(1)
        pts = rng.uniform(0.7, 1.3, size=(400, 3))
        tan = np.tile([0., 0., 1.], (len(pts), 1))
        D = 0.4
        exact = (f(pts + D * tan) - 2 * f(pts) + f(pts - D * tan)) / (D * 1e-3) ** 2
        errs = []
        for n in (8, 16, 32):
            nodes, tets = kuhn_box(n, 2.0 / n)
            edge = np.any((nodes < 1e-9) | (nodes > 2 - 1e-9), axis=1)
            nodes = nodes + np.where(edge[:, None], 0, rng.normal(scale=0.08 * 2.0 / n, size=nodes.shape))
            tf = TetField(nodes, tets, f(nodes)[None])
            errs.append(np.abs(F.second_difference(tf, pts, tan, D) - exact).max() / np.abs(exact).max())
        self.assertLess(errs[1], 0.5 * errs[0], errs)          # O(h^2 / D^2): a quarter per halving
        self.assertLess(errs[2], 0.5 * errs[1], errs)
        self.assertLess(errs[2], 0.05, errs)


class MontageTests(unittest.TestCase):
    def test_per_contact_and_case_solutions(self):
        ids = [1, 2, 3, 4, 5]
        np.testing.assert_array_equal(F.montage_coefficients(ids, {3: 1, 5: -1}), [0, 0, 1, 0, -1])
        basis = [[0, 0, 1, 0, -1]]
        np.testing.assert_allclose(F.montage_coefficients(ids, {3: 2, 5: -2}, basis), [2])
        two = [[0, 0, 1, 0, -1], [1, -1, 0, 0, 0]]
        np.testing.assert_allclose(F.montage_coefficients(ids, {3: 1, 5: -1, 1: 1, 2: -1}, two), [1, 1])
        for w, b in (({3: 1, 4: -1}, basis), ({3: 1, 5: -0.5}, None), ({9: 1, 3: -1}, None)):
            with self.assertRaises(ValueError):
                F.montage_coefficients(ids, w, b)
        self.assertEqual(F.parse_weights('3:1,5:-1'), {3: 1.0, 5: -1.0})


class FrameTests(unittest.TestCase):
    def test_project_inverts_point_on_a_curved_centreline(self):
        s = np.linspace(0, 100, 401)
        ang = s / 300.0                                   # bends in the y-z plane, like the cord
        P = np.column_stack([np.full_like(s, 56.4), 300 * (1 - np.cos(ang)), 300 * np.sin(ang)])
        T = np.column_stack([np.zeros_like(s), np.sin(ang), np.cos(ang)])
        fr = Frame(s, P, T)
        su = np.array([[30.0, 1.5, -2.0], [62.5, -3.0, 4.0]])
        p = fr.point(su[:, 0], su[:, 1], su[:, 2])
        back = np.column_stack(fr.project(p))
        np.testing.assert_allclose(back, su, atol=2e-3)


if __name__ == '__main__':
    unittest.main()
