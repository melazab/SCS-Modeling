import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import case_basis as B
import elmer_backend as E
import solve_cases as S
from element_batches import elements
from solve_resources import Resources
from test_elmer_backend import fixture


def sif_inputs(order=('contact1', 'contact2', 'contact3', 'contact4'), fibre=None):
    nodes, tets, labels = fixture()
    sigma = np.linspace(.5, 1.5, len(tets))
    vol = np.empty(len(tets))
    for start, v, _ in elements(nodes, tets, sigma):
        vol[start:start + len(v)] = v
    volumes = {k + 1: float(vol[labels == k].sum()) for k in range(4)}
    return list(order), labels, sigma, volumes


class CaseTextTests(unittest.TestCase):
    def test_one_unit_contact_is_the_backend_text_exactly(self):
        order, labels, sigma, volumes = sif_inputs()
        for contact in (1, 3):
            self.assertEqual(S.case_sif(order, labels, sigma, {contact: 1.0}, volumes, 2.5e-5, 7),
                             E.sif(order, labels, sigma, contact, volumes[contact], 2.5e-5, 7))

    def test_one_unit_contact_matches_with_fibre_bodies(self):
        order, labels, sigma, volumes = sif_inputs(('contact1', 'contact2', 'white', 'grey'))
        rng = np.random.default_rng(2)
        fibre = (np.where(labels == 2, rng.integers(0, 3, len(labels)), -1).astype(np.int16),
                 rng.normal(size=(3, 3)))
        self.assertEqual(S.case_sif(order, labels, sigma, {2: 1.0}, volumes, 3e-5, 4, fibre),
                         E.sif(order, labels, sigma, 2, volumes[2], 3e-5, 4, fibre))

    def test_bipole_has_one_source_per_contact_and_an_insulating_boundary(self):
        order, labels, sigma, volumes = sif_inputs()
        text = S.case_sif(order, labels, sigma, {1: 1.0, 3: -1.0}, volumes, 2.5e-5, 7)
        self.assertIn('Body Force 1\n  Current Source = %.17g\n' % (1 / volumes[1]), text)
        self.assertIn('Body Force 2\n  Current Source = %.17g\n' % (-1 / volumes[3]), text)
        self.assertIn('  Current Density = 0\n', text)
        self.assertEqual(text.count('  Body Force = '), 2)
        self.assertEqual(text.count('Linear System Convergence Tolerance = 1.0e-11'), 1)


class CaseBasisTests(unittest.TestCase):
    def test_bipoles_one_per_lead_by_lead_local_number(self):
        cmap = {str(i): [1 + (i - 1) // 8, 1 + (i - 1) % 8] for i in range(1, 17)}
        cases = B.bipoles(cmap, 3, 5)
        self.assertEqual([c['name'] for c in cases], ['lead1_3+5-', 'lead2_3+5-'])
        self.assertEqual([c['weights'] for c in cases], [[[3, 1.0], [5, -1.0]], [[11, 1.0], [13, -1.0]]])
        np.testing.assert_array_equal(B.matrix(cases, range(1, 17))[1, [10, 12]], [1, -1])

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, 'repeated'):
            B.normalized([dict(name='a', weights={1: 1}), dict(name='a', weights={2: 1})])
        with self.assertRaisesRegex(ValueError, 'plain file name'):
            B.normalized([dict(name='../x', weights={1: 1})])
        with self.assertRaisesRegex(ValueError, 'nonzero'):
            B.normalized([dict(name='a', weights={1: 0})])
        with self.assertRaisesRegex(ValueError, 'uses contact 9'):
            B.matrix(B.normalized([dict(name='a', weights={9: 1})]), [1, 2])
        with self.assertRaisesRegex(ValueError, 'not independent'):
            B.matrix(B.normalized([dict(name='a', weights={1: 1, 2: -1}),
                                   dict(name='b', weights={1: -2, 2: 2})]), [1, 2])

    def test_signature_covers_cases_and_falls_back_without_them(self):
        with tempfile.TemporaryDirectory() as run, \
                patch('artifacts.solution_signature', return_value='base'), \
                patch('artifacts.file_hash', return_value='code'):
            self.assertEqual(B.expected_signature(run, True), 'base')
            B.write_cases(run, [dict(name='lead1_3+5-', weights={3: 1, 5: -1})])
            one = B.expected_signature(run, True)
            self.assertNotEqual(one, 'base')
            B.write_cases(run, [dict(name='lead1_3+5-', weights={3: 1, 5: -1}),
                                dict(name='lead2_3+5-', weights={11: 1, 13: -1})])
            self.assertNotEqual(B.expected_signature(run, True), one)
            self.assertEqual(json.loads((Path(run) / B.CASES_FILE).read_text())['cases'][1]['weights'],
                             [[11, 1.0], [13, -1.0]])


@unittest.skipUnless((E.ELMER_BIN / 'ElmerSolver_mpi').exists(), 'Elmer installation required')
class CaseSolveTests(unittest.TestCase):
    def test_cases_equal_the_same_combination_of_unit_contact_fields(self):
        nodes, tets, labels = fixture()
        order = ['contact1', 'contact2', 'contact3', 'contact4']
        sigma = np.ones(len(tets))
        cases = [dict(name='bipole_1_3', weights={1: 1, 3: -1}), dict(name='unit_2', weights={2: 1})]
        with tempfile.TemporaryDirectory() as one, tempfile.TemporaryDirectory() as two, \
                Resources(2, 2) as resources:
            unit = E.solve_prepared(nodes, tets, labels, sigma, order, [1, 2, 3, 4], one, resources)
            got = S.solve_prepared(nodes, tets, labels, sigma, order, [1, 2, 3, 4], cases, two, resources)
            scale = abs(unit['phi']).max()
            np.testing.assert_allclose(got['phi'][0], unit['phi'][0] - unit['phi'][2], atol=1e-6 * scale)
            np.testing.assert_allclose(got['phi'][1], unit['phi'][1], atol=1e-6 * scale)
            np.testing.assert_array_equal(got['basis'], [[1, 0, -1, 0], [0, 1, 0, 0]])
            self.assertEqual(list(got['case_names']), ['bipole_1_3', 'unit_2'])
            self.assertLess(max(got['relative_residuals']), 1e-6)
            self.assertLess(max(abs(got['pin_reactions'])), 1e-6)
            sif = (Path(two) / 'case_bipole_1_3' / 'case.sif').read_text()
            self.assertEqual(sif.count('Current Source'), 2)
            # A second run finds both cases finished and reads them back.
            again = S.solve_prepared(nodes, tets, labels, sigma, order, [1, 2, 3, 4], cases, two, resources)
            np.testing.assert_array_equal(again['phi'], got['phi'])
            # V is the SOURCE/SINK (3, 5) bipole, which these cases do not hold.
            self.assertFalse(got['V'].any())

    def test_stand_in_is_restored_and_a_missed_call_is_caught(self):
        original = E.solve_prepared
        with S.solving_cases([dict(name='a', weights={1: 1})]):
            self.assertIsNot(E.solve_prepared, original)
        self.assertIs(E.solve_prepared, original)
        with patch.object(E, 'solve', return_value=dict(phi=None)):
            with self.assertRaisesRegex(RuntimeError, 'no longer calls'):
                S.solve(None, None, {}, None, False, None, None, None, [dict(name='a', weights={1: 1})])


class CaseSurfaceBasisTests(unittest.TestCase):
    def test_coefficients_single_combined_zero_and_refusal(self):
        basis = np.array([[1.0, -1.0, 0.0, 0.0], [0.0, 0.0, 1.0, -1.0]])
        names = ['dorsal', 'ventral']
        np.testing.assert_allclose(B.coefficients(basis, [2.0, -2.0, 0.0, 0.0], names), [2.0, 0.0])
        np.testing.assert_allclose(B.coefficients(basis, [0.0, 0.0, -0.5, 0.5], names), [0.0, -0.5])
        # Both leads simultaneously: linear combination of the two cases.
        np.testing.assert_allclose(B.coefficients(basis, [1.5, -1.5, 3.0, -3.0], names), [1.5, 3.0])
        # Zero currents (off-phase waveform frame).
        np.testing.assert_allclose(B.coefficients(basis, [0.0, 0.0, 0.0, 0.0], names), [0.0, 0.0])
        # Cross-lead montage is outside the span of the two per-lead bipoles.
        with self.assertRaisesRegex(ValueError, 'dorsal, ventral'):
            B.coefficients(basis, [1.0, 0.0, 0.0, -1.0], names)

    def test_surface_basis_and_montage_support_case_solutions(self):
        import artifacts
        import live_lead
        import scs_montage as M
        import surface_basis as SB
        nodes, tets, labels = fixture()
        # Two linear fields: phi_0 = 10*x + 2*y, phi_1 = -3*x + 7*z (exact for P1 + tissue_E).
        phi = np.vstack([10.0 * nodes[:, 0] + 2.0 * nodes[:, 1],
                         -3.0 * nodes[:, 0] + 7.0 * nodes[:, 2]])
        order = np.array(['white', 'contact2', 'contact3', 'contact4'])
        cases = B.normalized([dict(name='lead1_1+2-', weights={1: 1.0, 2: -1.0}),
                              dict(name='lead2_3+4-', weights={3: 1.0, 4: -1.0})])
        basis = B.matrix(cases, [1, 2, 3, 4])
        # A small dummy surface inside the fixture tetrahedra.
        verts = np.array([[0.25, 0.25, 0.25], [0.5, 0.25, 0.25], [0.25, 0.5, 0.25]])
        tris = np.array([[0, 1, 2]])
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            B.write_cases(str(run), cases)
            mesh_path = run / 'mesh.npz'
            mesh_path.write_bytes(b'dummy-mesh')
            mesh_sha = artifacts.file_hash(str(mesh_path))
            (run / 'mesh.npz.manifest.json').write_text(json.dumps(dict(sha256=mesh_sha, signature='m')))
            sol_sig = live_lead.solution_signature(str(run), True)
            self.assertEqual(sol_sig, B.expected_signature(str(run), True))
            sol = run / 'solution_bg.npz'
            artifacts.atomic_npz(str(sol), nodes=nodes, tets=tets, label=labels, order=order,
                                 phi=phi, V=np.zeros(len(nodes)), contact_ids=np.array([1, 2, 3, 4]),
                                 basis=basis, case_names=np.array([c['name'] for c in cases]))
            artifacts.publish(str(sol), sol_sig)
            self.assertTrue(live_lead.field_ready(str(run), True))
            with patch.object(M, 'surface_paths', return_value={'white': 'fake.stl'}), \
                    patch.object(M, 'read_surface', return_value=(verts, tris)):
                sb_path = SB.build(str(run), background=True)
                # Remove full solution and mesh (cluster-only workflow): surface basis + manifests remain.
                sol.unlink()
                mesh_path.unlink()
                M._CACHE.clear()
                M._BASIS.clear()
                self.assertEqual(live_lead.solution_signature(str(run), True), sol_sig)
                self.assertTrue(SB.valid(str(sol)))
                self.assertTrue(live_lead.field_ready(str(run), True))
                self.assertTrue(M.has_E(str(sol)))
                ok, msg = M.self_check(sol_npz=str(sol))
                self.assertTrue(ok, msg)
                self.assertIn('lead1_1+2-', msg)
                # Plot both leads simultaneously: 2 mA on lead 1 + 3 mA on lead 2 -> 0.002*phi_0 + 0.003*phi_1.
                currents_mA = [2.0, -2.0, 3.0, -3.0]
                _, _, V = M.sample_tissue('white', currents_mA, sol_npz=str(sol), surface_path='fake.stl')
                want_V = 0.002 * (10.0 * verts[:, 0] + 2.0 * verts[:, 1]) + 0.003 * (-3.0 * verts[:, 0] + 7.0 * verts[:, 2])
                np.testing.assert_allclose(V, want_V, rtol=1e-6, atol=1e-9)
                _, _, Emag = M.sample_tissue_E('white', currents_mA, sol_npz=str(sol), surface_path='fake.stl')
                grad_V_per_mm = 0.002 * np.array([10.0, 2.0, 0.0]) + 0.003 * np.array([-3.0, 0.0, 7.0])
                want_E = np.linalg.norm(grad_V_per_mm * 1000.0)
                np.testing.assert_allclose(Emag, want_E, rtol=1e-5)
                # Zero currents (off-phase frame).
                _, _, V0 = M.sample_tissue('white', [0.0, 0.0, 0.0, 0.0], sol_npz=str(sol), surface_path='fake.stl')
                np.testing.assert_array_equal(V0, np.zeros(len(verts)))
                # Out-of-span montage is rejected clearly.
                with self.assertRaisesRegex(ValueError, 'not a combination of the solved cases'):
                    M.sample_tissue('white', [1.0, 0.0, 0.0, -1.0], sol_npz=str(sol), surface_path='fake.stl')
                self.assertTrue(Path(sb_path).is_file())


if __name__ == '__main__':
    unittest.main()
