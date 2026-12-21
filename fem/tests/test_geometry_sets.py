"""Anatomy sets (fem/scripts/geometry_sets.py): the extended model and RADO's own keep the paths every existing
run's provenance was hashed from, the normal T6-T11 set resolves for the mesher and the lead tools, and a document
that shows one set is refused in a FreeCAD session of another.

Each set is read in a fresh interpreter, because config.py and anatomy.py choose theirs from SCS_GEOMETRY when
imported. Checks that need a built set skip when it is missing (a fresh clone has only STL_files/).
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import types
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'fem' / 'scripts'))
import geometry_sets as GS  # noqa: E402

NORMAL = 'normal_t6_t11_conformal'
BUILT = {name: os.path.isdir(GS.path(name, 'stl')) for name in GS.SETS}


def run_py(code, geometry=None):
    """The last stdout line of `code`, parsed as JSON, run from the repository with SCS_GEOMETRY set (or unset)."""
    env = dict(os.environ)
    env.pop('SCS_GEOMETRY', None)
    if geometry:
        env['SCS_GEOMETRY'] = geometry
    r = subprocess.run([sys.executable, '-c', code], cwd=str(ROOT), env=env, capture_output=True, text=True)
    if r.returncode:
        raise AssertionError(r.stderr[-3000:])
    return json.loads(r.stdout.strip().splitlines()[-1])


def doc(label='', meta=None):
    return types.SimpleNamespace(Label=label, Name=label.replace('-', '_'), Meta=dict(meta or {}))


class RegistryTests(unittest.TestCase):
    def test_extended_and_rado_resolve_where_they_always_did(self):
        # Hashed into every mesh's and solution's provenance: moving one orphans every run made on it.
        self.assertEqual(GS.DEFAULT, 'rado_up4_conformal')
        self.assertEqual(GS.path('rado_up4_conformal', 'stl'), str(ROOT / 'fem/out/geometry/rado_up4_conformal'))
        self.assertEqual(GS.path('rado', 'stl'), str(ROOT / 'STL_files'))
        for name in ('rado_up4_conformal', 'rado'):
            self.assertEqual(GS.path(name, 'centreline'), str(ROOT / 'fem/out/geometry/rado_up4/centreline.json'))
            self.assertEqual(GS.path(name, 'lead_data'), str(ROOT / 'src/freecad'))
            self.assertTrue(GS.SETS[name]['drg_leads'])

    def test_every_set_is_complete(self):
        keys = {'label', 'stl', 'centreline', 'lead_set', 'lead_bodies', 'lead_data', 'drg_leads', 'atlas',
                'family', 'build'}
        for name, rec in GS.SETS.items():
            self.assertEqual(set(rec), keys, name)
        self.assertEqual(len({rec['lead_set'] for rec in GS.SETS.values()}), len(GS.SETS))
        self.assertEqual(GS.SETS['rado']['family'], GS.SETS['rado_up4_conformal']['family'])
        self.assertNotEqual(GS.SETS[NORMAL]['family'], GS.SETS['rado_up4_conformal']['family'])

    def test_selection(self):
        self.assertEqual(GS.selected({}), GS.DEFAULT)
        self.assertEqual(GS.selected({'SCS_GEOMETRY': 'rado'}), 'rado')
        self.assertEqual(GS.selected({'SCS_GEOMETRY': NORMAL}), NORMAL)
        with self.assertRaises(ValueError):
            GS.selected({'SCS_GEOMETRY': 'rado_up5'})

    def test_live_switch_reloads_config_and_anatomy_in_place(self):
        code = (
            "import json, sys; sys.path.insert(0, 'fem/scripts'); sys.path.insert(0, 'src/freecad'); "
            "import config as C, anatomy as A, scs_anatomy_switch as SW; "
            "before = [C.GEOMETRY, A.GEOMETRY, A.NAME]; "
            "SW.reload_anatomy_modules('rado'); "
            "after = [C.GEOMETRY, A.GEOMETRY, A.NAME]; "
            "print(json.dumps([before, after]))"
        )
        start = NORMAL if BUILT[NORMAL] else 'rado'
        before, after = run_py(code, start)
        self.assertEqual(before[0], start)
        self.assertEqual(after, ['rado', 'rado', 'rado'])

    def test_a_document_is_judged_by_what_it_declares_not_its_name(self):
        normal = doc(label='three leads', meta={GS.META_KEY: NORMAL})
        extended = doc(label='NBF_RADO-SCS_normal_but_really_extended', meta={GS.META_KEY: 'rado_up4_conformal'})
        self.assertEqual(GS.declared(normal), NORMAL)
        self.assertIsNone(GS.declared(doc(label='NBF_RADO-SCS_normal')))       # a name declares nothing
        self.assertIsNone(GS.document_mismatch(extended, 'rado_up4_conformal'))
        self.assertIsNone(GS.document_mismatch(extended, 'rado'))               # same anatomy, same coordinates
        self.assertIsNone(GS.document_mismatch(normal, NORMAL))
        self.assertIsNone(GS.document_mismatch(doc(label='NBF_RADO-SCS_normal'), 'rado_up4_conformal'))
        self.assertIn('open the document on its own', GS.document_mismatch(normal, 'rado_up4_conformal'))
        self.assertIn(GS.SETS['rado_up4_conformal']['label'], GS.document_mismatch(extended, NORMAL))
        self.assertIn('does not know', GS.document_mismatch(doc(meta={GS.META_KEY: 'rado_up9'}), NORMAL))


def fcstd(folder, name, document_meta=None, object_meta=None):
    """A minimal .FCStd: a zip whose Document.xml has the document's Meta map (and an object's, to be ignored)."""
    import zipfile

    def meta_xml(items):
        return ('<Property name="Meta" type="App::PropertyMap" status="1"><Map count="%d">%s</Map></Property>'
                % (len(items), ''.join('<Item key="%s" value="%s"/>' % kv for kv in items.items())))
    xml = ('<?xml version="1.0" encoding="utf-8"?><Document SchemaVersion="4"><Properties Count="1">%s</Properties>'
           '<Objects Count="1"/><ObjectData Count="1"><Object name="G"><Properties Count="1">%s</Properties></Object>'
           '</ObjectData></Document>' % (meta_xml(document_meta or {}), meta_xml(object_meta or {})))
    path = os.path.join(folder, name)
    with zipfile.ZipFile(path, 'w') as z:
        z.writestr('Document.xml', xml)
    return path


class DeclarationTests(unittest.TestCase):
    """What the SCS add-on reads from a document before FreeCAD opens it (fem/freecad_startup/scs_bootstrap.py)."""

    def setUp(self):
        import tempfile
        self.tmp = tempfile.mkdtemp(prefix='scs-sets-')

    def test_read_from_the_file_without_freecad(self):
        self.assertEqual(GS.declared_in_file(fcstd(self.tmp, 'a.FCStd', {GS.META_KEY: NORMAL})), NORMAL)
        self.assertIsNone(GS.declared_in_file(fcstd(self.tmp, 'b.FCStd', {'Author': 'x'})))
        self.assertIsNone(GS.declared_in_file(fcstd(self.tmp, 'c.FCStd', {}, {GS.META_KEY: NORMAL})))
        bad = os.path.join(self.tmp, 'd.FCStd')
        open(bad, 'w').write('not a zip')
        self.assertIsNone(GS.declared_in_file(bad))
        self.assertIsNone(GS.declared_in_file(os.path.join(self.tmp, 'missing.FCStd')))

    def test_the_committed_normal_document_declares_its_set(self):
        self.assertEqual(GS.declared_in_file(str(ROOT / 'NBF_RADO-SCS_model.FCStd')), NORMAL)

    def test_startup_selection(self):
        normal = fcstd(self.tmp, 'mine.FCStd', {GS.META_KEY: NORMAL})
        plain = fcstd(self.tmp, 'plain.FCStd')
        env = {}
        self.assertEqual(GS.select_for_files(['--single-instance', normal, plain], env)[0], NORMAL)
        self.assertEqual(env, {'SCS_GEOMETRY': NORMAL})
        env = {'SCS_GEOMETRY': 'rado'}                       # set by hand: it wins, and says so
        chosen, what = GS.select_for_files([normal], env)
        self.assertIsNone(chosen)
        self.assertEqual(env, {'SCS_GEOMETRY': 'rado'})
        self.assertIn('is set', what)
        env = {}                                             # two declarations that disagree: the default
        other = fcstd(self.tmp, 'other.FCStd', {GS.META_KEY: 'rado_up4_conformal'})
        self.assertIsNone(GS.select_for_files([normal, other], env)[0])
        self.assertEqual(env, {})
        env = {}                                             # nothing declared: nothing chosen, nothing said
        self.assertEqual(GS.select_for_files([plain, '/no/such.FCStd', 'script.py'], env), (None, ''))
        self.assertEqual(env, {})
        unknown = fcstd(self.tmp, 'unknown.FCStd', {GS.META_KEY: 'rado_up9'})
        self.assertIsNone(GS.select_for_files([unknown], env)[0])
        self.assertEqual(env, {})


class LeadToolSetTests(unittest.TestCase):
    """src/freecad/anatomy.py follows the same switch; pure Python, so no set has to exist."""
    CODE = ("import json, sys; sys.path.insert(0, 'src/freecad'); import anatomy as a; "
            "print(json.dumps([a.GEOMETRY, a.NAME, a.STL_DIR, a.DATA_DIR, a.DRG_LEADS]))")

    def check(self, geometry, name, stl, data, drg):
        got = run_py(self.CODE, geometry)
        self.assertEqual(got, [geometry or GS.DEFAULT, name, str(ROOT / stl), str(ROOT / data), drg])

    def test_extended(self):
        self.check(None, 'rado_up4', 'fem/out/geometry/rado_up4', 'src/freecad', True)

    def test_rado(self):
        self.check('rado', 'rado', 'STL_files', 'src/freecad', True)

    def test_normal(self):
        self.check(NORMAL, 'normal_t6_t11', 'fem/out/geometry/normal_t6_t11_assembled',
                   'src/freecad/sets/normal_t6_t11', False)


@unittest.skipUnless(BUILT[NORMAL], 'the normal T6-T11 set is not built')
class NormalSetTests(unittest.TestCase):
    def test_config_classifies_every_body_without_vessels(self):
        got = run_py("import json, sys; sys.path.insert(0, 'fem/scripts'); import config as C; "
                     "print(json.dumps(dict(order=list(C.ANATOMY_ORDER), unmatched=C.UNMATCHED_STL, "
                     "centreline=C.FIBRE_CENTRELINE, primary=sorted(C.TISSUE_STL), stl=C.STL)))", NORMAL)
        self.assertNotIn('blood', got['order'])
        self.assertEqual(got['unmatched'], [])
        self.assertEqual(got['primary'], ['csf', 'dura', 'epidural', 'grey', 'white'])
        self.assertEqual(got['centreline'], GS.path(NORMAL, 'centreline'))
        self.assertEqual(got['stl'], GS.path(NORMAL, 'stl'))

    def test_size_field_regions_skip_a_missing_class(self):
        # mesh_geometry's 'fine' region lists blood; a set with no vessels must still build its clouds.
        got = run_py("import json, sys; sys.path.insert(0, 'fem/scripts'); import numpy as np; "
                     "import mesh_geometry as G, build_mesh; "
                     "G.read_stl = lambda p: (np.zeros((3, 3)), np.array([[0, 1, 2]])); "
                     "build_mesh.densify = lambda v, t, h: np.zeros((1, 3)); "
                     "c, b = G.geometry(contact_stl={1: 'c'}, insulator_stl='i'); "
                     "print(json.dumps({k: len(v) for k, v in c.items()}))", NORMAL)
        self.assertGreater(got['fine'], 0)

    def test_lead_levels_are_the_sets_own(self):
        code = ("import json, sys; sys.path.insert(0, 'src/freecad'); import build_lead_config as b; "
                "c = b.parse_defaults_file(); print(json.dumps([sorted(c['levels']), c['levels'].get('T10'), "
                "b.DEFAULT_CORRIDOR]))")
        levels, t10, corridor = run_py(code, NORMAL)
        self.assertEqual([k for k in levels if '_' not in k], ['T10', 'T11', 'T6', 'T7', 'T8', 'T9'])
        self.assertIn('T5-T6_disc', levels)
        self.assertAlmostEqual(t10, 110.62, places=1)     # RADO's middle vertebra: paper T10
        self.assertEqual(corridor, str(ROOT / 'src/freecad/sets/normal_t6_t11/epidural_corridor.json'))

    def test_lead_discovery_refuses_the_other_anatomy(self):
        code = ("import json, sys, types; sys.path.insert(0, 'fem/scripts'); import live_lead as L; "
                "d = lambda s: types.SimpleNamespace(Label='t', Name='t', Objects=[], Meta={'SCS_GEOMETRY': s} if s else {}); "
                "print(json.dumps([L.find_live_lead(d('rado_up4_conformal'))['status'], "
                "L.find_live_lead(d('%s'))['status'], L.find_live_lead(d(''))['status']]))" % NORMAL)
        self.assertEqual(run_py(code, NORMAL), ['wrong_anatomy', 'none', 'none'])
        if BUILT[GS.DEFAULT]:
            self.assertEqual(run_py(code), ['none', 'wrong_anatomy', 'none'])


@unittest.skipUnless(BUILT[GS.DEFAULT], 'the extended set is not built')
class ExtendedSetTests(unittest.TestCase):
    def test_lead_levels_are_lead_defaults(self):
        code = ("import json, sys; sys.path.insert(0, 'src/freecad'); import build_lead_config as b; "
                "c = b.parse_defaults_file(); print(json.dumps([c['levels']['T10'], c['ventral_levels']['T6'], "
                "b.DEFAULT_CORRIDOR]))")
        t10, ventral_t6, corridor = run_py(code)
        self.assertEqual((t10, ventral_t6), (138.83, 258.03))
        self.assertEqual(corridor, str(ROOT / 'src/freecad/epidural_corridor.json'))


if __name__ == '__main__':
    unittest.main()
