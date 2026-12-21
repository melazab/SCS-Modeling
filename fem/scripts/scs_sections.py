"""Field on cut, FreeCAD side: the Cross-section viewer's field images.

The viewer fills each visible body's exact cut face (its own STL, cut by the
plane). With Field on cut it paints those faces with an image of the field
instead of the tissue colour, so the picture is the geometry shown in FreeCAD,
coloured by the field, and nothing else: no solver elements, no window.
field_section.py makes the images where the solution is; this module names
the planes and montages (so the viewer and the worker agree on files), writes
the request, and turns an image into colours.

Images are per A of a unit montage (the montage's currents scaled so the
largest is +1). The montage's amplitude and waveform phase scale it here, so
only a new montage pattern needs a new image.

Colours: FreeCAD's own colour bar (blue, cyan, green, yellow, red: FEM's
default gradient), so the cut matches the Potential Visualizer's surfaces.
Signed quantities (potential, second differences) are symmetric about zero,
so green is ground (0); |E| runs from blue at 0 to red at the limit.
Automatic limits come from the spinal cord's pixels (white and gray matter),
where the fibers are, using FreeCAD's symmetric colormap (green at ground).

Numpy only (plus matplotlib's colour maps): tested outside FreeCAD in
fem/tests/test_field_section.py.
"""
import hashlib
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import field_section as FS

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'field_section.py')
DELTA_MM = 1.35             # second differences over the MRG internode of a 12.8 um fiber
MAX_PIXELS = 3e6
MIN_STEP_MM = 0.05
EXTENT_PAD_MM = 2.0         # the image reaches this far past the outermost outline
NO_DATA = (217, 217, 217, 255)     # pixels the mesh does not reach
LEGACY_PIPE = 'SCS_FieldSection'   # the FEM pipeline older viewers drew the cut into
CORD = ('white', 'grey')

# key, menu text, unit shown, factor from the image's SI unit to it, signed
QUANTITIES = (
    ('V', 'Potential', 'mV', 1e3, True),
    ('E', 'Electric field |E|', 'V/m', 1.0, False),
    ('d2x', '∂²V/∂x²  (left–right)', 'kV/m²', 1e-3, True),
    ('d2y', '∂²V/∂y²  (anterior–posterior)', 'kV/m²', 1e-3, True),
    ('d2z', '∂²V/∂z²  (rostral–caudal)', 'kV/m²', 1e-3, True),
    ('d2s', '∂²V/∂s²  along the cord', 'kV/m²', 1e-3, True),
)
QUANTITY = {q[0]: q for q in QUANTITIES}


# -- planes ------------------------------------------------------------------
def axial_key(s):
    return 'axial_s%05.1f' % round(float(s), 1)


def sagittal_key(offset):
    return 'sagittal_x%+05.1f' % round(float(offset), 1)


def coronal_key(s, offset):
    return 'coronal_s%05.1f_v%+05.1f' % (round(float(s), 1), round(float(offset), 1))


def spec(key, kind, point, normal, u, v, extent):
    """A plane for field_section.py: point, normal and the image axes u, v in
    model mm; extent [u_min, u_max, v_min, v_max] mm from point."""
    vec = lambda x: [float(c) for c in x]
    return dict(key=key, kind=kind, point=vec(point), normal=vec(normal), u=vec(u), v=vec(v),
                extent=[float(e) for e in extent])


def extent_of(loops, point, u, v, pad=EXTENT_PAD_MM):
    """[u_min, u_max, v_min, v_max] of outlines (each (k, 3)) in the plane's
    axes, padded; None without outlines."""
    if not loops:
        return None
    P = np.vstack(loops) - np.asarray(point, float)
    a, b = P @ np.asarray(u, float), P @ np.asarray(v, float)
    return [float(a.min() - pad), float(a.max() + pad), float(b.min() - pad), float(b.max() + pad)]


# -- montages ----------------------------------------------------------------
def unit_montage(currents):
    """({contact id: weight}, the largest current) for currents {id: mA}: the
    weights are the currents over the largest in magnitude (the first of equals),
    so it is +1 and a scaled or phase-flipped montage keeps its weights."""
    ids = sorted(int(i) for i in currents)
    c = np.array([float(currents[i]) for i in ids])
    if not np.any(c):
        raise ValueError('every contact is at 0 mA')
    k = int(np.argmax(np.abs(c)))
    w = c / c[k]
    return {i: round(float(x), 9) for i, x in zip(ids, w) if x != 0}, float(c[k])


def montage_key(weights):
    text = json.dumps(sorted((int(i), float(w)) for i, w in weights.items()))
    return hashlib.sha1(text.encode()).hexdigest()[:10]


def montage_state(fp):
    """({contact: mA} as set, waveform factor, phase name) of an SCS_Montage."""
    import scs_montage_feature as F
    currents = {i: float(getattr(fp, F.contact_prop_name(i))) for i in F.contact_indices(fp)}
    factor, phase = 1.0, 'Static'
    if getattr(fp, 'WaveformMode', 'Static') != 'Static':
        import scs_waveform as W
        factor, phase = W.phase(fp.WaveformTimeMs, fp.FrequencyHz, fp.PhaseWidthUs, fp.InterphaseGapUs)
    return currents, float(factor), phase


# -- files -------------------------------------------------------------------
def solution_of(sol_npz):
    """(run directory, background) of a solution path."""
    return os.path.dirname(sol_npz), os.path.basename(sol_npz) == 'solution_bg.npz'


def section_path(run_dir, key, montage, background):
    return os.path.join(run_dir, 'sections', FS.section_name(key, montage, background))


def request_path(run_dir):
    return os.path.join(run_dir, 'sections', 'request.json')


def write_request(run_dir, planes, weights, montage, delta=DELTA_MM):
    import artifacts
    path = request_path(run_dir)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    artifacts.atomic_json(path, dict(planes=list(planes), weights={str(k): w for k, w in weights.items()},
                                     montage=montage, delta_mm=delta, max_pixels=MAX_PIXELS,
                                     min_step_mm=MIN_STEP_MM))
    return path


_SHA = {}


def available(sol_npz, key, montage):
    """The image file for this plane and montage, if it was made from this
    very solution."""
    run_dir, bg = solution_of(sol_npz)
    path = section_path(run_dir, key, montage, bg)
    try:
        stamp = (path, os.path.getmtime(path), os.path.getmtime(sol_npz + '.manifest.json'))
    except OSError:
        return None
    if stamp not in _SHA:
        try:
            with np.load(path) as z:
                _SHA[stamp] = str(z['solution_sha256']) == FS.solution_sha(sol_npz)
        except (OSError, KeyError, ValueError):
            _SHA[stamp] = False
    return path if _SHA[stamp] else None


class Section:
    """One plane's images: values per A of the unit montage, rows along v."""

    def __init__(self, path):
        self.path = path
        with np.load(path, allow_pickle=False) as z:
            self.raw = {q: z[q] for q in FS.QUANTITIES}
            self.label = z['label']
            self.u, self.v = z['u'].astype(np.float64), z['v'].astype(np.float64)
            self.step = float(z['step_mm'])
            self.scales = json.loads(str(z['scales']))
            self.order = [str(o) for o in z['order']]
            self.plane = json.loads(str(z['plane']))
            self.delta = float(z['delta_mm'])
        self.point = np.asarray(self.plane['point'], float)
        self.axis_u = np.asarray(self.plane['u'], float)
        self.axis_v = np.asarray(self.plane['v'], float)
        cord = [self.order.index(t) for t in CORD if t in self.order]
        self.cord = np.isin(self.label, cord)
        self._cache = {}

    def values(self, q):
        """The image of quantity q per A of the unit montage, SI units, NaN off the mesh."""
        if q not in self._cache:
            self._cache[q] = self.raw[q].astype(np.float32) * np.float32(self.scales[q])
        return self._cache[q]

    def display(self, q, amplitude_mA):
        """q as shown for a montage whose largest current is amplitude_mA
        (signed, the waveform phase included), in QUANTITY[q]'s unit."""
        _k, _t, _unit, factor, signed = QUANTITY[q]
        a = amplitude_mA * 1e-3
        return self.values(q) * np.float32((a if signed else abs(a)) * factor)

    def auto_limit(self, q, amplitude_mA):
        """The colour limit: the 99th percentile of |value| on the cord, or
        over every pixel if the plane misses the cord."""
        x = self.display(q, amplitude_mA)
        pick = self.cord & np.isfinite(x)
        if pick.sum() < 50:
            pick = np.isfinite(x)
        if not pick.any():
            return 1.0
        lim = float(np.percentile(np.abs(x[pick]), 99.0))
        return lim if lim > 0 else 1.0

    def texcoords(self, points):
        """Texture coordinates (k, 2) of model points on the plane: pixel
        centres at u[i], v[j] sit at the texel centres."""
        P = np.asarray(points, float) - self.point
        su = (P @ self.axis_u - self.u[0]) / self.step + 0.5
        sv = (P @ self.axis_v - self.v[0]) / self.step + 0.5
        return np.column_stack([su / len(self.u), sv / len(self.v)])


# -- colours -----------------------------------------------------------------
# FreeCAD's default colour gradient (App::ColorGradient "Red-Yellow-Green-
# Cyan-Blue"), from the minimum up
GRADIENT = ((0.0, 0.0, 1.0), (0.0, 1.0, 1.0), (0.0, 1.0, 0.0), (1.0, 1.0, 0.0), (1.0, 0.0, 0.0))
_LUT = []


def lut():
    """(256, 4) uint8: FreeCAD's gradient, linear between its five colours."""
    if not _LUT:
        g = np.asarray(GRADIENT)
        t = np.linspace(0.0, len(g) - 1, 256)
        i = np.minimum(t.astype(int), len(g) - 2)
        f = (t - i)[:, None]
        rgb = (1 - f) * g[i] + f * g[i + 1]
        _LUT.append(np.column_stack([np.rint(rgb * 255), np.full(256, 255)]).astype(np.uint8))
    return _LUT[0]


def normalise(x, q, limit):
    """Values in [0, 1] for the colour bar, NaN kept: -limit..limit for the
    signed quantities (0 in the middle, green), 0..limit for |E|."""
    if QUANTITY[q][4]:
        return 0.5 + 0.5 * np.clip(x / limit, -1.0, 1.0)
    return np.clip(x / limit, 0.0, 1.0)


def rgba(section, q, amplitude_mA, limit):
    """(nv, nu, 4) uint8 image of q, rows along v; NO_DATA off the mesh."""
    t = normalise(section.display(q, amplitude_mA), q, limit)
    bad = ~np.isfinite(t)
    idx = np.rint(np.where(bad, 0.0, t) * 255).astype(np.int64)
    img = lut()[idx]
    img[bad] = NO_DATA
    return np.ascontiguousarray(img)


def colourbar_ticks(q, limit):
    """[(position 0..1, text)] for a colour bar of q with this limit."""
    unit = QUANTITY[q][2]
    fmt = lambda x: ('%.3g' % x)
    if QUANTITY[q][4]:
        return [(0.0, '\u2212' + fmt(limit)), (0.25, '\u2212' + fmt(limit / 2)), (0.5, '0'),
                (0.75, fmt(limit / 2)), (1.0, '%s %s' % (fmt(limit), unit))]
    return [(0.0, '0'), (0.5, fmt(limit / 2)), (1.0, '%s %s' % (fmt(limit), unit))]
