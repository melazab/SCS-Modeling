"""The solved field on a plane, as smooth images for the Cross-section viewer.

The viewer cuts the anatomy STLs itself and fills each body's exact cut face
(SCS_CrossSectionViewer.FCMacro). For "Field on cut" it paints those same faces
with an image of the field instead of the tissue colour, so the picture is the
model's geometry, coloured by the field. This script makes the image, where
the solution is (a cluster solve keeps its ~9 GB solution there): a regular
raster over the plane, wide enough for every body the viewer showed.

Per pixel, for one montage (field_views.py has the method and its tests):

    V      the P1 potential, read exactly at the pixel                V
    E      |grad V|, gradient recovery (Zienkiewicz-Zhu)               V/m
    d2x    (V(p + D x) - 2 V(p) + V(p - D x)) / D^2, along model x    V/m^2
    d2y    ... along y                                                V/m^2
    d2z    ... along z                                                V/m^2
    d2s    ... along the local cord tangent (the activating function
           of a fiber running with the cord, Dura et al.'s
           Delta^2 V / Delta Z^2)                                     V/m^2
    label  the tissue the pixel was solved as (the solution's label: -1 is the
           surrounding volume; NaN values mark pixels off the mesh)

D = delta_mm (default 1.35 mm, the MRG internode of a 12.8 um fiber). Values
are per A of a unit montage: the request's weights scaled so the largest is
+1. The viewer scales by the montage's amplitude and waveform phase, so a new
amplitude or phase needs no new image; a new montage pattern does.

The request (sections/request.json, written by scs_sections.write_request):

    {"weights": {"3": 1.0, "5": -1.0}, "montage": "<scs_sections.montage_key>",
     "delta_mm": 1.35, "max_pixels": 3000000, "min_step_mm": 0.05,
     "planes": [{"key", "kind", "point", "normal", "u", "v",
                 "extent": [u_min, u_max, v_min, v_max]}, ...]}

point/normal/u/v in model mm; u, v the image's axes; extent in mm along them
from point. Each plane is written to sections/<key>__<montage>[_bg].npz (one
already there for this solution is kept): float16 images (value / scale, with
the scales in `scales`), rows along v, columns along u.

usage: field_section.py <run_dir> [--background] --request <request.json>

Not part of any signature.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import field_views as FV

PREFIX = 'SECTION_JSON '
CHUNK = 20_000_000
PIXEL_CHUNK = 400_000
NEAR_MM = 1.5             # tetrahedra this far beyond a sampled point are kept (recovery needs a ring)
MAX_SIDE = 4096           # pixels along one side: a texture any GPU takes
QUANTITIES = ('V', 'E', 'd2x', 'd2y', 'd2z', 'd2s')
UNITS = dict(V='V', E='V/m', d2x='V/m^2', d2y='V/m^2', d2z='V/m^2', d2s='V/m^2')


def section_name(key, montage, background):
    return '%s__%s%s.npz' % (key, montage, '_bg' if background else '')


def solution_sha(sol_npz):
    """The solution's sha256 from its manifest (hashing ~9 GB again takes minutes)."""
    with open(sol_npz + '.manifest.json') as f:
        return json.load(f)['sha256']


def grid(spec, max_pixels, min_step):
    """(points (nv, nu, 3), u coordinates, v coordinates, step): pixel centres
    over the plane's extent, as fine as min_step allows within max_pixels."""
    u0, u1, v0, v1 = map(float, spec['extent'])
    w, h = max(u1 - u0, min_step), max(v1 - v0, min_step)
    step = max(min_step, np.sqrt(w * h / max_pixels), w / (MAX_SIDE - 1), h / (MAX_SIDE - 1))
    u = u0 + step * np.arange(int(np.floor(w / step)) + 1)
    v = v0 + step * np.arange(int(np.floor(h / step)) + 1)
    P, U, V = (np.asarray(spec[k], float) for k in ('point', 'u', 'v'))
    pts = P + u[None, :, None] * U + v[:, None, None] * V
    return pts, u, v, float(step)


def near_plane(nodes, spec, reach):
    """Nodes within `reach` mm of the plane and of its extent."""
    P, N, U, V = (np.asarray(spec[k], float) for k in ('point', 'normal', 'u', 'v'))
    u0, u1, v0, v1 = map(float, spec['extent'])
    out = np.zeros(len(nodes), bool)
    for a in range(0, len(nodes), CHUNK):
        r = nodes[a:a + CHUNK] - P
        out[a:a + CHUNK] = ((np.abs(r @ N) <= reach) & (r @ U >= u0 - reach) & (r @ U <= u1 + reach)
                            & (r @ V >= v0 - reach) & (r @ V <= v1 + reach))
    return out


def images(nodes, tets, labels, V, spec, delta, max_pixels, min_step, frame=None, log=print):
    """{quantity: (nv, nu) float32} and the label image for one plane, from
    the nodal potential V (per A) on the whole mesh."""
    from field import TetField
    t0 = time.time()
    reach = delta + NEAR_MM
    near = near_plane(nodes, spec, reach)
    keep = np.concatenate([np.flatnonzero(near[tets[i:i + CHUNK]].any(axis=1)) + i
                           for i in range(0, len(tets), CHUNK)])
    sub = tets[keep]
    used, local = np.unique(sub, return_inverse=True)
    local = local.reshape(sub.shape).astype(np.int64)
    del sub
    xyz = np.ascontiguousarray(nodes[used], dtype=np.float64)
    Vl = np.asarray(V[used], np.float64)
    tissue = labels[keep]
    G = FV.recover(xyz, local, Vl)
    E = np.linalg.norm(G, axis=1) * 1e3
    E[~np.isfinite(E)] = np.nan
    tf = TetField(xyz, local, np.vstack([Vl, E]))
    # A point inside a tetrahedron is within that tetrahedron's reach of its
    # centroid, so a point farther than the largest reach from every centroid
    # is outside the mesh: skip it rather than let locate() try 96 candidates.
    reach_max = max(float(np.linalg.norm(xyz[local[i:i + CHUNK // 10]] - tf.cen[i:i + CHUNK // 10, None], axis=2).max())
                    for i in range(0, len(local), CHUNK // 10)) * (1 + 1e-9)

    def evaluate(p):
        """(V, E, tissue) at points p, NaN / -1 outside the mesh."""
        out = np.full((2, len(p)), np.nan)
        lab_p = np.full(len(p), -1, np.int16)
        cand = np.flatnonzero(tf.tree.query(p, k=1, workers=-1)[0] <= reach_max)
        if len(cand):
            ti, w = tf.locate(p[cand])
            ok = ti >= 0
            out[:, cand[ok]] = np.einsum('fnk,nk->fn', tf.values[:, tf.tets[ti[ok]]], w[ok])
            lab_p[cand[ok]] = tissue[ti[ok]]
        return out, lab_p
    log('  %d tetrahedra near the plane, recovered (%.0f s)' % (len(local), time.time() - t0))
    pts, u, v, step = grid(spec, max_pixels, min_step)
    flat = pts.reshape(-1, 3)
    out = {k: np.full(len(flat), np.nan, np.float32) for k in QUANTITIES}
    lab = np.full(len(flat), -1, np.int16)
    for a in range(0, len(flat), PIXEL_CHUNK):
        p = flat[a:a + PIXEL_CHUNK]
        vals, lab[a:a + len(p)] = evaluate(p)
        out['V'][a:a + len(p)] = vals[0]
        out['E'][a:a + len(p)] = vals[1]
        centre = vals[0]
        on = np.isfinite(centre)
        if not on.any():
            continue
        axes = dict(FV.AXES)
        if frame is not None:
            axes['d2s'] = frame.at(frame.project(p[on])[0])[3]
        for name, axis in axes.items():
            d = np.broadcast_to(np.asarray(axis, float), (on.sum(), 3)) * delta
            fwd, back = evaluate(p[on] + d)[0][0], evaluate(p[on] - d)[0][0]
            out[name][a:a + len(p)][on] = (fwd - 2 * centre[on] + back) / (delta * 1e-3) ** 2
    shape = pts.shape[:2]
    log('  %dx%d pixels at %.3f mm, %.0f%% on the mesh (%.0f s)'
        % (shape[1], shape[0], step, 100 * np.isfinite(out['V']).mean(), time.time() - t0))
    return {k: x.reshape(shape) for k, x in out.items()}, lab.reshape(shape), u, v, step


def pack(values):
    """float16 images (value / scale) and the scales: the scale is the 99.9th
    percentile of |value|, so the range that matters keeps its precision."""
    packed, scales = {}, {}
    for k, x in values.items():
        a = np.abs(x[np.isfinite(x)])
        s = float(np.percentile(a, 99.9)) if a.size else 1.0
        s = s if s > 0 else (float(a.max()) if a.size and a.max() > 0 else 1.0)
        packed[k] = np.clip(x / s, -60000, 60000).astype(np.float16)
        scales[k] = s
    return packed, scales


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('run_dir')
    ap.add_argument('--background', action='store_true')
    ap.add_argument('--request', required=True)
    a = ap.parse_args(argv)
    t0 = time.time()
    with open(a.request) as f:
        req = json.load(f)
    weights = {int(k): float(w) for k, w in req['weights'].items()}
    montage = str(req['montage'])
    delta = float(req.get('delta_mm', 1.35))
    max_pixels = float(req.get('max_pixels', 3e6))
    min_step = float(req.get('min_step_mm', 0.05))
    run = os.path.abspath(a.run_dir)
    sol = os.path.join(run, 'solution_bg.npz' if a.background else 'solution.npz')
    sha = solution_sha(sol)
    out_dir = os.path.join(run, 'sections')
    os.makedirs(out_dir, exist_ok=True)
    todo = []
    for spec in req['planes']:
        path = os.path.join(out_dir, section_name(spec['key'], montage, a.background))
        try:
            with np.load(path) as z:
                if str(z['solution_sha256']) == sha:
                    print('%s: already made for this solution and montage' % spec['key'], flush=True)
                    continue
        except (OSError, KeyError, ValueError):
            pass
        todo.append((spec, path))
    print('PROGRESS 2', flush=True)
    report = dict(files=[os.path.join(out_dir, section_name(s['key'], montage, a.background)) for s in req['planes']],
                  planes=[s['key'] for s in req['planes']], pixels={})
    if todo:
        import artifacts
        from cord_frame import Frame
        d = np.load(sol, allow_pickle=False)
        nodes, tets = d['nodes'], d['tets']
        coef = FV.montage_coefficients(d['contact_ids'], weights, d['basis'] if 'basis' in d.files else None)
        V = coef @ d['phi']
        labels = d['label'].astype(np.int16)
        if 'sigma' in d.files:
            # A solve without the background never gave its tetrahedra a potential.
            sigma = d['sigma']
            ok = np.isfinite(sigma) & (sigma > 0)
            if not ok.all():
                tets, labels = tets[ok], labels[ok]
        order = np.array([str(o) for o in d['order']])
        frame = Frame()
        print('loaded %s: %d nodes, %d tetrahedra; montage %s -> coefficients %s (%.0f s)'
              % (os.path.basename(sol), len(nodes), len(tets), weights, np.round(coef, 6).tolist(),
                 time.time() - t0), flush=True)
        print('PROGRESS 20', flush=True)
        for i, (spec, path) in enumerate(todo):
            print('%s:' % spec['key'], flush=True)
            vals, lab, u, v, step = images(nodes, tets, labels, V, spec, delta, max_pixels, min_step, frame,
                                           log=lambda m: print(m, flush=True))
            packed, scales = pack(vals)
            artifacts.atomic_npz(path, **packed, label=lab, u=u.astype(np.float32), v=v.astype(np.float32),
                                 step_mm=step, scales=json.dumps(scales), units=json.dumps(UNITS),
                                 order=order, plane=json.dumps(spec), weights=json.dumps(req['weights']),
                                 montage=montage, delta_mm=delta, solution_sha256=sha,
                                 background=bool(a.background))
            report['pixels'][spec['key']] = int(lab.size)
            print('  -> %s, %.1f MB (%.0f s)' % (os.path.basename(path), os.path.getsize(path) / 1e6,
                                                 time.time() - t0), flush=True)
            print('PROGRESS %d' % (20 + 78 * (i + 1) // len(todo)), flush=True)
    report['seconds'] = round(time.time() - t0, 1)
    print('PROGRESS 100', flush=True)
    print(PREFIX + json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
