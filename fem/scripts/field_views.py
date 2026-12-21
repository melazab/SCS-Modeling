"""Smooth field quantities on clean views of a solved field.

The data behind figures and the Cross-section viewer. A P1 potential is
continuous, but its gradient is one constant per tetrahedron and it has no
second derivative, so cutting E or d2V/dz2 straight out of it gives a faceted
or noisy picture.

E: gradient recovery (Zienkiewicz & Zhu 1992), the volume-weighted mean of the
element gradients around each node, a continuous gradient (exact for
quadratics on a regular mesh, tests/test_field_views.py).

d2V/ds2: NOT a second recovery. Recovered gradients carry O(h) noise on an
irregular (Gmsh) mesh, and differentiating that again over O(h) gives an error
that does not shrink with refinement (measured: ~10 % of the signal on a
jittered mesh, flat under refinement). Instead the second difference of the
FEM potential along the cord, (V(s+D) - 2V(s) + V(s-D)) / D^2, each value
read exactly from the P1 solution: with D the internode length of a
myelinated fiber it is the activating function that fiber sees at its nodes
(Rattay), Dura et al.'s Delta^2 V / Delta Z^2. Its discretization noise is
O(h^2 / D^2): small where the mesh is fine.

For one montage (contact currents, applied to a per-contact or a case
solution), per A of montage current:

    V      potential                                         V
    E      |grad V|, recovered                               V/m
    Es     -dV/ds, the field along the cord                  V/m
    d2s    second difference of V along the cord over D       V/m^2
    d2x    ... along the model's x (patient left)             V/m^2
    d2y    ... along y (posterior)                            V/m^2
    d2z    ... along z (rostral)                              V/m^2
           (D = --delta, default 1.35 mm: the MRG internode of a 12.8 um
           fiber, Dura et al.'s dorsal-column fiber)

Sampled on rectangular grids in the cord frame (cord_frame.py), one npz per
view in --out:

    axial      (u, v) in the plane perpendicular to the cord at the cathode
               (where the activating function peaks; --axial-at bipole for the
               midpoint between the active contacts)
    sagittal   (s, v) in the plane x = x0 + offset (default: through the active lead)
    coronal    (u, w) in the plane perpendicular to v at s0, depth mm inside the
               cord surface facing the lead on the midline: the anteroposterior cut
    surface    (u, s) on the sheet depth mm inside the cord's outline on the
               lead's side, following the cord along its length: the view of
               Dura et al.'s Figure 8

usage: field_views.py <run_dir> [--background] --weights 3:1,5:-1 --out DIR
                      [--views axial sagittal coronal surface] [--offset U] [--delta 1.35]
                      [--depth 0.3] [--half-length 25] [--half-width 12] [--step 0.05]

Runs where the solution is (a cluster solve keeps its solution there).
Not part of any signature.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cord_frame import Frame, cord_surface

CHUNK = 2_000_000
MARGIN_MM = 3.0          # recovery domain beyond the sampled points: >= 6 element layers here
NEAR_MM = 1.0            # tetrahedra this close to a view are searched for its points
VIEWS = ('axial', 'sagittal', 'coronal', 'surface')
UNITS = dict(V='V', E='V/m', Es='V/m', d2s='V/m^2', d2x='V/m^2', d2y='V/m^2', d2z='V/m^2')
AXES = dict(d2x=(1.0, 0.0, 0.0), d2y=(0.0, 1.0, 0.0), d2z=(0.0, 0.0, 1.0))


def parse_weights(text):
    out = {}
    for item in text.split(','):
        k, w = item.split(':')
        out[int(k)] = float(w)
    return out


def montage_coefficients(contact_ids, weights, basis=None):
    """Row coefficients a with field = a @ phi: the currents themselves for a
    per-contact solution; for a case solution (basis: cases x contacts) the
    combination of cases that is the montage. Refuses unbalanced montages,
    unknown contacts and montages that are not a combination of the cases."""
    ids = [int(i) for i in contact_ids]
    if set(weights) - set(ids):
        raise ValueError('montage contacts %s are not in this solution (%s)'
                         % (sorted(set(weights) - set(ids)), ids))
    current = np.array([weights.get(i, 0.0) for i in ids], float)
    if not current.any() or not np.isfinite(current).all():
        raise ValueError('the montage needs finite, nonzero currents')
    if abs(current.sum()) > 1e-10 * max(1.0, np.abs(current).sum()):
        raise ValueError('this workflow requires a balanced montage (currents sum to zero)')
    if basis is None:
        return current
    basis = np.asarray(basis, float)
    a = np.linalg.lstsq(basis.T, current, rcond=None)[0]
    if np.abs(basis.T @ a - current).max() > 1e-9 * max(1.0, np.abs(current).max()):
        raise ValueError('this montage is not a combination of the solved cases')
    return a


def element_gradients(nodes, tets):
    """(g, vol): shape-function gradients (n, 4, 3) in 1/mm and volumes in mm^3."""
    p = nodes[tets]
    e1, e2, e3 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    g = np.empty((len(tets), 4, 3))
    g[:, 1], g[:, 2], g[:, 3] = np.cross(e2, e3), np.cross(e3, e1), np.cross(e1, e2)
    det = np.einsum('ij,ij->i', e1, g[:, 1])
    if not np.isfinite(det).all() or np.any(det == 0):
        raise ValueError('nonfinite or degenerate tetrahedron')
    g[:, 1:] /= det[:, None, None]
    g[:, 0] = -g[:, 1:].sum(axis=1)
    return g, np.abs(det) / 6


def recover(nodes, tets, values, chunk=CHUNK):
    """Volume-weighted mean of the element gradients of the P1 field `values`
    at each node: (n, 3), per mm. Nodes no tetrahedron touches get NaN."""
    n = len(nodes)
    acc, wsum = np.zeros((n, 3)), np.zeros(n)
    for a in range(0, len(tets), chunk):
        t = tets[a:a + chunk]
        g, vol = element_gradients(nodes, t)
        grad = np.einsum('ekc,ek->ec', g, values[t])
        flat = t.ravel()
        for c in range(3):
            acc[:, c] += np.bincount(flat, weights=np.repeat(vol * grad[:, c], 4), minlength=n)
        wsum += np.bincount(flat, weights=np.repeat(vol, 4), minlength=n)
    with np.errstate(invalid='ignore', divide='ignore'):
        return acc / wsum[:, None]


def smooth_quantities(nodes, tets, V, tangent, chunk=CHUNK):
    """{name: nodal values} for V, E, Es (V, V/m, V/m) from the nodal
    potential V (V) on a P1 mesh in mm, with the unit cord tangent at each
    node. (d2s is sampled, not nodal: second_difference.)"""
    G = recover(nodes, tets, V, chunk)                       # V/mm
    gs = np.einsum('ij,ij->i', G, tangent)                   # dV/ds, V/mm
    return dict(V=V, E=np.linalg.norm(G, axis=1) * 1e3, Es=-gs * 1e3)


def second_difference(tf, pts, tangents, delta):
    """(V(p + D t) - 2 V(p) + V(p - D t)) / D^2 in V/m^2, with V read from the
    P1 field `tf` (its first row) and D = delta mm; NaN where any of the three
    points is outside it."""
    v = [tf(pts + k * delta * tangents)[0] for k in (-1, 0, 1)]
    return (v[0] - 2 * v[1] + v[2]) / (delta * 1e-3) ** 2


def view_grid(kind, frame, s0, a, u_lead, side, s_axial=None):
    """(points (..., 3), axes dict, spec dict) for one view."""
    st = a.step
    span = lambda h: np.round(np.arange(-h, h + st / 2, st), 6)
    P0, U0, V0, T0 = (x[0] for x in frame.at(s0))
    if kind == 'axial':
        sa = s0 if s_axial is None else s_axial
        u, v = span(a.half_width), span(a.half_width)
        uu, vv = np.meshgrid(u, v, indexing='ij')
        return frame.point(np.full(uu.shape, sa), uu, vv), dict(u=u, v=v), dict(s0=sa, s_bipole=s0)
    if kind == 'sagittal':
        offset = u_lead if a.offset is None else a.offset
        s, v = span(a.half_length), span(a.half_width)
        ss, vv = np.meshgrid(s0 + s, v, indexing='ij')
        return frame.point(ss, np.full(ss.shape, offset), vv), dict(s=s, v=v), dict(s0=s0, offset=offset)
    su, edge = cord_surface(side)
    inward = -1.0 if side == 'dorsal' else 1.0
    if kind == 'coronal':
        vc = float(np.interp(0.0, su, edge)) + inward * a.depth
        u, w = span(a.half_width / 2), span(a.half_length)
        uu, ww = np.meshgrid(u, w, indexing='ij')
        pts = P0 + vc * V0 + uu[..., None] * U0 + ww[..., None] * T0
        return pts, dict(u=u, w=w), dict(s0=s0, v_plane=vc, depth=a.depth, side=side,
                                         normal=V0.tolist(), point=(P0 + vc * V0).tolist())
    if kind == 'surface':
        u = np.round(np.arange(su[0] + 0.25, su[-1] - 0.25 + st / 2, st), 6)
        vs = np.interp(u, su, edge) + inward * a.depth
        s = span(a.half_length)
        uu, ss = np.meshgrid(u, s0 + s, indexing='ij')
        vv = np.broadcast_to(vs[:, None], uu.shape)
        return frame.point(ss, uu, vv), dict(u=u, s=s, v_of_u=vs), dict(s0=s0, depth=a.depth, side=side)
    raise ValueError('unknown view %s' % kind)


def near_view(kind, spec, local_suv, local_xyz, half, reach):
    """Mask of local nodes within `reach` mm of the view (and its extent)."""
    s, u, v = local_suv
    inside = (np.abs(s - spec['s0']) <= half['s'] + reach) & (np.abs(u) <= half['u'] + reach)
    if kind == 'axial':
        return inside & (np.abs(s - spec['s0']) <= reach)
    if kind == 'sagittal':
        return inside & (np.abs(u - spec['offset']) <= reach)
    if kind == 'coronal':
        d = (local_xyz - np.asarray(spec['point'])) @ np.asarray(spec['normal'])
        return inside & (np.abs(d) <= reach)
    su, edge = cord_surface(spec['side'])
    vs = np.interp(u, su, edge) + (-1.0 if spec['side'] == 'dorsal' else 1.0) * spec['depth']
    return inside & (np.abs(v - vs) <= reach)


def sample(nodes, tets, labels, fields, pts, tangents, delta):
    """Interpolate the nodal fields at pts (P1, exact at the points) and add
    d2s, the second difference of V along `tangents` over `delta` mm; NaN and
    label -1 outside the given tetrahedra. fields must start with V."""
    from field import TetField
    flat, tan = pts.reshape(-1, 3), tangents.reshape(-1, 3)
    names = list(fields)
    assert names[0] == 'V'
    tf = TetField(nodes, tets, np.vstack([fields[k] for k in names]))
    ti, w = tf.locate(flat)
    ok = ti >= 0
    out = {k: np.full(len(flat), np.nan, np.float32) for k in names}
    vals = np.einsum('fnk,nk->fn', tf.values[:, tf.tets[ti[ok]]], w[ok])
    for i, k in enumerate(names):
        out[k][ok] = vals[i]
    out['d2s'] = second_difference(tf, flat, tan, delta).astype(np.float32)
    for name, axis in AXES.items():
        out[name] = second_difference(tf, flat, np.broadcast_to(np.asarray(axis), flat.shape), delta).astype(np.float32)
    lab = np.full(len(flat), -1, np.int16)
    lab[ok] = labels[ti[ok]]
    shape = pts.shape[:-1]
    return {k: v.reshape(shape) for k, v in out.items()}, lab.reshape(shape)


def contacts_in_frame(run_dir, frame, weights):
    """Each contact: solver id, lead, local number, montage current, and its
    centre and extent along the cord in the frame (for drawing)."""
    from stlio import read_stl
    lead = os.path.join(run_dir, 'lead')
    with open(os.path.join(lead, 'contact_map.json')) as f:
        cmap = json.load(f)
    out = []
    for sid, (n, k) in sorted(cmap.items(), key=lambda kv: int(kv[0])):
        v, _ = read_stl(os.path.join(lead, 'SCS Lead Electrode %d.stl' % int(sid)))
        s, u, vv = frame.project(v)
        c = frame.project(((v.min(0) + v.max(0)) / 2)[None])
        out.append(dict(id=int(sid), lead=int(n), contact=int(k), current=weights.get(int(sid), 0.0),
                        s=float(c[0][0]), u=float(c[1][0]), v=float(c[2][0]),
                        s_lo=float(s.min()), s_hi=float(s.max()), u_lo=float(u.min()), u_hi=float(u.max()),
                        v_lo=float(vv.min()), v_hi=float(vv.max())))
    return out


def leads_in_frame(run_dir, frame):
    """Each lead's extent along the cord (its insulator, tails included), its
    axis position (u, v) and radius, for drawing."""
    from stlio import read_stl
    lead = os.path.join(run_dir, 'lead')
    out = []
    n = 1
    while os.path.isfile(os.path.join(lead, 'insulator_lead_%d.stl' % n)):
        v, _ = read_stl(os.path.join(lead, 'insulator_lead_%d.stl' % n))
        s, u, vv = frame.project(v)
        out.append(dict(lead=n, s_lo=float(s.min()), s_hi=float(s.max()), u=float((u.min() + u.max()) / 2),
                        v=float((vv.min() + vv.max()) / 2), radius=float((u.max() - u.min()) / 2)))
        n += 1
    return out


def main(argv=None):
    a = parser().parse_args(argv)
    import artifacts
    import case_basis
    t0 = time.time()
    run = os.path.abspath(a.run_dir)
    sol = os.path.join(run, 'solution_bg.npz' if a.background else 'solution.npz')
    signature = case_basis.expected_signature(run, a.background)
    if not artifacts.valid(sol, signature):
        raise SystemExit('%s: provenance is stale or incomplete' % sol)
    weights = parse_weights(a.weights)
    frame = Frame()
    contacts = contacts_in_frame(run, frame, weights)
    leads = leads_in_frame(run, frame)
    active = [c for c in contacts if c['current']]
    s0 = float(np.mean([c['s'] for c in active]))
    u_lead = float(np.mean([c['u'] for c in active]))
    side = 'dorsal' if np.mean([c['v'] for c in active]) > 0 else 'ventral'
    cathodes = [c for c in active if c['current'] < 0]
    s_axial = s0 if a.axial_at == 'bipole' or not cathodes else float(np.mean([c['s'] for c in cathodes]))
    views = list(a.views)

    d = np.load(sol, allow_pickle=False)
    nodes = d['nodes']
    coef = montage_coefficients(d['contact_ids'], weights, d['basis'] if 'basis' in d.files else None)
    phi = d['phi']
    V = coef @ phi
    del phi
    print('montage %s: coefficients %s on %d rows (%.0f s)' % (weights, np.round(coef, 6).tolist(), len(coef),
                                                             time.time() - t0), flush=True)
    print('PROGRESS 10', flush=True)

    grids = {k: view_grid(k, frame, s0, a, u_lead, side, s_axial) for k in views}
    allpts = np.concatenate([g[0].reshape(-1, 3) for g in grids.values()])
    lo, hi = allpts.min(0) - MARGIN_MM - a.delta, allpts.max(0) + MARGIN_MM + a.delta
    near = np.all((nodes >= lo) & (nodes <= hi), axis=1)
    tets = d['tets']
    keep = np.concatenate([np.flatnonzero(near[tets[i:i + CHUNK]].any(axis=1)) + i
                           for i in range(0, len(tets), CHUNK)])
    sub = tets[keep]
    labels = d['label'][keep].astype(np.int16)
    order = [str(o) for o in d['order']]
    del tets
    used, local = np.unique(sub, return_inverse=True)
    local = local.reshape(sub.shape).astype(np.int64)
    del sub
    xyz = np.ascontiguousarray(nodes[used], dtype=np.float64)
    Vl = V[used]
    del V
    print('recovery domain: %d tetrahedra, %d nodes (%.0f s)' % (len(local), len(used), time.time() - t0), flush=True)
    print('PROGRESS 30', flush=True)

    suv = frame.project(xyz)
    tangent = frame.at(suv[0])[3]
    fields = smooth_quantities(xyz, local, Vl, tangent)
    print('recovered E (%.0f s)' % (time.time() - t0), flush=True)
    print('PROGRESS 70', flush=True)

    os.makedirs(a.out, exist_ok=True)
    sha = None
    try:
        with open(sol + '.manifest.json') as f:
            sha = json.load(f).get('sha256')
    except (OSError, ValueError):
        pass
    half = dict(s=a.half_length, u=a.half_width)
    written = []
    for i, kind in enumerate(views):
        pts, axes, spec = grids[kind]
        mask = near_view(kind, spec, suv, xyz, half, NEAR_MM + a.delta)
        tet_ok = mask[local].any(axis=1)
        tangents = frame.at(frame.project(pts.reshape(-1, 3))[0])[3].reshape(pts.shape)
        values, lab = sample(xyz, local[tet_ok], labels[tet_ok], fields, pts, tangents, a.delta)
        meta = dict(view=kind, run_dir=run, solution=sol, solution_sha256=sha, signature=signature,
                    background=bool(a.background), weights={str(k): w for k, w in weights.items()},
                    coefficients=coef.tolist(), spec=spec, step_mm=a.step, delta_mm=a.delta, units=UNITS,
                    per='A of montage current',
                    method='P1 potential; E, Es by volume-weighted gradient recovery (Zienkiewicz-Zhu); d2s the '
                           'second difference of the P1 potential along the local cord tangent over delta_mm',
                    contacts=contacts, leads=leads)
        path = os.path.join(a.out, '%s.npz' % kind)
        np.savez_compressed(path, **{k: v.astype(np.float32) for k, v in values.items()}, label=lab,
                            order=np.array(order), meta=json.dumps(meta),
                            **{'axis_' + k: np.asarray(v) for k, v in axes.items()})
        written.append(path)
        outside = np.isnan(values['V']).mean()
        print('%s: %s grid, %.1f%% outside the mesh -> %s (%.0f s)' % (kind, 'x'.join(map(str, pts.shape[:-1])),
                                                                       100 * outside, path, time.time() - t0), flush=True)
        print('PROGRESS %d' % (70 + 28 * (i + 1) // len(views)), flush=True)
    print('VIEWS_JSON ' + json.dumps(dict(files=written, seconds=round(time.time() - t0, 1))), flush=True)


def parser():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('run_dir')
    ap.add_argument('--background', action='store_true')
    ap.add_argument('--weights', required=True, help='solver contact id:amps, e.g. 3:1,5:-1')
    ap.add_argument('--out', required=True)
    ap.add_argument('--views', nargs='+', default=list(VIEWS), choices=VIEWS)
    ap.add_argument('--offset', type=float, default=None, help='sagittal plane, mm from x0 (+ left); default the lead')
    ap.add_argument('--axial-at', choices=['cathode', 'bipole'], default='cathode')
    ap.add_argument('--depth', type=float, default=0.3, help='coronal/surface: mm inside the cord surface')
    ap.add_argument('--delta', type=float, default=1.35,
                    help='d2s step along the cord, mm (default: MRG internode of a 12.8 um fiber)')
    ap.add_argument('--half-length', type=float, default=25.0, help='mm either side of the bipole along the cord')
    ap.add_argument('--half-width', type=float, default=12.0, help='mm either side of the centreline')
    ap.add_argument('--step', type=float, default=0.05, help='grid spacing, mm')
    return ap


if __name__ == '__main__':
    main()
