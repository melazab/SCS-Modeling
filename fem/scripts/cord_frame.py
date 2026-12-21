"""The cord's own frame: where things are relative to the spinal cord.

Every view of the field (field_views.py), the figures built on them and the
Cross-section viewer place things in this frame:

    s   arc length along the cord centreline (config.FIBRE_CENTRELINE), mm,
        increasing rostrally
    u   +x, the patient's left (the centreline lies in the plane x = x0, so
        u is perpendicular to the cord everywhere)
    v   t x u, posterior; with u it spans the plane perpendicular to the cord

(u, v) are offsets from the centreline point at s. The PAM50 tract maps
(fem/out/atlas/tracts_<level>/tracts.json) are drawn in the same (u, v), so the
cord's outline at a level comes from them.

Not part of any signature: nothing here changes a mesh or a field.
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ATLAS = os.path.join(ROOT, 'fem', 'out', 'atlas')


class Frame:
    """The centreline frame. Build it from the model's centreline (default) or
    from arrays (tests)."""

    def __init__(self, s=None, points=None, tangents=None, path=None):
        if s is None:
            if path is None:
                import config as C
                path = C.FIBRE_CENTRELINE
            with open(path) as f:
                cl = json.load(f)
            s, points, tangents = cl['s_mm'], cl['points_mm'], cl['tangents']
        self.s = np.asarray(s, float)
        self.P = np.asarray(points, float)
        T = np.asarray(tangents, float)
        self.T = T / np.linalg.norm(T, axis=1, keepdims=True)
        self._tree = None

    def at(self, s):
        """(P, U, V, T) at arc lengths s: point, left, posterior, tangent."""
        s = np.atleast_1d(np.asarray(s, float))
        P = np.column_stack([np.interp(s, self.s, self.P[:, k]) for k in range(3)])
        T = np.column_stack([np.interp(s, self.s, self.T[:, k]) for k in range(3)])
        T /= np.linalg.norm(T, axis=1, keepdims=True)
        U = np.tile([1., 0., 0.], (len(s), 1))
        V = np.cross(T, U)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        return P, U, V, T

    def project(self, p):
        """(s, u, v) of points p (n, 3)."""
        from scipy.spatial import cKDTree
        if self._tree is None:
            self._tree = cKDTree(self.P)
        p = np.atleast_2d(np.asarray(p, float))
        i = self._tree.query(p)[1]
        s = self.s[i] + ((p - self.P[i]) * self.T[i]).sum(1)
        P, U, V, _T = self.at(s)
        d = p - P
        return s, (d * U).sum(1), (d * V).sum(1)

    def point(self, s, u, v):
        """xyz of (s, u, v) (broadcast)."""
        s, u, v = np.broadcast_arrays(np.asarray(s, float), np.asarray(u, float), np.asarray(v, float))
        P, U, V, _T = self.at(s.ravel())
        out = P + u.reshape(-1, 1) * U + v.reshape(-1, 1) * V
        return out.reshape(s.shape + (3,))


def tract_map(level='T10'):
    with open(os.path.join(ATLAS, 'tracts_%s' % level, 'tracts.json')) as f:
        return json.load(f)['tracts']


def cord_surface(side='dorsal', level='T10', du=0.05):
    """(u, v): the cord's dorsal (largest v) or ventral (smallest v) outline,
    from every PAM50 tract polygon at that level."""
    pts = np.concatenate([np.asarray(p, float) for t in tract_map(level) for p in t['polygons_uv_mm'] if len(p)])
    us = np.arange(np.ceil(pts[:, 0].min() / du) * du, pts[:, 0].max() + 1e-9, du)
    edge = np.full(len(us), np.nan)
    for i, u in enumerate(us):
        near = pts[np.abs(pts[:, 0] - u) <= du / 2 + 1e-9, 1]
        if len(near):
            edge[i] = near.max() if side == 'dorsal' else near.min()
    keep = np.isfinite(edge)
    return us[keep], edge[keep]
