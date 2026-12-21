"""Exact outlines of triangle surfaces (the anatomy STLs) on a plane.

A triangle the plane crosses contributes one segment between the two points
where its edges cross the plane; the segments of one closed surface form its
outline. Used for the tissue boundaries drawn over field views (field_views.py,
studies/lead_spacing/render_views.py) and meant for the Cross-section viewer.

A vertex exactly on the plane counts as above it, so no triangle is ambiguous.
Not part of any signature.
"""
import numpy as np


def slice_triangles(vertices, triangles, point, normal):
    """(m, 2, 3) segments where the plane through `point` with `normal` cuts
    the triangles (vertices (n, 3), triangles (k, 3) indices)."""
    v = np.asarray(vertices, float)
    t = np.asarray(triangles, np.int64)
    d = (v - np.asarray(point, float)) @ np.asarray(normal, float)
    up = d >= 0.0
    n_up = up[t].sum(axis=1)
    t = t[(n_up == 1) | (n_up == 2)]
    if not len(t):
        return np.zeros((0, 2, 3))
    out = np.empty((len(t), 2, 3))
    filled = np.zeros(len(t), int)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        # Each edge in one direction (lower vertex index first), so the two
        # triangles sharing it compute bit-identical points: loops then close
        # exactly (segments_to_loops).
        a, b = np.minimum(t[:, i], t[:, j]), np.maximum(t[:, i], t[:, j])
        cross = up[a] != up[b]
        if not cross.any():
            continue
        da, db = d[a[cross]], d[b[cross]]
        f = (da / (da - db))[:, None]
        p = v[a[cross]] + f * (v[b[cross]] - v[a[cross]])
        rows = np.flatnonzero(cross)
        out[rows, filled[rows]] = p
        filled[rows] += 1
    return out[filled == 2]


def tissue_outlines(point, normal, classes=None, cache=None):
    """{tissue class: (m, 2, 3) segments} for the model's anatomy STLs
    (config.TISSUE_BODIES) on a plane. `cache` (a dict) keeps the STLs read."""
    import config as C
    from stlio import read_stl
    cache = {} if cache is None else cache
    out = {}
    for cls, paths in C.TISSUE_BODIES.items():
        if classes is not None and cls not in classes:
            continue
        segs = []
        for path in paths:
            if path not in cache:
                cache[path] = read_stl(path)
            v, t = cache[path]
            segs.append(slice_triangles(v, t, point, normal))
        segs = [s for s in segs if len(s)]
        if segs:
            out[cls] = np.concatenate(segs)
    return out


def segments_to_loops(segments):
    """Closed polylines (each (k, d), first point repeated last) joined from cut
    segments (m, 2, d); chains that do not close are dropped."""
    from collections import defaultdict
    seg = np.asarray(segments, float)
    if not len(seg):
        return []
    _, ids = np.unique(seg.reshape(-1, seg.shape[-1]), axis=0, return_inverse=True)
    ids = ids.reshape(-1, 2)
    adj = defaultdict(list)
    for i, (a, b) in enumerate(ids):
        if a != b:
            adj[a].append(i)
            adj[b].append(i)
    used = ids[:, 0] == ids[:, 1]
    loops = []
    for start in range(len(ids)):
        if used[start]:
            continue
        used[start] = True
        first, cur = ids[start]
        pts = [seg[start, 0], seg[start, 1]]
        while cur != first:
            nxt = [j for j in adj[cur] if not used[j]]
            if not nxt:
                break
            j = nxt[0]
            used[j] = True
            a, b = ids[j]
            cur, p = (b, seg[j, 1]) if a == cur else (a, seg[j, 0])
            pts.append(p)
        if cur == first and len(pts) >= 4:
            loops.append(np.array(pts))
    return loops


def polygon_area(loop):
    """Unsigned area of a closed 2D polyline."""
    x, y = loop[:, 0], loop[:, 1]
    return 0.5 * abs(np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1]))


def region_mask(loops, points):
    """Points inside the region the loops of ONE closed surface bound (even-odd:
    a loop inside another is a hole)."""
    from matplotlib.path import Path as MPath
    inside = np.zeros(len(points), bool)
    for lp in loops:
        inside ^= MPath(lp).contains_points(points)
    return inside
