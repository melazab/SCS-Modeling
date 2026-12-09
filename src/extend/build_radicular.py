"""The radicular arteries as Cramer & Darby draw them: from the segmental artery along the nerve to the cord.

    src/extend/.venv/bin/python src/extend/build_radicular.py [--set DIR] [--roots DIR]     # DIR: assembled set, edited in place

Cramer & Darby, 3rd ed.:
  - Fig. 2-4 (p. 22), p. 48-49, p. 306: the segmental artery runs back along the side of the vertebral body; at the
    intervertebral foramen it gives off the spinal ramus, whose neural branch "courses along the spinal nerve" and
    divides into the anterior and posterior radicular arteries, which run on the ventral and dorsal roots to the
    rootlets. Branches leave at acute angles and curve smoothly into their course.
  - p. 51, Fig. 2-19: the spinal ramus passes through the foramen beside the dural root sleeve.
  - p. 87-89, Fig. 3-15 B: radicular arteries supply the roots "and their meningeal coverings"; the radiculomedullary
    ones continue along the dorsal root to the posterior spinal artery, beside the dorsal rootlet line. Posterior
    radiculomedullary arteries are 0.2-0.5 mm across (p. 89).
RADO's version (AprilDorsalRootsBloodParallel_*) ran 1-4 mm outside each dorsal root, outside its dural cover, met
the segmental artery at whatever angle it passed (join_radicular.py glued them with a straight bridge), and inside the
canal crossed the CSF to the anterolateral cord vessel: a branch angle no artery has, a sudden diameter drop,
segmental arteries ending in blunt stubs, and radicular vessels outside the meninges instead of under them.

Per spinal nerve, built here:
  1. the segmental artery ends where its spinal ramus leaves it: its terminal stub past that point is cut away (its
     onward course to the back muscles is outside the model);
  2. the spinal ramus continues the artery's own direction and turns smoothly onto the spinal nerve, its radius
     tapering from 0.6 of the artery's to the radicular radius (a cosine taper over the ramus);
  3. the radicular artery runs on the dorsal side of the nerve (away from the sympathetic rami and the ventral root),
     just off the nerve surface and inside its dural cover, over the ganglion (inside RADO's sleeve) and along the
     dorsal root to the sac;
  4. inside the sac it follows the new dorsal root (build_roots.py's saved centrelines) to the confluence of its
     rootlets, then the lowest rootlet on its caudal side to the cord, and joins the posterior spinal artery (the cord
     vessel nearest that rootlet's foot), curving into it in the descending direction (Fig. 3-15).
The radius is RADICULAR_R_MM (0.4 mm across). The new vessels replace RADO's radicular vessels (same name pattern,
so the tissue map reads them as blood). Decisions go to build_radicular.json. Runs after prune_vessels.py, in place of
join_radicular.py.
"""
import argparse
import glob
import json
import os
import sys

import manifold3d as m3
import numpy as np
from scipy.interpolate import CubicHermiteSpline, make_smoothing_spline
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshkit as mk  # noqa: E402
import build_canal as bc  # noqa: E402
import join_radicular as jr  # noqa: E402
from build_roots import tube_along  # noqa: E402

PREFIX = "T8-10 - "
RADICULAR = "AprilDorsalRootsBloodParallel"
SEGMENTAL = "connection"
CORD_VESSELS = "neuro_blood_next_to_WM-1__extended_up4"
CUTTERS = ("drg", "sympathetic", "root")
RADICULAR_R_MM = 0.2             # Cramer p. 89: posterior radiculomedullary arteries 0.2-0.5 mm across
CLEAR_MM = 0.03                  # gap to the nerve surface it runs on (roots and ganglia outrank blood)
RAMUS_START_R = 0.6              # the spinal ramus starts at this fraction of the segmental artery's radius
STEP_MM = 0.15
CLEAR_EXT_MM = 0.08              # off the nerve's surface outside the sac (RADO's meshes are coarse)
CLEAR_INT_MM = 0.08              # off the root and rootlet inside the sac
ANGLES = np.radians(np.arange(0.0, 360.0, 15.0))
MAX_TURN = np.radians(15.0)      # per station (0.5 mm): the artery winds round the nerve gradually


def local_axis(X, P, reach):
    """centre and unit axis of the tube points X near P"""
    Q = X[np.linalg.norm(X - P, axis=1) < reach]
    c = Q.mean(0)
    return c, np.linalg.svd(Q - c, full_matrices=False)[2][0]


def surface_reach(cloud_tree, cloud, origin, direction, max_r=4.0):
    """distance from origin to the farthest surface point of a cloud within a thin cone around direction"""
    idx = cloud_tree.query_ball_point(origin, max_r)
    if not idx:
        return 0.0
    Q = cloud[idx] - origin
    d = np.linalg.norm(Q, axis=1)
    ok = d > 1e-6
    cosang = (Q[ok] @ direction) / d[ok]
    near = cosang > np.cos(np.radians(20))
    return float(d[ok][near].max()) if near.any() else 0.0


def free_tip(M, aorta_tree):
    """the end of a branch artery away from the aorta: the vertex with the largest distance along the artery's
    surface from where it leaves the aorta"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    V, T = mk.weld(mk.manifold_tri(M.refine_to_length(0.4)), 1e-7)
    E = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    w = np.linalg.norm(V[E[:, 0]] - V[E[:, 1]], axis=1)
    G = coo_matrix((w, (E[:, 0], E[:, 1])), shape=(len(V), len(V))).tocsr()
    seeds = np.nonzero(aorta_tree.query(V)[0] < 0.5)[0]
    if len(seeds) == 0:
        seeds = [int(np.argmin(aorta_tree.query(V)[0]))]
    d = dijkstra(G, directed=False, indices=seeds, min_only=True)
    d[~np.isfinite(d)] = -1
    return V[int(np.argmax(d))]


def wind(axis_pts, reach_fn, obst_tree, start_dir=None, prefer=None):
    """vessel centres beside a run of axis points: at each point the side (angle round the axis) that keeps clear of
    obstacles, preferring prefer(i) (a unit vector) and turning at most MAX_TURN per point; start_dir forces the first
    side. reach_fn(i, P, d) -> distance from the axis to where the vessel's centre goes in direction d."""
    n, A = len(axis_pts), len(ANGLES)
    cent = np.zeros((n, A, 3))
    cost = np.zeros((n, A))
    frames = []
    for i in range(n):
        P = axis_pts[i]
        t_ = axis_pts[min(i + 1, n - 1)] - axis_pts[max(i - 1, 0)]
        t_ /= max(np.linalg.norm(t_), 1e-12)
        e1 = perp(prefer(i), t_)
        e2 = np.cross(t_, e1)
        frames.append((e1, e2))
        for k, a in enumerate(ANGLES):
            d = np.cos(a) * e1 + np.sin(a) * e2
            c = P + d * reach_fn(i, P, d)
            cent[i, k] = c
            clr = (obst_tree.query(c)[0] - RADICULAR_R_MM) if obst_tree is not None else 1.0
            cost[i, k] = -min(clr, 0.6) + 0.15 * (1 - np.cos(a)) + (50.0 if clr < 0.03 else 0.0)
    if start_dir is not None:
        e1, e2 = frames[0]
        a0 = np.arctan2(start_dir @ e2, start_dir @ e1)
        dif = np.abs((ANGLES - a0 + np.pi) % (2 * np.pi) - np.pi)
        cost[0] += np.where(dif <= np.radians(45), 0.0, 1e3)
    dA = np.abs((ANGLES[:, None] - ANGLES[None, :] + np.pi) % (2 * np.pi) - np.pi)
    trans = np.where(dA <= MAX_TURN + 1e-9, 0.3 * dA, 1e4)
    acc = cost[0].copy()
    back = np.zeros((n, A), int)
    for i in range(1, n):
        tot = acc[:, None] + trans
        back[i] = np.argmin(tot, axis=0)
        acc = tot[back[i], np.arange(A)] + cost[i]
    k = int(np.argmin(acc))
    out = [k]
    for i in range(n - 1, 0, -1):
        k = back[i][k]
        out.append(k)
    out = out[::-1]
    worst = min(cost[i, out[i]] for i in range(n))
    return np.array([cent[i, out[i]] for i in range(n)]), float(-worst)


def plan_route(start, goal_tree, goal_pts, block_tree, wall_tree, follow_tree, box_pts, h=0.12, clear=0.06):
    """Shortest route through free CSF from start to the goal surface (the posterior spinal artery): voxels at least
    RADICULAR_R_MM + clear from every root, rootlet and ganglion and RADICULAR_R_MM + 0.03 from the cord and the sac
    wall; cheaper within 0.7 mm of follow (the artery keeps to its own root, Cramer Fig. 3-15). Returns a polyline."""
    from skimage.graph import MCP_Geometric
    lo, hi = box_pts.min(0) - 1.5, box_pts.max(0) + 1.5
    shape = tuple(np.ceil((hi - lo) / h).astype(int) + 1)
    cost = np.empty(shape, np.float32)
    goal = np.zeros(shape, bool)
    gx, gy = np.meshgrid(np.arange(shape[0]) * h + lo[0], np.arange(shape[1]) * h + lo[1], indexing="ij")
    for k in range(shape[2]):
        X = np.column_stack([gx.ravel(), gy.ravel(), np.full(gx.size, lo[2] + k * h)])
        db = block_tree.query(X, distance_upper_bound=1.0)[0]
        dw = wall_tree.query(X, distance_upper_bound=1.0)[0] if wall_tree is not None else np.full(len(X), np.inf)
        df = follow_tree.query(X, distance_upper_bound=4.0)[0]
        dg = goal_tree.query(X, distance_upper_bound=0.5)[0]
        free = (db > RADICULAR_R_MM + clear) & ((dw > RADICULAR_R_MM + 0.03) | (dg < 0.15))
        c = 1.0 + 3.0 * (1.0 - np.exp(-np.maximum(np.minimum(df, 4.0) - 0.7, 0.0) / 1.0))
        c[~free] = np.inf
        cost[:, :, k] = c.reshape(shape[:2])
        goal[:, :, k] = (free & (dg < 0.15)).reshape(shape[:2])
    si = tuple(np.clip(np.round((start - lo) / h).astype(int), 0, np.array(shape) - 1))
    if os.environ.get("RADICULAR_DEBUG"):
        from scipy import ndimage as ndi
        free = np.isfinite(cost)
        lab, nlab = ndi.label(free, structure=np.ones((3, 3, 3)))
        gl = set(np.unique(lab[goal])) - {0}
        print("    debug: grid %s, free %.1f%%, start free %s, start component %d, goal voxels %d in components %s, %d components"
              % (shape, 100 * free.mean(), bool(free[si]), lab[si], int(goal.sum()), sorted(gl)[:6], nlab), flush=True)
    if not np.isfinite(cost[si]):
        cost[si] = 1.0                                      # the start sits on the root's offset; never blocked by itself
    ends = np.argwhere(goal)
    if not len(ends):
        return None
    m = MCP_Geometric(cost, fully_connected=True)
    acc, _ = m.find_costs([si], ends.tolist(), find_all_ends=False)
    reach = acc[tuple(ends.T)]
    if not np.isfinite(reach).any():
        return None
    e = tuple(ends[int(np.argmin(reach))])
    path = np.array(m.traceback(e)) * h + lo
    return path


def perp(v, t):
    w = v - (v @ t) * t
    return w / max(np.linalg.norm(w), 1e-12)


def resample(P, step):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    keep = np.r_[True, seg > 1e-6]
    P = P[keep]
    L = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    q = np.linspace(0.0, L[-1], max(4, int(L[-1] / step) + 1))
    return np.column_stack([np.interp(q, L, P[:, k]) for k in range(3)]), q


def main():
    g = os.path.join(mk.C.OUT, "geometry")
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", default=os.path.join(g, "normal_t6_t11_assembled"))
    ap.add_argument("--roots", default=os.path.join(g, "normal_t6_t11_roots"))
    ap.add_argument("--only", default="", help="comma-separated nerves (T9L,...): rebuild only these")
    a = ap.parse_args()
    only = set(t for t in a.only.split(",") if t)
    fr = bc.Frame(json.load(open(os.path.join(a.set, "centreline.json"))))
    files = sorted(glob.glob(os.path.join(a.set, PREFIX + "*.STL")))
    pipe = {f: mk.pipe_of(os.path.basename(f)[:-4]) for f in files}
    cutters = m3.Manifold.batch_boolean([mk.load_manifold(f)[0] for f in files if pipe[f] in CUTTERS], m3.OpType.Add)
    cutter_clouds, cord_clouds = [], []
    for f in files:
        if pipe[f] in CUTTERS or pipe[f] in ("white", "grey"):
            Mc = mk.load_manifold(f)[0]
            cl = jr.cloud(Mc)
            (cutter_clouds if pipe[f] in CUTTERS else cord_clouds).append((f, cl, np.array([cl.min(0), cl.max(0)])))
    bone_clouds = []
    for f in files:
        if pipe[f] in ("vertebra", "disc"):
            cl = jr.cloud(mk.load_manifold(f)[0])
            bone_clouds.append((f, cl, np.array([cl.min(0), cl.max(0)])))
    sac_clouds = []
    for f in files:
        if os.path.basename(f).startswith(PREFIX + "neuro_Meninges-1__extended_up4"):
            cl = jr.cloud(mk.load_manifold(f)[0])
            sac_clouds.append((f, cl, np.array([cl.min(0), cl.max(0)])))
    drgs = [(f, mk.load_manifold(f)[0]) for f in files if pipe[f] == "drg"]
    arteries = {f: mk.load_manifold(f)[0] for f in files if os.path.basename(f)[len(PREFIX):].startswith(SEGMENTAL)}
    aorta_tree = cKDTree(jr.cloud(mk.load_manifold(glob.glob(os.path.join(a.set, PREFIX + "Thoracic_aorta*.STL"))[0])[0]))
    art_cloud = {f: jr.cloud(M) for f, M in arteries.items()}
    cord_tubes = [jr.cloud(c) for c in mk.load_manifold(os.path.join(a.set, PREFIX + CORD_VESSELS + ".STL"))[0].decompose()]
    roots = json.load(open(os.path.join(a.roots, "build_roots.json")))["roots"]
    report, new_vessels, trimmed = {}, {}, {}
    for rec in roots:
        if rec["kind"] != "dorsal":
            continue
        tag = "%s%s" % (rec["nerve"], "L" if rec["side"] == "left" else "R")
        if only and tag not in only:
            continue
        paths = rec["paths"]
        core_f = os.path.join(a.set, rec["rado_core"])
        core = mk.load_manifold(core_f)[0]
        mid_f = core_f.replace("AprilDorsalRootsInside", "AprilDorsalRootsMiddle")
        nerve_cloud = np.vstack([jr.cloud(core)] + ([jr.cloud(mk.load_manifold(mid_f)[0])] if os.path.exists(mid_f) else []))
        Ccore, r_core = mk.tube_centreline(mk.manifold_tri(core), 0.5)
        sC = fr.s_of(Ccore)
        pC, tC, euC, evC = fr.at(sC)
        uC = ((Ccore - pC) * euC).sum(1)
        Ccore = Ccore[np.argsort(-np.abs(uC))]                       # lateral end first
        # its ganglion
        dcen = Ccore.mean(0)
        drg_f, drg = min(drgs, key=lambda q: np.linalg.norm(np.array(q[1].bounding_box()).reshape(2, 3).mean(0) - dcen))
        drg_cloud = jr.cloud(drg)
        dc = drg_cloud.mean(0)
        _, sv, Vt = np.linalg.svd(drg_cloud - dc, full_matrices=False)
        semi = np.array([np.abs((drg_cloud - dc) @ Vt[k]).max() for k in range(3)])   # the ganglion's half-axes

        def ell_reach(P, d):
            """distance along d from P to the ganglion's ellipsoid surface (0 if P is outside it)"""
            q, w = ((P - dc) @ Vt.T) / semi, (d @ Vt.T) / semi
            A_, B_, C_ = w @ w, 2 * q @ w, q @ q - 1
            disc = B_ * B_ - 4 * A_ * C_
            return 0.0 if C_ > 0 or disc < 0 else float((-B_ + np.sqrt(disc)) / (2 * A_))
        nerve_all = np.vstack([nerve_cloud, drg_cloud])
        nerve_tree = cKDTree(nerve_all)
        # its segmental artery: the one passing closest to the nerve; where it does, the spinal ramus leaves it
        best = None
        for f, Xa in art_cloud.items():
            d, i = cKDTree(nerve_cloud).query(Xa)
            k = int(d.argmin())
            if best is None or d[k] < best[0]:
                best = (float(d[k]), f, Xa[k])
        gap, art_f, Pa = best
        Ma = arteries[art_f]
        Xa = art_cloud[art_f]
        r_a = 2 * Ma.volume() / Ma.surface_area()
        ca, axa = local_axis(Xa, Pa, 6.0)
        # the artery's flow runs from the aorta to its free tip: the surface point farthest from the aorta along the
        # artery's own surface (geodesic), not in a straight line (it arcs around the vertebral body)
        tipP = free_tip(Ma, aorta_tree)
        if (tipP - Pa) @ axa < 0:
            axa = -axa
        # origin of the ramus: on the artery's axis, 1-5 mm before its closest approach to the nerve (the first that
        # lets the ramus's tapering tube reach the nerve without entering it)
        Oc = ca + ((Pa - ca) @ axa) * axa
        E = np.array(paths["exit"])
        O = Oc - 1.0 * axa
        k0 = int(np.argmin(np.linalg.norm(Ccore - Oc, axis=1)))
        kE = int(np.argmin(np.linalg.norm(Ccore - E, axis=1)))
        lo, hi = sorted((k0, kE))
        seq = Ccore[lo:hi + 1] if k0 <= kE else Ccore[lo:hi + 1][::-1]
        if k0 > kE:
            seq = Ccore[kE:k0 + 1][::-1]
        # obstacles: everything that outranks blood near this nerve (its own core, coating and ganglion included), and bone
        nb = np.array([np.vstack([nerve_all, Oc[None]]).min(0) - 8, np.vstack([nerve_all, Oc[None]]).max(0) + 8])
        nearb = lambda bb: (bb[0] <= nb[1]).all() and (nb[0] <= bb[1]).all()  # noqa: E731
        post = lambda P: fr.at(np.array([fr.s_of(P[None])[0]]))[3][0]          # noqa: E731
        block_ext = cKDTree(np.vstack([cl for f, cl, bb in cutter_clouds if nearb(bb)]))
        bone_ext = cKDTree(np.vstack([cl for f, cl, bb in bone_clouds if nearb(bb)]))
        follow_ext = cKDTree(nerve_all)
        r0 = RAMUS_START_R * r_a
        # the ramus's origin: on the artery's axis, the first point back from its closest approach to the nerve that is
        # clear of nerve, chain and bone (RADO's arteries cross the sympathetic chain in places)
        back = 1.0
        for back in np.arange(1.0, 10.01, 0.5):
            O_try = Oc - back * axa
            if block_ext.query(O_try)[0] > RADICULAR_R_MM + 0.15 and bone_ext.query(O_try)[0] > RADICULAR_R_MM + 0.12:
                break
        O = Oc - back * axa
        pre = O + np.linspace(0.0, 1.5, 11)[:, None] * axa         # the ramus leaves along the artery's own course
        Lr = 1.5
        il, hit_r = 0, 0.0
        ext = None                                                  # planned below, once the canal start is known
        # 1. cut the artery's stub beyond the ramus's origin (keep the part attached to the aorta)
        cut = Ma.trim_by_plane((-axa).tolist(), float(-(axa @ (O + 0.3 * axa))))
        parts = sorted(cut.decompose(), key=lambda c: -c.volume())
        Ma2 = parts[0]
        stub = Ma.volume() - Ma2.volume()
        # 4. inside the sac: from the root's exit along the root (cheaper beside it) to the posterior spinal artery,
        #    by the shortest route through free CSF; then a smooth merge into that artery's descending course
        trunk = np.array(paths["trunk"])[::-1]                       # sac exit -> confluence
        rootlet = np.array(paths["rootlets"][0])[::-1]               # confluence -> foot on the cord
        r_root = paths["radius"]
        dE = np.array(paths["exit_dir"])
        own_pts = np.vstack([trunk, rootlet])
        foot = np.array(paths["rootlets"][0][0])
        psa = min(cord_tubes, key=lambda Xc: cKDTree(Xc).query(foot)[0])
        sE_ = fr.s_of(E[None])[0]
        s_psa = fr.s_of(psa)
        win = (s_psa > sE_ - 4) & (s_psa < sE_ + 26)
        start_axis = E - 1.0 * dE
        k_st = int(np.argmin(np.linalg.norm(trunk - start_axis, axis=1)))
        t_st = trunk[min(k_st + 1, len(trunk) - 1)] - trunk[max(k_st - 1, 0)]
        t_st /= np.linalg.norm(t_st)
        start = trunk[k_st] + perp(post(trunk[k_st]), t_st) * (r_root + RADICULAR_R_MM + CLEAR_INT_MM)
        nb2 = np.array([np.vstack([start[None], psa[win], own_pts]).min(0) - 3, np.vstack([start[None], psa[win], own_pts]).max(0) + 3])
        near = lambda bb: (bb[0] <= nb2[1]).all() and (nb2[0] <= bb[1]).all()  # noqa: E731
        block_tree = cKDTree(np.vstack([cl for f, cl, bb in cutter_clouds if near(bb)]))
        wall_tree = cKDTree(np.vstack([cl for f, cl, bb in cord_clouds + sac_clouds if near(bb)]))
        follow_tree = cKDTree(np.vstack([np.linspace(trunk[i], trunk[i + 1], 4) for i in range(len(trunk) - 1)] +
                                        [np.linspace(rootlet[i], rootlet[i + 1], 4) for i in range(len(rootlet) - 1)]))
        # the search box holds the nerve and its ganglion whole (the route may need to pass round the ganglion)
        lat = np.abs(((nerve_all - fr.at(fr.s_of(nerve_all))[0]) * fr.at(fr.s_of(nerve_all))[2]).sum(1))
        u_ramus = abs(float((pre[-1] - fr.at(fr.s_of(pre[-1][None]))[0][0]) @ fr.at(fr.s_of(pre[-1][None]))[2][0]))
        # the ramus follows the artery's own course as far as that stays clear of nerve and bone (the acute branch
        # angle of Fig. 2-4), then the route search takes it on
        ok_pre = (block_ext.query(pre)[0] > RADICULAR_R_MM + 0.11) & (bone_ext.query(pre)[0] > RADICULAR_R_MM + 0.08)
        kp = 0
        while kp + 1 < len(pre) and ok_pre[kp + 1]:
            kp += 1
        pre = pre[:kp + 1]
        box1 = np.vstack([pre, start[None], nerve_all[lat <= u_ramus + 2.0]])
        route1 = plan_route(pre[-1], cKDTree(start[None]), start[None], block_ext, bone_ext, follow_ext, box1)
        relaxed = None
        if route1 is None:                                          # a tight foramen: let it graze the nerve, then bone
            route1 = plan_route(pre[-1], cKDTree(start[None]), start[None], block_ext, bone_ext, follow_ext, box1, clear=0.01)
            relaxed = "grazes the nerve"
        if route1 is None:
            route1 = plan_route(pre[-1], cKDTree(start[None]), start[None], block_ext, None, follow_ext, box1, clear=0.01)
            relaxed = "grazes the nerve and the bone"
        if route1 is None:
            report[tag] = dict(error="no free route along the nerve")
            print("  %-4s NO FREE ROUTE along the nerve" % tag, flush=True)
            continue
        ext, _q1 = resample(np.vstack([pre, route1, start[None]]), STEP_MM)
        clr_ext = float(block_ext.query(ext[len(pre):])[0].min() - RADICULAR_R_MM)
        route = plan_route(start, cKDTree(psa[win]), psa[win], block_tree, wall_tree, follow_tree,
                           np.vstack([start[None], psa[win], trunk, rootlet[:max(2, len(rootlet) // 2)]]))
        if route is None:
            report[tag] = dict(error="no free route to the posterior spinal artery")
            print("  %-4s NO FREE ROUTE inside the sac" % tag, flush=True)
            continue
        route, _q = resample(route, STEP_MM)
        clr_int = float(block_tree.query(route)[0].min() - RADICULAR_R_MM)
        # merge into the posterior spinal artery: curve into its descending course, 1.5 mm further down its axis
        Pp = psa[cKDTree(psa).query(route[-1])[1]]
        cp_, axp = local_axis(psa, Pp, 2.0)
        tdown = -fr.at(np.array([fr.s_of(route[-1][None])[0]]))[1][0]
        axp = axp if axp @ tdown > 0 else -axp
        pb = route[max(0, len(route) - int(1.0 / STEP_MM))]
        Pj = cp_ + ((pb - cp_) @ axp) * axp + 1.5 * axp
        Lj = float(np.linalg.norm(Pj - pb))
        tin = route[max(0, len(route) - int(1.0 / STEP_MM))] - route[max(0, len(route) - int(1.0 / STEP_MM) - 3)]
        tin /= max(np.linalg.norm(tin), 1e-9)
        join = CubicHermiteSpline([0.0, 1.0], np.array([pb, Pj]), np.array([tin * Lj, axp * Lj]))(np.linspace(0, 1, max(6, int(Lj / STEP_MM))))
        intra = np.vstack([route[:max(1, len(route) - int(1.0 / STEP_MM))], join])
        join = intra[-1:][:0]
        # the whole centreline, smoothed (the ramus keeps its start), radius tapering along the ramus
        path = np.vstack([ext, intra])
        P, q = resample(path, STEP_MM)
        n_fix = int(Lr / STEP_MM)
        Ps = np.column_stack([make_smoothing_spline(q, P[:, k], lam=0.3)(q) for k in range(3)])
        Ps[:3] = P[:3]
        Ps[-3:] = P[-3:]
        r0 = RAMUS_START_R * r_a
        w = np.clip(q / 4.0, 0, 1)                                   # the ramus tapers over its first 4 mm
        rad = RADICULAR_R_MM + (r0 - RADICULAR_R_MM) * 0.5 * (1 + np.cos(np.pi * w))
        tube = tube_along(Ps, rad, n=20)
        left = sorted((c for c in (tube - cutters).decompose() if c.volume() > 1e-4), key=lambda c: -c.volume())
        notch = tube.volume() - sum(c.volume() for c in left)
        whole = len(left) == 1
        new_vessels[tag] = tube
        trimmed[art_f] = Ma2
        report[tag] = dict(artery=os.path.basename(art_f)[len(PREFIX):-4], artery_radius_mm=round(r_a, 3), stub_cut_mm3=round(stub, 2),
                           ramus_mm=round(Lr, 1), length_mm=round(float(q[-1]), 1), ganglion=os.path.basename(drg_f)[len(PREFIX):-4],
                           pieces_after_partition=len(left), lost_to_roots_mm3=round(notch, 4),
                           clearance_outside_mm=round(clr_ext, 3), clearance_inside_mm=round(clr_int, 3),
                           ramus_starts_mm_before_closest=back, ramus_hits_nerve_mm3=round(hit_r, 4), relaxed=relaxed)
        print("  %-4s from %-22s (r %.2f): stub %.1f mm3 cut, ramus %.1f mm, artery %.0f mm to the posterior spinal artery; %s, %.3f mm3 under roots/ganglia"
              % (tag, report[tag]["artery"], r_a, stub, Lr, q[-1], "whole" if whole else "CUT INTO %d PIECES" % len(left), notch), flush=True)
    # replace RADO's radicular vessels and write the trimmed arteries
    for f in files:
        stem = os.path.basename(f)[len(PREFIX):-4]
        if stem.startswith(RADICULAR) and "_link-" not in stem and (not only or stem.split("_")[-1] in only):
            os.remove(f)
    for tag, M in new_vessels.items():
        mk.write_stl(os.path.join(a.set, PREFIX + "%s_%s.STL" % (RADICULAR, tag)), mk.manifold_tri(M), b"src/extend/build_radicular.py")
    for f, M in trimmed.items():
        os.remove(f)
        mk.write_stl(f, mk.manifold_tri(M), b"src/extend/build_radicular.py")
    jp = os.path.join(a.set, "build_radicular.json")
    if only and os.path.exists(jp):
        prev = json.load(open(jp))
        prev.update(report)
        report = prev
    json.dump(report, open(jp, "w"), indent=1)
    print("radicular: %d arteries, %d whole after the partition" % (len(report), sum(r.get("pieces_after_partition") == 1 for r in report.values())))


if __name__ == "__main__":
    main()
