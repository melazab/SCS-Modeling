"""Estimate mesh and preview resources before a build.

Integrate 1/h^3 on a coarse sampling grid using the same anatomical bounds and
region surfaces as build_mesh. The count calibration (2.41) was measured on
six older canal-only meshes; full-anatomy estimates are provisional. RAM covers
meshing, classification and bounded face sorting, with a conservative range.
The solver has its own memory check; meshing success is not a solve guarantee.

Setup is the expensive part, and nearly all of it is the anatomy: distances from
every grid point to the dura, white matter, canal, fine and coarse surfaces.
Those do not depend on the lead, so they are computed once per anatomy set and
kept in fem/out/cost_cache/; a new lead then costs only its own distances
(about a minute -> a few seconds on the extended T6-T12 model). The cached
model is identical to the uncached one, bit for bit (fem/tests/test_mesh_cost.py).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import config as C
from stlio import read_stl
from mesh_geometry import SLAB_MM

# Empirical over-count of the perfect-regular-tet integral vs. what gmsh
# actually produces. See the calibration table in the module docstring.
RAW_TO_ACTUAL = 2.41

# Sampling grid for the ESTIMATE only (mm). build_mesh uses 0.25 mm; this is
# coarser by 4x per axis = 64x fewer points, which is what makes this
# interactive. Validated against the fine-grid integral in
# `_selftest_against_known_runs()` below -- coarse sampling tracks the fine
# integral closely because h(x) is a smooth (piecewise-linear-in-distance)
# function, so undersampling shifts the integral far less than it would for a
# field with fine structure.
ESTIMATE_GRID_MM = 2.0

# Peak memory of a whole mesh job (Gmsh, classification, faces, preview), from
# the completed Pioneer mesh jobs (sacct MaxRSS of the batch step; tets from
# mesh_report.json), recalibrated 2026-11-05:
#
#     tets       peak      bytes/tet   job time   cores   run
#     40.3 M     19.0 GB   471         24 min     16      1a1d9eb4 (10-15)
#     413.9 M    141.0 GB  340         51 min     24      3a3f7162 (10-23)
#     413.8 M    139.4 GB  337         51 min     24      c7ff997a (10-24)
#
# A line through them is ~4 GB + 330 bytes/tet (the likely peak); the upper end
# is 1.5x that, and it is the upper end the budget gate compares. The
# 2026-09-15 workstation OOM (47.5 M tets at 29.9 GB, before face matching was
# rewritten) sits at that upper end. The previous constants (400 and 1.5 x 700
# bytes/tet) put the pilots at 163-427 GB against 141 GB measured.
RAM_BASE_GB = 4.0
BYTES_PER_TET = 330
RAM_MARGIN = 1.5

# Whole mesh-job time on the cluster (16-24 cores), from the same three jobs:
# ~21 min that does not scale with the tet count (anatomy, size field over
# the whole box) plus ~232 k tets/s. Whole-model meshes; a crop shortens the
# fixed part.
CLUSTER_JOB_BASE_S = 1260
CLUSTER_TETS_PER_SEC = 232_000

# Rough throughput, tets per second, for the meshing stage on this machine.
# Anchored on the 2026-09-14 fine build: 3.50 M tets, 912.8 s total of which
# roughly 150 s was meshing (the rest was the size field) -> ~23 k tets/s.
# Used only to say "minutes" vs "hours"; not a promise.
TETS_PER_SEC = 23_000


# How much coarser than build_mesh's own surface clouds the estimator's
# clouds are. Measured 2026-09-15 against the three runs with known tet
# counts -- build time is dominated by cKDTree construction over these
# clouds, so this is the one knob that matters for interactivity:
#
#     factor   build    worst error vs. ground truth
#       1      20.6 s            1.7 %
#       2       4.3 s            2.3 %     <- chosen
#       3       2.1 s            4.8 %
#       4       1.2 s            5.4 %
#
# 2 buys a 4.8x speed-up for 0.6 percentage points of accuracy. Past that the
# clouds get sparse enough that distance-to-nearest-SAMPLE starts to diverge
# from distance-to-SURFACE near the thin dura, and the estimate drifts low.
DENSIFY_FACTOR = 2.0


def _clouds(contact_stl=None, insulator_stl=None, densify_factor=DENSIFY_FACTOR):
    """Surface point clouds for the four size-field regions.

    Mirrors build_mesh.build()'s own cloud construction, but with coarser
    densify targets (densify_factor > 1 loosens them) since an estimate does
    not need every facet subdivided -- see DENSIFY_FACTOR above.
    """
    from mesh_geometry import geometry
    return geometry(contact_stl, insulator_stl, factor=densify_factor)


CACHE_DIR = os.path.join(C.OUT, "cost_cache")
# Bump when what the anatomy cache holds, or how it is computed, changes.
CACHE_VERSION = 1
# Distances are capped here (conservative for the UI's H_Max <= 10 mm and
# growth >= .5): an unbounded search far from narrow root surfaces is slow.
DIST_CAP_MM = 24.0
LOCK_WAIT_S = 300


def _lead_cloud(contact_stl, insulator_stl, densify_factor):
    """The 'lead' size-field cloud and the lead files' vertex bounds, read the
    way mesh_geometry.geometry() reads them (its last block). The anatomy cache
    checks the two agree whenever it is built."""
    from build_mesh import densify
    from mesh_geometry import TARGET
    pieces, bounds = [], []
    for path in list(contact_stl.values()) + [insulator_stl]:
        v, t = read_stl(path)
        bounds.extend((v.min(0), v.max(0)))
        pieces.append(densify(v, t, TARGET["lead"] * densify_factor))
    return np.concatenate(pieces), np.asarray(bounds)


def _anatomy_key(densify_factor, grid, margin):
    """Everything the anatomy part depends on: the anatomy files' content, the
    code that reads and densifies them, and the sampling settings."""
    import artifacts
    from mesh_geometry import REGION_CLASSES, TARGET
    here = os.path.dirname(os.path.abspath(__file__))
    files = [(region, cls, os.path.relpath(path, C.ROOT), artifacts.file_hash(path))
             for region, classes in REGION_CLASSES.items() for cls in classes
             for path in C.TISSUE_BODIES.get(cls, ())]
    code = [artifacts.file_hash(os.path.join(here, name))
            for name in ("mesh_geometry.py", "build_mesh.py", "stlio.py")]
    return artifacts.digest(dict(version=CACHE_VERSION, files=files, code=code,
                                 targets=TARGET, factor=float(densify_factor), grid=float(grid),
                                 margin=float(margin), cap=DIST_CAP_MM))


def _distances(cloud, points):
    from scipy.spatial import cKDTree
    distance = cKDTree(cloud).query(points, workers=4, distance_upper_bound=DIST_CAP_MM)[0]
    # A capped distance is a lower bound: for settings whose influence extends
    # farther, this overestimates refinement rather than missing distant
    # refinement and underestimating memory.
    return np.minimum(distance, DIST_CAP_MM)


def _grid(lo, hi, grid):
    n = np.maximum(np.ceil((hi - lo) / grid).astype(int) + 1, 2)
    axes = [lo[i] + grid * np.arange(n[i]) for i in range(3)]
    gx, gy, gz = np.meshgrid(*axes, indexing="ij")
    return np.stack([gx.ravel(), gy.ravel(), gz.ravel()], 1)


class CostModel(object):
    """Holds the expensive-but-parameter-independent part of the estimate.

    The distances from each sample point to each region's surface depend ONLY
    on the geometry and the sampling grid -- NOT on H_MIN/H_MAX/h_near/
    plateau/growth. So they are computed once here, and then any number of
    parameter combinations can be costed by pure arithmetic in milliseconds.
    That is what lets the panel re-estimate live as a spinbox moves.

    With cache=True (the default) the anatomy part comes from CACHE_DIR, built
    on first use under a file lock so concurrent panels build it once; only
    the lead's own surface is measured per lead. `cache_hit` says which.
    """

    def __init__(self, contact_stl=None, insulator_stl=None,
                 grid=ESTIMATE_GRID_MM, margin=1.0, cache=True,
                 densify_factor=DENSIFY_FACTOR):
        import time
        t0 = time.time()
        contact_stl = C.CONTACT_STL if contact_stl is None else contact_stl
        insulator_stl = C.INSULATOR_STL if insulator_stl is None else insulator_stl
        self.grid, self.margin, self.cache_hit = grid, margin, False
        built = False
        if cache:
            try:
                built = self._from_cache(contact_stl, insulator_stl, grid, margin, densify_factor)
            except Exception as exc:                            # noqa: BLE001
                print("mesh_cost: anatomy cache unusable (%s: %s); computing in full"
                      % (type(exc).__name__, exc), file=sys.stderr, flush=True)
        if not built:
            self._full(contact_stl, insulator_stl, grid, margin, densify_factor)
        self.n_samples = len(self.points)
        self.setup_seconds = time.time() - t0

    def _full(self, contact_stl, insulator_stl, grid, margin, densify_factor, anatomy=None):
        """The uncached computation. With anatomy= (a path), also write the
        anatomy part there, after checking the lead reads as geometry() does."""
        from mesh_geometry import Extent
        clouds, bounds = _clouds(contact_stl, insulator_stl, densify_factor)
        # The crop window is per parameter set, so keep the sample points and
        # mask them per estimate; the full box is sampled once.
        self.extent = Extent(clouds, bounds)
        lo, hi = self.extent.box(0, margin)
        self.points = _grid(lo, hi, grid)
        self.dists = {name: _distances(cloud, self.points) for name, cloud in clouds.items()}
        if anatomy is None:
            return
        lead, lead_bounds = _lead_cloud(contact_stl, insulator_stl, densify_factor)
        k = len(lead_bounds)
        if not (np.array_equal(lead, clouds["lead"]) and np.array_equal(lead_bounds, bounds[-k:])):
            raise RuntimeError("mesh_geometry.geometry() no longer reads the lead the way "
                               "mesh_cost._lead_cloud() does; the cache would be wrong")
        anat = {name: cloud for name, cloud in clouds.items() if name != "lead"}
        rest = Extent(anat, bounds[:-k])          # anatomy-only slabs (no crop of its own)
        pts = np.concatenate(list(anat.values()))
        z0 = float(pts[:, 2].min())
        kz = ((pts[:, 2] - z0) // SLAB_MM).astype(np.int64)
        n = int(kz.max()) + 1
        slab_lo, slab_hi = np.full((n, 3), np.inf), np.full((n, 3), -np.inf)
        np.minimum.at(slab_lo, kz, pts)
        np.maximum.at(slab_hi, kz, pts)
        import artifacts
        artifacts.atomic_npz(anatomy, lo_all=rest.lo_all, hi_all=rest.hi_all, z0=z0,
                             slab_lo=slab_lo, slab_hi=slab_hi, grid=grid, margin=margin,
                             **{"dist_" + name: self.dists[name] for name in anat})

    def _from_cache(self, contact_stl, insulator_stl, grid, margin, densify_factor):
        """True when the anatomy cache could be used for this lead (building it
        first if needed); False when the lead lies outside the cached box, so
        the caller computes everything."""
        import fcntl
        os.makedirs(CACHE_DIR, exist_ok=True)
        path = os.path.join(CACHE_DIR, "anatomy_%s.npz" % _anatomy_key(densify_factor, grid, margin)[:24])
        import time
        with open(path + ".lock", "w") as lock:
            # One builder; the others wait, then read. Never wait forever (the
            # worker on a cluster node runs this too, on NFS): after LOCK_WAIT_S
            # the caller computes in full instead.
            deadline = time.time() + LOCK_WAIT_S
            while True:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    if time.time() > deadline:
                        raise TimeoutError("anatomy cache locked for %d s" % LOCK_WAIT_S)
                    time.sleep(0.5)
            if not os.path.isfile(path):
                self._full(contact_stl, insulator_stl, grid, margin, densify_factor, anatomy=path)
                return True
        from mesh_geometry import Extent
        with np.load(path) as d:
            cached = {key: d[key] for key in d.files}
        lead, lead_bounds = _lead_cloud(contact_stl, insulator_stl, densify_factor)
        lo_all = np.minimum(cached["lo_all"], lead_bounds.min(0))
        hi_all = np.maximum(cached["hi_all"], lead_bounds.max(0))
        z0, slab_lo, slab_hi = float(cached["z0"]), cached["slab_lo"].copy(), cached["slab_hi"].copy()
        kz = ((lead[:, 2] - z0) // SLAB_MM).astype(np.int64)     # as Extent bins them
        # The cached grid and slabs hold only if the lead adds nothing outside
        # them (it sits in the epidural space or a foramen, so it never does).
        if not (np.array_equal(lo_all, cached["lo_all"]) and np.array_equal(hi_all, cached["hi_all"])
                and lead[:, 2].min() >= z0 and kz.max() < len(slab_lo)):
            return False
        np.minimum.at(slab_lo, kz, lead)
        np.maximum.at(slab_hi, kz, lead)
        ext = Extent({}, np.vstack([lo_all, hi_all]))    # whole-model boxes ...
        ext.z0, ext.slab_lo, ext.slab_hi = z0, slab_lo, slab_hi   # ... plus the slabs a crop needs
        ext.lead_z = (float(lead[:, 2].min()), float(lead[:, 2].max()))
        self.extent = ext
        lo, hi = ext.box(0, margin)
        self.points = _grid(lo, hi, grid)
        self.dists = {key[len("dist_"):]: cached[key] for key in cached if key.startswith("dist_")}
        self.dists["lead"] = _distances(lead, self.points)
        self.cache_hit = True
        return True

    def raw_tets(self, params):
        """The uncalibrated perfect-tet integral for one parameter set."""
        crop = float(params.get("CROP_MM", 0.0) or 0.0)
        keep = slice(None)
        if crop > 0:
            lo, hi = self.extent.box(crop, self.margin)
            keep = np.all((self.points >= lo) & (self.points <= hi), axis=1)
        h = np.full(self.n_samples, float(params["H_MAX"]))[keep]
        for name, hnear, plateau, growth in params["FIELDS"]:
            d = self.dists[name][keep]
            np.minimum(h, hnear + growth * np.maximum(0.0, d - plateau), out=h)
        np.clip(h, params["H_MIN"], params["H_MAX"], out=h)
        cell_v = self.grid ** 3
        return float(np.sum(cell_v / (h ** 3 / (6 * np.sqrt(2)))))

    def estimate(self, params):
        """Calibrated prediction for one parameter set."""
        raw = self.raw_tets(params)
        n_tets = raw / RAW_TO_ACTUAL
        likely = RAM_BASE_GB + n_tets * BYTES_PER_TET / 1e9
        return dict(
            n_tets=n_tets,
            ram_gb_lo=likely,
            ram_gb_hi=RAM_MARGIN * likely,
            mesh_seconds=n_tets / TETS_PER_SEC,
            cluster_job_seconds=CLUSTER_JOB_BASE_S + n_tets / CLUSTER_TETS_PER_SEC,
        )


def available_ram_gb():
    """Currently available physical RAM in GB (swap is not a safe budget)."""
    try:
        import psutil
        return psutil.virtual_memory().available / 1e9
    except ImportError:
        try:
            return (os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")) / 1e9
        except (ValueError, OSError, AttributeError):
            return None


def describe(est, ram_gb=None, budget="available"):
    """One short human line, plus a severity the UI can colour on.

    Returns (severity, text) where severity is "ok" | "warn" | "danger".
    Deliberately terse -- this goes in a panel, not a log. `ram_gb` defaults
    to this machine's available RAM; a cluster job passes its allocation and
    budget="HPC allocation".
    """
    ram_gb = available_ram_gb() if ram_gb is None else ram_gb
    n = est["n_tets"]
    if n >= 100e6:
        count = "%.0f M tets" % (n / 1e6)
    elif n >= 1e6:
        count = "%.1f M tets" % (n / 1e6)
    else:
        count = "%.0f k tets" % (n / 1e3)
    lo_gb, hi_gb = est["ram_gb_lo"], est["ram_gb_hi"]
    if hi_gb < 1.0:
        ram = "%.0f\u2013%.0f MB RAM" % (lo_gb * 1000, hi_gb * 1000)
    elif hi_gb < 10.0:
        ram = "%.1f\u2013%.1f GB RAM" % (lo_gb, hi_gb)
    else:
        ram = "%.0f\u2013%.0f GB RAM" % (lo_gb, hi_gb)
    parts = [count, ram]
    # Locally the time is gmsh only, at a workstation calibration
    # (TETS_PER_SEC); the stages after gmsh are not in it. On the cluster it is
    # the whole mesh job, from the completed Pioneer jobs (CLUSTER_* above).
    if budget == "available":
        mins = est["mesh_seconds"] / 60.0
        parts.append("gmsh ~%.0f min" % max(1, round(mins)) if mins < 90 else "gmsh ~%.1f h" % (mins / 60.0))
    elif "cluster_job_seconds" in est:
        mins = est["cluster_job_seconds"] / 60.0
        parts.append("job ~%.0f min" % mins if mins < 90 else "job ~%.1f h" % (mins / 60.0))
    sev = "ok"
    if ram_gb is not None:
        if est["ram_gb_hi"] > 0.8 * ram_gb:
            sev = "danger"
        elif est["ram_gb_hi"] > 0.5 * ram_gb:
            sev = "warn"
    text = " \u00b7 ".join(parts)
    if sev in ("danger", "warn"):
        text += " \u00b7 %s %.0f GB budget (80%% of %.0f GB %s)" % (
            "over" if sev == "danger" else "near", 0.8 * ram_gb, ram_gb, budget)
    return sev, text
