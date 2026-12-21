"""Per-tract recruitment for one lead set: pilot fibers x fiber types x pulse
protocols x montages.

  plan   RUN OUT  (NEURON venv) a window of each fiber centered on the bipoles,
                  compartment positions per fiber type -> OUT/requests, OUT/plan.json
  sample          (fem venv) sample_fem.py RUN/<solution> --batch OUT/sample_batch.json
  run    OUT      (NEURON venv) one threshold per case, one process each; resumable
  report OUT      recruitment per montage, tract, type and protocol; checks; RADO comparison

A montage is the set of leads driven together, each with +1 on its anode and -1
on its cathode (lead-local contact numbers), so amplitudes are per lead. One lead
gives the montage 'single'; a pair gives 'l', 'r' and 'lr' (both at once), the
sides taken from the geometry. Every montage uses the same fiber windows, so
they differ only in the field, and the report adds 'l|r': Dura et al. 2022's two
separate programs, a fiber either lead recruits on its own.

run and report read everything from OUT/plan.json, never from defaults, so a
resumed run cannot mix settings. hpc/recruit.sbatch runs the four in order.
"""
from pathlib import Path
import argparse
import json
import re
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIBRES = ROOT / 'fem/out/atlas/fibers/pilot_margin'     # 0.1 mm inside white matter (place_fibers.py)
MIDLINE_X = 56.60       # mm; +x is the patient's left (src/freecad/lead_defaults.yaml)

# Dorsal columns as MRG A-beta at RADO's five diameters (Khadka 2020 fig. 2);
# spinothalamic as the A-delta and C representatives.
TYPES = {'dc': [('abeta', d) for d in (5.7, 7.3, 8.7, 10.0, 11.5)],
         'st': [('adelta', 3.), ('c', .8)],
         'dr': [('abeta', 15.)],                 # dorsal root (src/atlas/place_root_fibers.py)
         'vr': [('abeta', 16.)]}                 # ventral root
# Root fibres end at the DRG or the spinal nerve's cut end: each runs its whole
# length (sealed ends), not a window around the lead.
ROOT_TRACTS = ('dr', 'vr')
# RADO's published DC thresholds for the same E3 source / E5 sink bipole, mA.
RADO_MIN = {5.7: 3.23, 11.5: 1.0}           # 11.5 um: "below 1 mA" (an upper bound)
RADO_MAX = {5.7: 51.9, 7.3: 21.3, 8.7: 17.3, 10.0: 12.7, 11.5: 9.9}
GOOD = ('bracketed', 'no_activation_within_range')


def fibres(directory=FIBRES):
    out = []
    dirs = directory if isinstance(directory, (list, tuple)) else [directory]
    for path in sorted(p for d in dirs for p in Path(d).glob('*_[0-9][0-9].json')):
        d = json.loads(path.read_text())
        if d.get('units') != 'mm':
            raise ValueError('%s: fibre units must be mm' % path)
        p = np.asarray(d['points'], float)
        p = p[np.r_[True, np.linalg.norm(np.diff(p, axis=0), axis=1) > 0]]   # repeated points
        out.append(dict(d, points=p))
    return out


def contact_centers(run_dir):
    """{(lead, lead-local contact): (solver id, centre in mm)}. The run's lead/
    folder names each contact STL by its solver id; contact_map.json says which
    lead and lead-local contact that id is."""
    sys.path.insert(0, str(ROOT / 'fem/scripts'))
    from stlio import read_stl
    lead = Path(run_dir) / 'lead'
    out = {}
    for sid, (n, local) in json.loads((lead / 'contact_map.json').read_text()).items():
        v, _ = read_stl(lead / ('SCS Lead Electrode %d.stl' % int(sid)))
        out[int(n), int(local)] = (int(sid), (v.min(axis=0) + v.max(axis=0)) / 2)
    return out


def montages(centers, anode, cathode, spec=None):
    """{name: dict(leads, weights)}: each driven lead carries +1 on its anode and
    -1 on its cathode (solver ids in weights). spec {name: [lead, ...]} or None:
    'single' for one lead; 'l', 'r', 'lr' for a pair, left being +x."""
    leads = sorted({n for n, _ in centers})
    for n in leads:
        if (n, anode) not in centers or (n, cathode) not in centers:
            raise ValueError('lead %d has no contact %d or %d' % (n, anode, cathode))
    if spec is None:
        if len(leads) == 1:
            spec = {'single': leads}
        elif len(leads) == 2:
            x = {n: (centers[n, anode][1][0] + centers[n, cathode][1][0]) / 2 for n in leads}
            left, right = max(leads, key=x.get), min(leads, key=x.get)
            if not x[left] > MIDLINE_X > x[right]:
                raise ValueError('a pair needs one lead on each side of the midline x = %.2f; '
                                 'bipole x %s' % (MIDLINE_X, {n: round(float(v), 2) for n, v in x.items()}))
            spec = {'l': [left], 'r': [right], 'lr': leads}
        else:
            raise ValueError('%d leads: name the montages (--montage NAME=LEAD,LEAD)' % len(leads))
    out = {}
    for name, driven in spec.items():
        if not re.fullmatch(r'[A-Za-z0-9]+', name):
            raise ValueError('montage name %r: letters and digits only' % name)
        if not driven or set(driven) - set(leads) or len(set(driven)) != len(driven):
            raise ValueError('montage %s drives leads %s; this set has %s' % (name, driven, leads))
        weights = {}
        for n in sorted(driven):
            weights[centers[n, anode][0]] = 1.
            weights[centers[n, cathode][0]] = -1.
        out[name] = dict(leads=sorted(driven), weights=weights)
    return out


def bipole_centre(centers, anode, cathode, leads=None):
    """Mean of the anode and cathode centers of the driven leads (every lead if
    leads is None): one window per fiber for all montages of the set. A lead no
    montage drives does not move the window (a three-lead set run one bipole at a time)."""
    return np.mean([c for (n, k), (_, c) in sorted(centers.items())
                    if k in (anode, cathode) and (leads is None or n in leads)], axis=0)


def parse_types(items, dc_diameters):
    """['st=abeta:8.7', 'dc=abeta:12.8,abeta:10'] -> TYPES with those tracts
    replaced. 'abeta' is the MRG double cable (any MRG table diameter)."""
    types = dict(TYPES, dc=[('abeta', d) for d in dc_diameters])
    for item in items or ():
        tract, _, spec = item.partition('=')
        if tract not in TYPES or not spec:
            raise ValueError('--types takes TRACT=KIND:DIAM[,KIND:DIAM...] with TRACT in %s, not %r' % (sorted(TYPES), item))
        types[tract] = [(k, float(d)) for k, _, d in (x.partition(':') for x in spec.split(','))]
    return types


def window(points, centre, length_mm):
    """The length_mm stretch of a fibre centred on its point closest to centre."""
    seg = np.diff(points, axis=0)
    arc = np.r_[0, np.cumsum(np.linalg.norm(seg, axis=1))]
    t = np.clip(((centre - points[:-1]) * seg).sum(1) / (seg * seg).sum(1), 0, 1)
    nearest = points[:-1] + t[:, None] * seg
    i = int(np.argmin(np.linalg.norm(nearest - centre, axis=1)))
    s0 = arc[i] + t[i] * np.linalg.norm(seg[i])
    a, b = s0 - length_mm / 2, s0 + length_mm / 2
    if a < 0 or b > arc[-1]:
        raise ValueError('fibre too short for a %.0f mm window around the lead' % length_mm)
    at = lambda s: np.array([np.interp(s, arc, points[:, k]) for k in range(3)])
    inner = (arc > a + 1e-6) & (arc < b - 1e-6)
    return np.vstack([at(a), points[inner], at(b)]), float(np.linalg.norm(nearest[i] - centre)), (a, b)


def whole(points, centre):
    """A fibre used whole: (points, distance of its nearest point to centre, (0, arc length))."""
    seg = np.diff(points, axis=0)
    arc = np.r_[0, np.cumsum(np.linalg.norm(seg, axis=1))]
    t = np.clip(((centre - points[:-1]) * seg).sum(1) / (seg * seg).sum(1), 0, 1)
    nearest = points[:-1] + t[:, None] * seg
    return points, float(np.linalg.norm(nearest - centre, axis=1).min()), (0., float(arc[-1]))


def parse_montages(items):
    """['l=1', 'lr=1,2'] -> {'l': [1], 'lr': [1, 2]}; None for the default."""
    if not items:
        return None
    out = {}
    for item in items:
        name, _, leads = item.partition('=')
        if not leads or name in out:
            raise ValueError('--montage takes NAME=LEAD[,LEAD...] once per name, not %r' % item)
        out[name] = [int(n) for n in leads.split(',')]
    return out


PROTOCOLS = lambda args: {
    'panel': dict(pulse=dict(width_ms=args.width_us / 1000, gap_ms=args.gap_us / 1000), last=None,
                  tracts=['dc', 'st', 'dr', 'vr'], what='one symmetric biphasic pulse (the Potential Visualizer\'s)'),
    'rado': dict(pulse=dict(width_ms=.3, gap_ms=0., count=3, rate_hz=50., recharge_ms=6.), last=[1, 2],
                 tracts=['dc'], what='Khadka 2020: 3 pulses, 50 Hz, 300 us, 6 ms passive discharge '
                                     '(rectangular, same charge); spikes on both of the last two'),
}


def plan(args):
    from axons import Axon
    from field_adapter import trajectory_positions
    run_dir, out = Path(args.run_dir).resolve(), Path(args.out).resolve()
    if args.solution not in ('solution.npz', 'solution_bg.npz'):
        raise ValueError('--solution is solution.npz or solution_bg.npz')
    every = PROTOCOLS(args)
    if not args.protocols or set(args.protocols) - set(every):
        raise ValueError('--protocols from %s' % sorted(every))
    protocols = {k: v for k, v in every.items() if k in args.protocols}
    (out / 'requests').mkdir(parents=True, exist_ok=True)
    (out / 'samples').mkdir(exist_ok=True)
    anode, cathode = args.contacts
    centers = contact_centers(run_dir)
    montage = montages(centers, anode, cathode, parse_montages(args.montage))
    centre = bipole_centre(centers, anode, cathode, sorted({n for v in montage.values() for n in v['leads']}))
    fibre_list = [f for f in fibres(args.fibres) if f['tract'] in args.tracts]
    types = parse_types(args.types, args.dc_diameters)
    dist = {f['name']: whole(f['points'], centre)[1] if f['tract'] in ROOT_TRACTS
            else window(f['points'], centre, args.length_mm)[1] for f in fibre_list}
    # Convergence checks on the fibre of each tract nearest the bipole.
    checks = [min((f for f in fibre_list if f['tract'] == t), key=lambda f: dist[f['name']])['name']
              for t in args.tracts]
    geometries = []
    for f in fibre_list:
        root = f['tract'] in ROOT_TRACTS
        # a root's axon is its whole fibre, from the cord: MRG rounds a length up to
        # whole internodes (under 1.5 mm at 16 um), so ask for 2 mm less than the fibre
        length = np.floor(10 * (whole(f['points'], centre)[2][1] - 2.)) / 10 if root else args.length_mm
        for kind, d in types[f['tract']]:
            geometries.append(dict(fibre=f['name'], kind=kind, diameter_um=d,
                                   length_mm=float(length), refinement=args.refinement, variant='base'))
            if f['name'] in checks:
                if args.refinement == 1:            # 2 is the finest the axon models offer
                    geometries.append(dict(geometries[-1], refinement=2, variant='ref2'))
                if not root:
                    geometries.append(dict(geometries[-1], refinement=args.refinement, length_mm=1.5 * args.length_mm,
                                           variant='len%d' % (1.5 * args.length_mm)))
    by_name = {f['name']: f for f in fibre_list}
    axons, batch = {}, []
    for g in geometries:
        g['name'] = '%s__%s%g__%s' % (g['fibre'], g['kind'], g['diameter_um'], g['variant'])
        key = (g['kind'], g['diameter_um'], g['length_mm'], g['refinement'])
        if key not in axons:
            axon = Axon(g['kind'], key[2] * 1000, key[3], 37., key[1])
            axons[key] = (axon.s_um.copy(), axon.length_um)
            axon.close()
        s_um, length_um = axons[key]
        f = by_name[g['fibre']]
        points, distance, span = (whole(f['points'], centre) if f['tract'] in ROOT_TRACTS
                                  else window(f['points'], centre, length_um / 1000))
        xyz = trajectory_positions(points, s_um)
        # The same rule for every lead: no compartment in another tissue's elements
        # (the fibers keep a margin inside white matter for it).
        meta = dict(name=g['name'], fibre=f['name'], tract=f['tract'], side=f['side'],
                    allowed_tissues=f['allowed_tissues'], max_label_exceptions=0,
                    window_arc_mm=list(span), bipole_centre_mm=centre.tolist(), distance_mm=distance)
        request, sample = out / 'requests' / (g['name'] + '.npz'), out / 'samples' / (g['name'] + '.npz')
        np.savez_compressed(request, kind=g['kind'], s_um=s_um, xyz_mm=xyz, units_coords='mm',
                            trajectory_json=json.dumps(meta))
        g.update(tract=f['tract'], side=f['side'], level=f.get('level'), distance_mm=distance, request=str(request), sample=str(sample))
        batch.append([str(request), str(sample)])
    cases, first = [], next(iter(montage))
    for m in montage:
        for g in geometries:
            for p, spec in protocols.items():
                if g['tract'] in spec['tracts'] and (g['variant'] == 'base' or p == 'panel'):
                    cases.append(dict(name='%s__%s__%s' % (m, g['name'], p), montage=m, geometry=g['name'],
                                      protocol=p, dt_ms=args.dt_ms))
            if g['variant'] == 'base' and g['fibre'] in checks and 'panel' in protocols:
                cases.append(dict(name='%s__%s__panel__dt2' % (m, g['name']), montage=m, geometry=g['name'],
                                  protocol='panel', dt_ms=args.dt_ms / 2))
                # A gauge shift does not depend on the montage: once per set.
                if m == first and (g['fibre'] == checks[0] or g['kind'] != 'abeta'):
                    cases.append(dict(name='%s__%s__uniform' % (m, g['name']), montage=m, geometry=g['name'],
                                      protocol='panel', dt_ms=args.dt_ms, control='uniform'))
    (out / 'sample_batch.json').write_text(json.dumps(batch))
    (out / 'plan.json').write_text(json.dumps(dict(
        run_dir=str(run_dir), solution=str(run_dir / args.solution), contacts=[anode, cathode],
        montages={m: dict(leads=v['leads'], weights={str(k): w for k, w in v['weights'].items()})
                  for m, v in montage.items()},
        amplitude='per lead: each driven lead carries the amplitude on its anode and cathode',
        cathode_mm={m: np.mean([centers[n, cathode][1] for n in v['leads']], axis=0).tolist()
                    for m, v in montage.items()},
        refinement=args.refinement,
        bipole_centre_mm=centre.tolist(), types={t: types[t] for t in args.tracts}, protocols=protocols, max_mA=args.max_mA, dt_ms=args.dt_ms,
        report=dict(ceiling_mA=args.ceiling_mA, dura_factor=args.dura_factor),
        checks=checks, geometries=geometries, cases=cases, temperature_C=37.), indent=1))
    print('plan: %d fibres, %d geometries, %d montages %s, %d cases; checks on %s; field %s' % (
        len(fibre_list), len(geometries), len(montage), {m: v['leads'] for m, v in montage.items()},
        len(cases), checks, args.solution))


def case_worker(out, case):
    """One threshold, in its own process (NEURON state is global)."""
    from axons import Axon
    from field_adapter import load_transfer
    from simulation import threshold, fires_on, trial
    from stimulation import Pulse
    import neuron
    out = Path(out)
    p = json.loads((out / 'plan.json').read_text())
    g = next(x for x in p['geometries'] if x['name'] == case['geometry'])
    record = dict(case, fibre=g['fibre'], tract=g['tract'], side=g['side'], kind=g['kind'],
                  diameter_um=g['diameter_um'], variant=g['variant'], distance_mm=g['distance_mm'],
                  length_mm=g['length_mm'], refinement=g['refinement'], neuron_version=neuron.__version__)
    error = Path(g['sample'] + '.error.json')
    if error.exists():
        return dict(record, status='sample_failed', error=json.loads(error.read_text()))
    t0 = time.time()
    axon = Axon(g['kind'], g['length_mm'] * 1000, g['refinement'], p['temperature_C'], g['diameter_um'])
    try:
        with np.load(g['request']) as r:
            xyz = r['xyz_mm']
        weights = {int(k): v for k, v in p['montages'][case['montage']]['weights'].items()}
        transfer, meta = load_transfer(g['sample'], g['kind'], axon.s_um, xyz, weights)
        spec = p['protocols'][case['protocol']]
        pulse = Pulse(**spec['pulse'])
        record.update(compartments=len(axon.s_um), tissue_counts=meta['tissue_counts'],
                      label_exceptions=len(meta['label_exceptions']), pulse=spec['pulse'])
        if case.get('control') == 'uniform':
            # A uniform potential is a gauge shift; it must change nothing.
            base = trial(axon, transfer, 0, pulse, case['dt_ms'])
            uniform = trial(axon, np.full(len(axon.s_um), 1000.), 1., pulse, case['dt_ms'])
            err = float(np.max(np.abs(uniform['v_mV'] - base['v_mV'])))
            ok = not base['activated'] and not uniform['activated'] and err <= 1e-4
            return dict(record, status='ok' if ok else 'control_failed', uniform_error_mV=err,
                        elapsed_s=time.time() - t0)
        criterion = fires_on(pulse, spec['last']) if spec['last'] else None
        summary, _ = threshold(axon, transfer, pulse, case['dt_ms'], p['max_mA'], criterion=criterion)
        if summary['status'] == 'bracketed' and p.get('cathode_mm') is not None:
            summary['initiation'] = initiation(axon, transfer, summary['threshold_mA'], pulse, case['dt_ms'],
                                               xyz, np.asarray(p['cathode_mm'][case['montage']]))
        return dict(record, **summary, elapsed_s=time.time() - t0)
    finally:
        axon.close()


def initiation(axon, transfer, amplitude_mA, pulse, dt_ms, xyz_mm, cathode_mm):
    """Where the spike starts at amplitude_mA: the node of Ranvier (every
    compartment for an unmyelinated axon) that crosses 0 mV first. Returns its
    arc position along the fibre, its distance to the nearer fibre end (a small
    one is excitation at a cut end) and to the cathode."""
    from simulation import crossings, trial
    every = axon.node_positions if len(axon.nodes) else axon.s_um
    original = axon.recording_sites
    axon.recording_sites = lambda _fractions: original(tuple(every / axon.length_um))
    try:
        result = trial(axon, transfer, amplitude_mA, pulse, dt_ms)
    finally:
        axon.recording_sites = original
    first = [(c[0], k) for k, c in enumerate(crossings(result['t_ms'], row, pulse.start_ms)
                                             for row in result['v_mV']) if c.size]
    if not first:
        return None
    t, k = min(first)
    s = float(result['s_um'][k])
    xyz = np.array([np.interp(s, axon.s_um, xyz_mm[:, d]) for d in range(3)])
    return dict(site_s_mm=round(s / 1000, 3), site_from_end_mm=round(min(s, axon.length_um - s) / 1000, 3),
                site_xyz_mm=np.round(xyz, 3).tolist(), site_to_cathode_mm=round(float(np.linalg.norm(xyz - cathode_mm)), 3),
                site_time_ms=round(float(t), 4), fibre_length_mm=round(axon.length_um / 1000, 3))


def _run_one(out, case):
    try:
        result = case_worker(out, case)
    except Exception as exc:                    # recorded, never a threshold
        result = dict(case, status='error', error='%s: %s' % (type(exc).__name__, exc))
    path = Path(out) / 'results' / (case['name'] + '.json')
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(result, indent=1))
    tmp.replace(path)
    return result


def run(args):
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from multiprocessing import get_context
    out = Path(args.out).resolve()
    (out / 'results').mkdir(exist_ok=True)
    cases = json.loads((out / 'plan.json').read_text())['cases']
    todo = [c for c in cases if not (out / 'results' / (c['name'] + '.json')).exists()]
    if args.only:
        todo = [c for c in todo if any(s in c['name'] for s in args.only)]
    # Slow types first so the pool's tail is short.
    todo.sort(key=lambda c: ('__c0.8' not in c['name'], 'rado' not in c['name'], '__adelta' not in c['name']))
    print('run: %d of %d cases to do on %d processes' % (len(todo), len(cases), args.jobs), flush=True)
    t0, done = time.time(), 0
    with ProcessPoolExecutor(args.jobs, mp_context=get_context('spawn'), max_tasks_per_child=1) as pool:
        for future in as_completed([pool.submit(_run_one, str(out), c) for c in todo]):
            r = future.result()
            done += 1
            print('%4d/%d %-66s %-26s %s  (%.0f s)' % (done, len(todo), r['name'], r.get('status'),
                  '' if r.get('threshold_mA') is None else '%.3f mA' % r['threshold_mA'],
                  r.get('elapsed_s', 0)), flush=True)
    print('run: %.1f min' % ((time.time() - t0) / 60))


def tabulate(p, res):
    """{(montage, protocol, tract, kind, diameter): {fiber: entry}} for the base
    cases, plus 'l|r' when the plan has 'l' and 'r'. entry: th (mA or None),
    status, side, and parts [(montage, th)] -- the thresholds it stands for."""
    geo = {g['name']: g for g in p['geometries']}
    table = {}
    for c in p['cases']:
        g = geo[c['geometry']]
        if g['variant'] != 'base' or c.get('control') or c['dt_ms'] != p['dt_ms']:
            continue
        r = res.get(c['name'], dict(status='missing'))
        th = r.get('threshold_mA') if r['status'] in GOOD else None
        table.setdefault((c['montage'], c['protocol'], g['tract'], g['kind'], g['diameter_um']), {})[g['fibre']] = \
            dict(th=th, status=r['status'], side=g['side'], parts=[(c['montage'], th)])
    if 'l' in p['montages'] and 'r' in p['montages']:
        for key in [k for k in table if k[0] == 'l']:
            right = table.get(('r',) + key[1:], {})
            union = {}
            for fiber, a in table[key].items():
                b = right.get(fiber, dict(th=None, status='missing', side=a['side'], parts=[('r', None)]))
                ths = [t for t in (a['th'], b['th']) if t is not None]
                bad = [x['status'] for x in (a, b) if x['status'] not in GOOD]
                union[fiber] = dict(th=min(ths) if ths else None, status=bad[0] if bad else 'bracketed',
                                    side=a['side'], parts=a['parts'] + b['parts'])
            table[('l|r',) + key[1:]] = union
    return table


def perception(table):
    """{(montage, protocol): lowest threshold of any fiber}: what is felt first
    (Dura's lower of PTDC and PTDR). None when nothing fires."""
    out = {}
    for (m, proto, *_), entries in table.items():
        if m == 'l|r':                  # each part keeps its own (see recruited)
            continue
        ths = [v['th'] for v in entries.values() if v['th'] is not None]
        if out.get((m, proto)) is not None:
            ths.append(out[m, proto])
        out[m, proto] = min(ths) if ths else None
    return out


def recruited(entry, protocol, mA=None, pt=None, factor=None):
    """At a fixed per-lead amplitude mA, or (mA None) at factor x each part's
    own perception threshold: Dura's union takes each program at its own."""
    for m, th in entry['parts']:
        level = mA if mA is not None else (factor * pt[m, protocol] if pt.get((m, protocol)) else None)
        if th is not None and level is not None and th <= level:
            return True
    return False


def report(args):
    out = Path(args.out).resolve()
    p = json.loads((out / 'plan.json').read_text())
    geo = {g['name']: g for g in p['geometries']}
    res = {}
    for f in (out / 'results').glob('*.json'):
        r = json.loads(f.read_text())
        res[r['name']] = r
    def result(c):                       # every planned case counts, done or not
        return res.get(c['name'], dict(status='missing'))
    ceiling, factor = p['report']['ceiling_mA'], p['report']['dura_factor']
    table = tabulate(p, res)
    pt = perception(table)
    grid = np.geomspace(.1, p['max_mA'], 200)
    order = list(p['montages']) + (['l|r'] if any(k[0] == 'l|r' for k in table) else [])
    rows, curves = [], {}
    for key in sorted(table, key=lambda k: (order.index(k[0]),) + k[1:]):
        m, proto = key[0], key[1]
        entries = table[key]
        th = np.array([v['th'] for v in entries.values() if v['th'] is not None])
        n = len(entries)
        curves['%s %s %s %s %g um' % key] = (np.searchsorted(np.sort(th), grid, side='right') / n).tolist()
        side = lambda hit: {s: sum(1 for v in entries.values() if v['side'] == s and hit(v)) for s in ('left', 'right')}
        rows.append(dict(montage=m, protocol=proto, tract=key[2], kind=key[3], diameter_um=key[4], fibres=n,
                         activated=int(th.size),
                         failed=[f for f, v in entries.items() if v['status'] not in GOOD],
                         min_mA=float(th.min()) if th.size else None,
                         median_mA=float(np.median(th)) if th.size else None,
                         max_mA=float(th.max()) if th.size else None,
                         within_ceiling=side(lambda v: recruited(v, proto, mA=ceiling)),
                         at_dura=side(lambda v: recruited(v, proto, pt=pt, factor=factor))))
    checks = []
    for c in p['cases']:
        g, r = geo[c['geometry']], result(c)
        if g['variant'] == 'base' and not c.get('control') and c['dt_ms'] == p['dt_ms']:
            continue
        if c.get('control'):
            checks.append(dict(name=c['name'], status=r['status'], uniform_error_mV=r.get('uniform_error_mV')))
            continue
        ref = next(x for x in p['cases'] if x['montage'] == c['montage'] and x['protocol'] == c['protocol']
                   and not x.get('control') and x['dt_ms'] == p['dt_ms'] and geo[x['geometry']]['variant'] == 'base'
                   and all(geo[x['geometry']][k] == g[k] for k in ('fibre', 'kind', 'diameter_um')))
        a, b = r.get('threshold_mA'), result(ref).get('threshold_mA')
        checks.append(dict(name=c['name'], status=r['status'], change=a / b - 1 if a and b else None))
    rado = [dict(montage=row['montage'], diameter_um=row['diameter_um'], ours_min_mA=row['min_mA'],
                 ours_max_mA=row['max_mA'], rado_min_mA=RADO_MIN.get(row['diameter_um']),
                 rado_max_mA=RADO_MAX.get(row['diameter_um']))
            for row in rows if row['protocol'] == 'rado' and row['montage'] != 'l|r']
    summary = dict(plan=dict(run_dir=p['run_dir'], solution=p['solution'], contacts=p['contacts'],
                             montages=p['montages'], amplitude=p['amplitude'], protocols=p['protocols'],
                             report=p['report'], checks=p['checks']),
                   perception_mA={'%s %s' % k: v for k, v in pt.items()},
                   groups=rows, checks=checks, rado=rado, grid_mA=grid.tolist(), recruitment=curves)
    (out / 'report.json').write_text(json.dumps(summary, indent=1))
    mA = lambda v: '-' if v is None else '%.2f' % v
    lines = ['per-lead amplitude; "<=%g mA" and "at %.1fx PT" count left/right fibers' % (ceiling, factor)]
    lines += ['first fiber (PT): ' + ', '.join('%s %s %s mA' % (k[0], k[1], mA(v)) for k, v in pt.items())]
    lines += ['%-6s %-6s %-3s %-7s %5s um  %3d/%-3d activated  min %s  median %s  max %s mA  '
              '<=%g mA L%d R%d  at %.1fx PT L%d R%d%s' % (
              r['montage'], r['protocol'], r['tract'], r['kind'], r['diameter_um'], r['activated'], r['fibres'],
              mA(r['min_mA']), mA(r['median_mA']), mA(r['max_mA']),
              ceiling, r['within_ceiling']['left'], r['within_ceiling']['right'],
              factor, r['at_dura']['left'], r['at_dura']['right'],
              '  FAILED %d' % len(r['failed']) if r['failed'] else '') for r in rows]
    for c in checks:
        if 'uniform_error_mV' in c:
            lines.append('check %-70s %s, %s mV' % (c['name'], c['status'], c['uniform_error_mV']))
        else:
            lines.append('check %-70s %s' % (c['name'], c['status'] if c['change'] is None
                                             else '%+.1f %% vs base' % (100 * c['change'])))
    lines += ['RADO %-6s %4.1f um: ours %s-%s mA; paper min %s, max %s mA' % (
              r['montage'], r['diameter_um'], mA(r['ours_min_mA']), mA(r['ours_max_mA']),
              r['rado_min_mA'], r['rado_max_mA']) for r in rado]
    (out / 'report.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    protos = list(p['protocols'])
    fig, axes = plt.subplots(len(protos), len(order), figsize=(4.2 * len(order), 3.8 * len(protos)),
                             sharex=True, sharey=True, squeeze=False)
    for i, protocol in enumerate(protos):
        for j, m in enumerate(order):
            ax = axes[i, j]
            for label, frac in curves.items():
                if label.startswith('%s %s ' % (m, protocol)):
                    ax.semilogx(grid, 100 * np.array(frac), label=label[len(m) + len(protocol) + 2:])
            ax.axvline(ceiling, color='0.5', lw=1, ls='--')
            ax.set_title('%s: %s' % (m, p['protocols'][protocol]['what']), fontsize=8)
            ax.grid(alpha=.3)
            if i == len(protos) - 1:
                ax.set_xlabel('per-lead current (mA)')
            if j == 0:
                ax.set_ylabel('fibers recruited (%)')
            if ax.lines:
                ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(out / 'recruitment.png', dpi=150)


def parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='stage', required=True)
    a = sub.add_parser('plan')
    a.add_argument('run_dir'); a.add_argument('out')
    a.add_argument('--fibres', nargs='+', default=[str(FIBRES)], help='one or more fibre folders')
    a.add_argument('--solution', default='solution_bg.npz',
                   help='solution_bg.npz (surrounding tissue, the default) or solution.npz')
    a.add_argument('--contacts', type=int, nargs=2, default=[3, 5],
                   help='anode and cathode, lead-local numbers, on every driven lead')
    a.add_argument('--montage', action='append',
                   help='NAME=LEAD[,LEAD...], repeatable; default single, or l/r/lr for a pair')
    a.add_argument('--protocols', nargs='+', default=['panel'], help='panel and/or rado')
    a.add_argument('--tracts', nargs='+', default=['dc', 'st'], choices=sorted(TYPES))
    a.add_argument('--dc-diameters', type=float, nargs='+', default=[d for _k, d in TYPES['dc']],
                   help='dorsal-column A-beta diameters, um (MRG rows: 5.7-16)')
    a.add_argument('--types', action='append',
                   help='TRACT=KIND:DIAM[,KIND:DIAM...], repeatable; replaces that tract\'s fiber types '
                        '(e.g. st=abeta:8.7 for MRG spinothalamic fibers)')
    a.add_argument('--length-mm', type=float, default=40.)
    a.add_argument('--refinement', type=int, choices=(1, 2), default=1,
                   help='compartments per axon segment for every fiber; 2 is the finer setting')
    a.add_argument('--width-us', type=float, default=220.)
    a.add_argument('--gap-us', type=float, default=0.)
    a.add_argument('--dt-ms', type=float, default=.005)
    a.add_argument('--max-mA', type=float, default=100.)
    a.add_argument('--ceiling-mA', type=float, default=10., help='report: recruited at or below this')
    a.add_argument('--dura-factor', type=float, default=1.4, help='report: recruited at this x the first threshold')
    a = sub.add_parser('run')
    a.add_argument('out'); a.add_argument('--jobs', type=int, default=1)
    a.add_argument('--only', nargs='*', help='only cases whose name contains one of these')
    a = sub.add_parser('report')
    a.add_argument('out')
    return ap


if __name__ == '__main__':
    args = parser().parse_args()
    dict(plan=plan, run=run, report=report)[args.stage](args)
