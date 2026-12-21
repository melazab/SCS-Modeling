"""Run with fem/.venv/bin/python: strict sampling of a verified Elmer solution.

No display clamping, nearest-node fill, or silent extrapolation. This process
loads the large mesh once -- for one request, or for a whole batch (--batch) --
and NEURON subsequently needs only the small outputs.
"""
from pathlib import Path
import argparse
import importlib.util
import json
import sys
import numpy as np
from field_adapter import geometry_hash

ROOT = Path(__file__).resolve().parents[2]
FEM = ROOT/'fem/scripts'


def sample(solution, request, output):
    sample_many(solution, [(request, output)])


def sample_many(solution, jobs, margin_mm=2.):
    """jobs: (request, output) paths. The solution loads once; only tets with
    a node within margin_mm of the requested points' bounding box are indexed
    (a 49 M-node cord mesh is otherwise minutes of KD-tree). A point whose
    tet was cropped away finds none and fails below -- never a wrong value."""
    sys.path.insert(0,str(FEM))
    import artifacts
    import case_basis
    solution = Path(solution).resolve()
    if solution.name not in ('solution.npz','solution_bg.npz'):
        raise ValueError('Expected a production solution.npz or solution_bg.npz')
    background = solution.name == 'solution_bg.npz'
    # A per-contact solve, or (solve_cases.json in the run) one field per case.
    expected = lambda: case_basis.expected_signature(str(solution.parent),background)
    signature = expected()
    if not artifacts.valid(str(solution),signature):
        raise ValueError('Solution provenance is stale or incomplete')
    spec = importlib.util.spec_from_file_location('scs_fem_field',FEM/'field.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    requests = []
    for request, output in jobs:
        with np.load(request,allow_pickle=False) as r:
            kind, s, xyz = str(r['kind']),r['s_um'],r['xyz_mm']
            if str(r['units_coords']) != 'mm' or xyz.shape != (len(s),3) or not np.isfinite(xyz).all():
                raise ValueError('Invalid sampling request %s' % request)
            requests.append((kind,s,xyz,json.loads(str(r['trajectory_json'])),output))
    solution_sha256 = artifacts.file_hash(str(solution))
    with np.load(solution,allow_pickle=False) as d:
        if bool(d['background_included']) != background:
            raise ValueError('Background metadata mismatch')
        if not np.isfinite(d['relative_residuals']).all() or np.any(d['relative_residuals'] > float(d['accepted_residual'])):
            raise ValueError('Solution residual acceptance failed')
        nodes, tets = d['nodes'], d['tets']
        points = np.vstack([xyz for _k,_s,xyz,_m,_o in requests])
        lo, hi = points.min(axis=0)-margin_mm, points.max(axis=0)+margin_mm
        near = ((nodes >= lo) & (nodes <= hi)).all(axis=1)
        keep = np.flatnonzero(near[tets].any(axis=1))
        f = module.TetField(nodes,tets[keep],d['phi'])
        all_labels, order = d['label'][keep], d['order']
        results = []
        for r in requests:
            error = Path(str(r[4])+'.error.json')
            error.unlink(missing_ok=True)
            try:
                results.append(_sample_one(f,all_labels,order,*r[:4]))
            except ValueError as exc:
                # In a batch one fibre's failure is recorded for it (no output,
                # so nothing downstream can use it) and the rest go on.
                if len(jobs) == 1:
                    raise
                Path(r[4]).unlink(missing_ok=True)          # never leave an older sample to be used
                error.write_text(json.dumps(dict(output=str(r[4]),error=str(exc))))
                print('FAILED %s: %s' % (Path(r[4]).name,exc),flush=True)
                results.append(None)
        cases = {k:d[k] for k in ('basis','case_names') if k in d.files}
        if expected() != signature or not artifacts.valid(str(solution),signature):
            raise ValueError('Solution changed while sampling')
        for (kind,s,xyz,trajectory_meta,output),sampled in zip(requests,results):
            if sampled is None:
                continue
            phi,tissues,exceptions = sampled
            metadata = dict(solution=str(solution),solution_sha256=solution_sha256,
                            solution_signature=signature,background=background,
                            coordinate_units='mm',potential_units='V/A',
                            interpolation='P1 barycentric; no fill',trajectory=trajectory_meta,
                            tissue_counts={t:tissues.count(t) for t in set(tissues)},
                            label_exceptions=exceptions)
            artifacts.atomic_npz(str(output),phi_V_A=phi,contact_ids=d['contact_ids'],
                s_um=s,xyz_mm=xyz,units_coords='mm',units_phi='V/A',
                geometry_hash=geometry_hash(kind,s,xyz),metadata_json=json.dumps(metadata),**cases)
            if len(jobs) == 1:
                print(json.dumps(metadata,indent=2))
    print('sampled %d requests, %d compartments, from %d of %d tets' % (len(jobs),len(points),len(keep),len(tets)),flush=True)


def _sample_one(f, all_labels, order, kind, s, xyz, trajectory_meta):
    ti,w = f.locate(xyz)
    if np.any(ti < 0):
        bad = np.flatnonzero(ti<0)
        raise ValueError(f'{len(bad)} compartments outside located mesh; first indices {bad[:10].tolist()}')
    phi = np.einsum('cnk,nk->cn',f.values[:,f.tets[ti]],w)
    if not np.isfinite(phi).all():
        raise ValueError('Nonfinite sampled field')
    labels = all_labels[ti]
    tissues = [str(order[i]) if i >= 0 else 'background' for i in labels]
    allowed = trajectory_meta.get('allowed_tissues')
    offending = [i for i,t in enumerate(tissues) if allowed and t not in allowed]
    # A tissue label is a provenance check on WHERE the axon sits; it is not an
    # input to the field. phi is P1-interpolated from node values that a
    # mislabelled tet shares with its neighbours, so tolerating a declared,
    # counted handful of isolated boundary slivers changes no sampled number.
    # The allowance must be declared per trajectory and is never open-ended:
    # every offending compartment is recorded here for audit.
    budget = int(trajectory_meta.get('max_label_exceptions',0))
    if offending and len(offending) > budget:
        raise ValueError(f'Trajectory crosses unexpected tissues: {set(tissues)-set(allowed)} '
                         f'in {len(offending)} compartments (declared allowance {budget})')
    exceptions = [dict(index=int(i),mesh_label=tissues[i],
                       xyz_mm=[float(c) for c in xyz[i]]) for i in offending]
    return phi,tissues,exceptions


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('solution')
    p.add_argument('request',nargs='?');p.add_argument('output',nargs='?')
    p.add_argument('--batch',help='JSON list of [request, output] pairs, sampled in one load')
    a=p.parse_args()
    if a.batch:
        sample_many(a.solution,json.loads(Path(a.batch).read_text()))
    elif a.request and a.output:
        sample(a.solution,a.request,a.output)
    else:
        p.error('give request and output, or --batch')
