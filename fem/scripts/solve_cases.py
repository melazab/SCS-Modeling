"""Solve chosen current patterns (cases) on a mesh, one Elmer run per case.

CLI: solve_cases.py <run_dir> --lead-dir <run_dir>/lead [--background] [--cpus N] [--memory-gb G]
     solve_cases.py <run_dir> --write-bipoles ANODE CATHODE

The second form writes <run_dir>/solve_cases.json with one case per lead
(+1 A on contact ANODE, -1 A on contact CATHODE, lead-local numbers); the first
solves the cases it lists (case_basis.py has the format).

A per-contact solve (solve_lead.py) runs Elmer once per contact, 8 per lead. A
case is one run for a whole current pattern. The Laplace equation is linear,
so a bipole case equals phi_3 - phi_5 of the per-contact solve to solver
tolerance, and any montage that combines the cases (one lead, the other, both)
is free. A montage outside their span needs another case; each case has its
own Elmer directory, so adding one later solves only that one on the same mesh.

Everything but the sources is elmer_backend's own code, run unchanged:
elmer_backend.solve() classifies the mesh, fills enclosed pockets, drops
islands and assigns fibre directions, then calls its solve_prepared(), which
this module stands in for during the call. Sources: each contact in a case
carries its current uniformly through its volume; any net current returns
uniformly over the outer boundary (a bipole has none, so the boundary is then
insulating); the same node is pinned to 0 V. Every field passes the same
independent residual and pin-current check as a per-contact solve.

The solution is published as solution[_bg].npz with phi (cases, nodes),
basis (cases, contacts), contact_ids and case_names, under
case_basis.case_signature(). Tools that know only per-contact solutions check
the standard signature and so refuse it rather than misread it.
"""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import shutil
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import artifacts
import case_basis
import config as C
import elmer_backend as E
import fibres
from element_batches import elements, action
from mesh_faces import face_neighbours
from solve_resources import Resources


def case_sif(order, labels, sigma, weights, volumes, return_area, pin, fibre=None, tags=None):
    """elmer_backend.sif() with one Body Force per contact in the case.
    For a single +1 A contact it is that function's text exactly
    (test_solve_cases checks), so the solver settings cannot drift apart."""
    if tags is None:
        tags = E.element_tags(labels, order, None if fibre is None else fibre[0])
    active = [c for c in sorted(weights) if weights[c] != 0]
    force = {c: k + 1 for k, c in enumerate(active)}
    bodies = []
    for tag, first in zip(*np.unique(tags, return_index=True)):
        label = int(labels[first])
        name = order[label] if label >= 0 else 'background'
        if fibre is not None and fibre[0][first] >= 0:
            tensor = fibres.tensor(float(sigma[first]), fibre[1][fibre[0][first]])
            cond = 'Electric Conductivity(3,3) = Real ' + ' '.join('%.17g' % v for v in tensor.ravel())
        else:
            cond = 'Electric Conductivity = %.17g' % float(sigma[first])
        hit = [c for c in active if name == 'contact%d' % c]
        bodyforce = '\n  Body Force = %d' % force[hit[0]] if hit else ''
        bodies.append('Body %d\n  Target Bodies(1) = %d\n  Equation = 1\n  Material = %d%s\nEnd\n'
                      'Material %d\n  %s\nEnd\n' %
                      (tag, tag, tag, bodyforce, tag, cond))
    forces = ''.join('Body Force %d\n  Current Source = %.17g\nEnd\n' % (force[c], weights[c] / volumes[c])
                     for c in active)
    net = sum(weights[c] for c in active)
    return '''Header
  CHECK KEYWORDS Warn
  Mesh DB "." "mesh"
  Results Directory "results"
End
Simulation
  Max Output Level = 5
  Coordinate System = Cartesian 3D
  Simulation Type = Steady State
  Steady State Max Iterations = 1
  Output Intervals = 1
  Post File = "field.vtu"
End
Equation 1
  Active Solvers(1) = 1
End
Solver 1
  Equation = Stat Current Solver
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = Potential
  Variable DOFs = 1
  Calculate Volume Current = False
  Calculate Joule Heating = False
  Linear System Solver = Iterative
  Linear System Use Hypre = True
  Linear System Iterative Method = CG
  Linear System Symmetric = True
  Linear System Preconditioning = BoomerAMG
  BoomerAMG Coarsen Type = 10
  BoomerAMG Interpolation Type = 6
  BoomerAMG Relax Type = 6
  BoomerAMG Strong Threshold = 0.5
  Linear System Max Iterations = 4000
  Linear System Convergence Tolerance = 1.0e-11
  Linear System Abort Not Converged = True
  Linear System Residual Output = 100
  Steady State Convergence Tolerance = 1.0e-8
End
%sBoundary Condition 1
  Target Boundaries(1) = 1
  Current Density BC = True
  Current Density = %.17g
End
Boundary Condition 2
  Target Boundaries(1) = 2
  Potential = 0.0
End
%s
''' % (forces, -net / return_area + 0.0, '\n'.join(bodies))     # + 0.0: a bipole writes 0, not -0


def solve_prepared(nodes, tets, labels, sigma, order, contact_ids, cases, directory, resources,
                   progress=lambda p: None, nbr=None, fibre=None):
    """elmer_backend.solve_prepared() for cases instead of single contacts."""
    from assign_and_solve import ACCEPTED_RESIDUAL
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for name in ('ElmerSolver_mpi', 'ElmerGrid'):
        if not (E.ELMER_BIN / name).is_file():
            raise RuntimeError('Required Elmer executable missing: %s' % (E.ELMER_BIN / name))
    mpi = shutil.which('mpirun')
    if resources.cpus > 1 and not mpi:
        raise RuntimeError('mpirun not found for local parallel solve')
    contact_ids = [int(c) for c in contact_ids]
    cases = case_basis.normalized(cases)
    basis = case_basis.matrix(cases, contact_ids)
    resources.mark('connectivity')
    E.connectivity(tets, len(nodes))
    resources.mark('element preparation')
    vol = np.empty(len(tets))
    for start, v, _ in elements(nodes, tets, sigma):
        vol[start:start + len(v)] = v
    # The gauge node elmer_backend.solve_prepared() pins, so the two agree exactly.
    pin = int(np.argmax(np.linalg.norm(nodes[:, :2] - np.array([55.60, 87.0]), axis=1)))
    resources.mark('mesh export')
    if nbr is None:
        nbr = face_neighbours(tets, resources.cpus)
    tags = E.element_tags(labels, order, None if fibre is None else fibre[0])
    ret, area = E.write_mesh(directory / 'mesh', nodes, tets, labels, order, pin=pin, nbr=nbr, tags=tags)
    del nbr
    progress(12)
    if resources.cpus > 1:
        resources.mark('mesh partitioning')
        E.run([E.ELMER_BIN / 'ElmerGrid', '2', '2', 'mesh', '-metis', str(resources.cpus), '-parthypre'],
              directory, directory / 'partition.log')
    volumes, sources = {}, {}
    for contact in sorted({k for case in cases for k, _ in case['weights']}):
        mask = labels == order.index('contact%d' % contact)
        volumes[contact] = float(vol[mask].sum())
        if volumes[contact] <= 0:
            raise RuntimeError('Contact %d has no elements; refine the mesh' % contact)
        sources[contact] = np.zeros(len(nodes))
        np.add.at(sources[contact], tets[mask].ravel(), np.repeat(vol[mask] / (4 * volumes[contact]), 4))
    phi = np.empty((len(cases), len(nodes)))
    residuals, reactions = [], []
    free = np.ones(len(nodes), bool); free[pin] = False
    version = tree = None
    for pos, case in enumerate(cases):
        weights = dict((k, v) for k, v in case['weights'])
        rhs = sum(v * sources[k] for k, v in weights.items()) - sum(weights.values()) * ret
        run_dir = directory / ('case_' + case['name'])
        run_dir.mkdir(exist_ok=True)
        results = run_dir / 'results'
        text = case_sif(order, labels, sigma, weights, volumes, area, pin, fibre, tags)
        if tree is None:
            tree = cKDTree(nodes * 1e-3)

        def check():
            v = E.read_potential(results, nodes, tree, resources.cpus)
            v -= v[pin]
            residual = action(nodes, tets, sigma, v, fibre=fibre) - rhs
            rel = float(np.linalg.norm(residual[free]) / max(np.linalg.norm(rhs[free]), 1e-300))
            return v, rel, float(residual[pin])

        checked = None
        if E.finished(run_dir, text):
            resources.mark('verify case %s (solved by an earlier job)' % case['name'])
            try:
                checked = check()
            except RuntimeError as error:
                print('Case %s: earlier result unreadable (%s)' % (case['name'], error), flush=True)
            if checked and not E.accepted(*checked[1:]):
                print('Case %s: earlier result fails the check (%.3e)' % (case['name'], checked[1]), flush=True)
                checked = None
        if checked is None:
            if results.exists():
                shutil.rmtree(results)
            results.mkdir()
            link = run_dir / 'mesh'
            if not link.exists():
                link.symlink_to(directory.resolve() / 'mesh', target_is_directory=True)
            (run_dir / 'case.sif').write_text(text)
            resources.mark('Elmer case %s' % case['name'])
            command = [E.ELMER_BIN / 'ElmerSolver_mpi', 'case.sif']
            if resources.cpus > 1:
                command = [mpi, '-np', str(resources.cpus)] + command
            E.run(command, run_dir, run_dir / 'solver.log')
            resources.mark('verify case %s' % case['name'])
            checked = check()
        v, rel, reaction = checked
        version = version or next((line.split('Version:', 1)[1].strip() for line
                                   in (run_dir / 'solver.log').read_text(errors='replace').splitlines()
                                   if 'MAIN: Version:' in line), 'unknown')
        print('Case %s: independently checked relative residual %.3e, pin reaction %.3e A' %
              (case['name'], rel, reaction), flush=True)
        if not E.accepted(rel, reaction):
            raise RuntimeError('Elmer case %s failed independent residual/current checks; no solution published'
                               % case['name'])
        phi[pos] = v
        residuals.append(rel); reactions.append(reaction)
        progress(round(12 + 83 * (pos + 1) / len(cases)))
    # V, as elmer_backend has it: the SOURCE/SINK bipole at 1 A, if the cases hold it.
    want = np.array([C.CURRENT_A * ((c == C.SOURCE_CONTACT) - (c == C.SINK_CONTACT)) for c in contact_ids], float)
    a, *_ = np.linalg.lstsq(basis.T, want, rcond=None)
    V = a @ phi if np.allclose(basis.T @ a, want, atol=1e-12) and want.any() else np.zeros(len(nodes))
    resources.mark('solution complete')
    extra = {} if fibre is None else dict(fibre_bin=fibre[0], fibre_a=fibre[1])
    return dict(extra, nodes=nodes, tets=tets, label=labels, sigma=sigma, phi=phi, V=V,
                basis=basis, case_names=np.array([c['name'] for c in cases]),
                cases_json=json.dumps(cases),
                relative_residuals=np.array(residuals), pin_reactions=np.array(reactions),
                accepted_residual=ACCEPTED_RESIDUAL, requested_residual=1e-11,
                contact_ids=np.array(contact_ids), order=np.array(order), pinned_node=pin,
                backend='Elmer StatCurrentSolver (cases)', elmer_bin=str(E.ELMER_BIN), elmer_version=version,
                cpus=resources.cpus,
                memory_budget_gb=resources.memory_gb, peak_rss_gb=resources.peak_gb)


@contextmanager
def solving_cases(cases):
    """elmer_backend.solve() with this module's solve_prepared() for the
    duration: its preparation stays the one copy of that code."""
    original = E.solve_prepared

    def stand_in(nodes, tets, labels, sigma, order, contact_ids, directory, resources,
                 progress=lambda p: None, nbr=None, fibre=None):
        return solve_prepared(nodes, tets, labels, sigma, order, contact_ids, cases, directory,
                              resources, progress, nbr=nbr, fibre=fibre)
    E.solve_prepared = stand_in
    try:
        yield
    finally:
        E.solve_prepared = original


def solve(nodes, tets, contact_stl, insulator_stl, include_background, directory, resources, progress, cases):
    with solving_cases(cases):
        result = E.solve(nodes, tets, contact_stl, insulator_stl, include_background, directory,
                         resources, progress)
    if 'basis' not in result:
        raise RuntimeError('elmer_backend.solve() no longer calls solve_prepared(); no case solution')
    return result


def main():
    if hasattr(os, 'setsid') and os.getpgrp() != os.getpid():
        os.setsid()
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('lead_run_dir')
    p.add_argument('--lead-dir', default=None)
    p.add_argument('--background', action='store_true')
    p.add_argument('--cpus', type=int, default=1)
    p.add_argument('--memory-gb', type=float, default=0.)
    p.add_argument('--write-bipoles', type=int, nargs=2, metavar=('ANODE', 'CATHODE'),
                   help='write solve_cases.json: one bipole per lead, lead-local contact numbers')
    args = p.parse_args()
    run_dir = os.path.abspath(args.lead_run_dir)
    if args.write_bipoles:
        with open(os.path.join(run_dir, 'lead', 'contact_map.json')) as f:
            cases = case_basis.bipoles(json.load(f), *args.write_bipoles)
        case_basis.write_cases(run_dir, cases)
        print('wrote %s: %s' % (os.path.join(run_dir, case_basis.CASES_FILE),
                                ', '.join('%s %s' % (c['name'], c['weights']) for c in cases)))
        return
    if run_dir == os.path.abspath(C.OUT):
        raise SystemExit('refusing to solve into fem/out/ itself; use a fem/out/lead_runs/<name>/ directory')
    cases = case_basis.read_cases(run_dir)
    if cases is None:
        raise SystemExit('no %s in %s; write one with --write-bipoles' % (case_basis.CASES_FILE, run_dir))
    mesh_npz = os.path.join(run_dir, 'mesh.npz')
    if not os.path.isfile(mesh_npz):
        raise SystemExit('no mesh.npz in %s' % run_dir)
    if args.lead_dir is not None and not C.is_single_lead_dir(args.lead_dir):
        raise SystemExit('--lead-dir %r is not a flat-layout lead export' % args.lead_dir)
    contact_stl, insulator_stl = C.lead_stls(args.lead_dir)
    case_basis.matrix(cases, sorted(contact_stl))          # refuse unknown contacts before any work
    if not artifacts.preview_ready(run_dir):
        raise SystemExit('Mesh preview is incomplete or stale; run Generate Mesh first')
    with open(os.path.join(run_dir, 'mesh_report.json')) as fh:
        mesh_report = json.load(fh)
    expected = artifacts.mesh_signature(mesh_report['params'], contact_stl, insulator_stl)
    if not artifacts.valid(mesh_npz, expected):
        raise SystemExit('Lead geometry does not match this mesh; refusing to solve')
    signature = case_basis.case_signature(run_dir, args.background, cases)
    t0 = time.time()

    def progress(pct):
        print('PROGRESS %d' % pct, flush=True)
    with Resources(args.cpus, args.memory_gb) as resources:
        with np.load(mesh_npz) as d:
            nodes, tets = d['nodes'], d['tets']
        print('Elmer case solve: %d cases (%s), %d CPUs, %.2f GB budget; %d nodes, %d tets' %
              (len(cases), ', '.join(c['name'] for c in cases), resources.cpus, resources.memory_gb,
               len(nodes), len(tets)), flush=True)
        result = solve(nodes, tets, contact_stl, insulator_stl, args.background,
                       os.path.join(run_dir, 'elmer_bg' if args.background else 'elmer'),
                       resources, progress, cases)
        resource_records = resources.records
        out_name = 'solution_bg.npz' if args.background else 'solution.npz'
        out_path = os.path.join(run_dir, out_name)
        if signature != case_basis.case_signature(run_dir, args.background, case_basis.read_cases(run_dir)):
            raise RuntimeError('Model inputs or cases changed during solve; result not published')
        if expected != artifacts.mesh_signature(mesh_report['params'], contact_stl, insulator_stl):
            raise RuntimeError('Lead inputs changed during solve; result not published')
        artifacts.atomic_npz(out_path, **result)
        artifacts.publish(out_path, signature)
    elapsed = time.time() - t0
    print('wrote %s  %.0fs' % (out_name, elapsed))
    phi = result['phi']
    report = dict(
        lead_run_dir=run_dir, lead_dir=args.lead_dir, solution_npz=out_path,
        cases=cases, nodes=int(len(result['nodes'])), tets=int(len(result['tets'])),
        background_included=bool(args.background), elapsed_s=round(elapsed, 1),
        backend=str(result['backend']), cpus=int(result['cpus']),
        memory_budget_gb=float(result['memory_budget_gb']),
        peak_rss_gb=float(result['peak_rss_gb']), resource_stages=resource_records,
        relative_residuals=result['relative_residuals'].tolist(),
        accepted_residual=float(result['accepted_residual']),
        phi_min=float(phi.min()), phi_max=float(phi.max()),
        v_min=float(result['V'].min()), v_max=float(result['V'].max()),
        fibres=json.loads(str(result.get('fibre_info', '{}'))),
        dropped_islands=json.loads(str(result.get('dropped_islands', '{}'))),
        filled_pockets=json.loads(str(result.get('filled_pockets', '{}'))),
    )
    print('SOLVE_JSON ' + json.dumps(report))


if __name__ == '__main__':
    main()
