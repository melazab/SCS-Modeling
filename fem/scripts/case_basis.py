"""Which fields a solution holds: one per contact, or one per solved case.

A per-contact solution (solve_lead.py) holds one unit-current field per contact,
and a montage I is sum_c I_c phi_c. A case solution (solve_cases.py) holds one
field per case, a fixed pattern of contact currents (row k of `basis`), and a
montage is sum_k a_k phi_k with basis^T a = I. Only montages that are
combinations of the cases exist in it (stimulation.case_coefficients refuses the
rest).

A run's cases are <run_dir>/solve_cases.json:
    {"cases": [{"name": "lead1_3+5-", "weights": {"3": 1, "5": -1}}, ...]}
with solver contact IDs (lead/contact_map.json) and amperes. Its presence is
what makes mesh_solve.sbatch run solve_cases.py instead of solve_lead.py.

Not part of any signature itself: nothing here changes a field.
"""
import json
import os
import re

import numpy as np

CASES_FILE = 'solve_cases.json'
SOLVER = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'solve_cases.py')


def normalized(cases):
    """[{name, weights: [[contact, amps], ...]}] with sorted int contacts, zero
    currents dropped; refuses unsafe or repeated names and empty cases."""
    out, names = [], set()
    for case in cases:
        name = str(case['name'])
        if not re.fullmatch(r'[A-Za-z0-9_.+-]+', name) or name in names:
            raise ValueError('Case name %r is repeated or not a plain file name' % name)
        weights = case['weights']
        items = weights.items() if isinstance(weights, dict) else weights
        w = sorted((int(k), float(v)) for k, v in items if float(v) != 0)
        if not w or not np.isfinite([v for _, v in w]).all():
            raise ValueError('Case %s needs finite, nonzero contact currents' % name)
        if len({k for k, _ in w}) != len(w):
            raise ValueError('Case %s repeats a contact' % name)
        names.add(name)
        out.append(dict(name=name, weights=[[k, v] for k, v in w]))
    if not out:
        raise ValueError('No cases to solve')
    return out


def read_cases(run_dir):
    """The run's normalized cases, or None for a per-contact run."""
    path = os.path.join(run_dir, CASES_FILE)
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        return normalized(json.load(f)['cases'])


def write_cases(run_dir, cases):
    from artifacts import atomic_json
    atomic_json(os.path.join(run_dir, CASES_FILE), dict(cases=normalized(cases)))


def bipoles(contact_map, anode, cathode):
    """One case per lead: +1 A on its contact `anode`, -1 A on `cathode`
    (lead-local numbers, as Lead Designer shows them). contact_map is
    lead/contact_map.json: {solver id: [lead, contact]}."""
    where = {(int(lead), int(contact)): int(sid) for sid, (lead, contact) in contact_map.items()}
    cases = []
    for lead in sorted({lead for lead, _ in where}):
        if (lead, anode) not in where or (lead, cathode) not in where:
            raise ValueError('Lead %d has no contact %d or %d' % (lead, anode, cathode))
        cases.append(dict(name='lead%d_%d+%d-' % (lead, anode, cathode),
                          weights={where[lead, anode]: 1.0, where[lead, cathode]: -1.0}))
    return normalized(cases)


def matrix(cases, contact_ids):
    """basis: (cases, contacts) currents in A; refuses unknown contacts and
    dependent cases (a dependent case is a free combination of the others)."""
    ids = [int(c) for c in contact_ids]
    basis = np.zeros((len(cases), len(ids)))
    for row, case in enumerate(cases):
        for contact, amps in case['weights']:
            if contact not in ids:
                raise ValueError('Case %s uses contact %d; this lead set has %s' % (case['name'], contact, ids))
            basis[row, ids.index(contact)] = amps
    if np.linalg.matrix_rank(basis) < len(cases):
        raise ValueError('The cases are not independent')
    return basis


def coefficients(basis, currents, case_names=None):
    """Case coefficients a with basis.T @ a = currents (currents in A, one per
    contact in contact_ids order). Zero currents map to zero coefficients (e.g.
    an off-phase frame). Refuses montages outside the span of the solved cases."""
    basis = np.asarray(basis, dtype=np.float64)
    currents = np.asarray(currents, dtype=np.float64)
    if basis.ndim != 2 or currents.shape != (basis.shape[1],):
        raise ValueError('expected %d per-contact currents, got shape %s'
                         % (basis.shape[1] if basis.ndim == 2 else 0, currents.shape))
    a = np.linalg.lstsq(basis.T, currents, rcond=None)[0]
    if np.abs(basis.T @ a - currents).max() > 1e-9 * max(1.0, float(np.abs(currents).max())):
        names = ([str(n) for n in case_names] if case_names is not None
                 else ['case %d' % (i + 1) for i in range(len(basis))])
        raise ValueError(
            'this montage is not a combination of the solved cases (%s)' % ', '.join(names)
        )
    return a


def case_signature(run_dir, background, cases):
    """The standard solve signature (code, mesh, background) plus the cases
    and the case solver's own code."""
    import artifacts
    return artifacts.digest(dict(solution=artifacts.solution_signature(run_dir, background),
                                 cases=normalized(cases), solver=artifacts.file_hash(SOLVER)))


def expected_signature(run_dir, background):
    """What solution[_bg].npz's manifest must say for this run."""
    import artifacts
    cases = read_cases(run_dir)
    if cases is None:
        return artifacts.solution_signature(run_dir, background)
    return case_signature(run_dir, background, cases)
