# SPDX-License-Identifier: MIT
"""Development-only fault challenges. No mutation of a package, source case or audit row."""

from collections import Counter, defaultdict

from . import adapters, bundle, controls, readiness, suites, versions
from .comparisons import FAILURES, TOL, compare
from .registry import decode, read_csv

LAB = 'Framingham-CVD-labs'
CAC = 'MESA-CHD-CAC'
LIPID_FAULTS = ('mmol divisor', 'shared factor', 'pressure swap', 'flag swap',
                'early tenth', 'exclude 30', 'exclude 74')
CAC_FAULTS = ('absent as zero', 'null as zero')


def _lipid_input(fault, p, units):
    # The selector enters only the two mutually exclusive log-pressure terms.
    # Exchanging indicator columns likewise exchanges their additive coefficients.
    if fault == 'pressure swap':
        return p | {'bp_treated': 1 - p['bp_treated']}
    if fault == 'flag swap':
        return p | {'smoker': p['diabetes'], 'diabetes': p['smoker']}
    if fault == 'mmol divisor' and 'mmol/L' in units.values():
        return p | {k: p[k] * adapters.FACTOR / .026 for k in adapters.LIPIDS if units[k] == 'mmol/L'}
    if fault == 'shared factor':
        # Substitute .026 for the final multiplier on both input paths.
        return p | {k: p[k] * .026 / adapters.FACTOR for k in adapters.LIPIDS}
    return p


def _scores(fault, group, units):
    inputs = [_lipid_input(fault, p, units) for _, p in group]
    scores = adapters.probe(LAB, inputs, units)
    for (row, p), value in zip(group, scores, strict=True):
        if (fault == 'exclude 30' and p['age'] == 30) or (fault == 'exclude 74' and p['age'] == 74):
            value = None
        elif fault == 'early tenth' and value is not None:
            value = versions.rounded(value)
        yield row, value


def _control_bound(records):
    # Confirm that the ledger has exactly the inputs AND clean scores covered by
    # the workbook receipt. Its maximum deviation bounds every one of these rows.
    cases, scores = [], []
    for row in records:
        if row['source'] == 'boundary':
            p = adapters.entered(LAB, decode(row['inputs']), decode(row['units']))
            cases.append((row['case'], adapters.normalize(LAB, p)))
            scores.append(row['actual_pp'])
    receipt, = (r for r in read_csv(readiness.RECEIPT) if r['task'] == LAB)
    if (int(receipt['paired']) != len(cases) or receipt['reference_rejected'] or receipt['over_tolerance'] or
            readiness.control_fingerprint(LAB, cases, scores) != receipt['inputs_sha256']):
        raise ValueError('fault panel is not covered by the clean workbook receipt')
    return float(receipt['max_abs_pp'])


def bounded_outcome(clean, changed, bound):
    """Use the triangle inequality, not the clean port as an exact workbook oracle."""
    if changed is None:
        return 'implementation rejected'
    distance = abs(changed - clean)
    if distance > TOL + bound:
        return 'disagree'
    if distance + bound <= TOL:
        return 'agree'
    return 'indeterminate'


def _trial(fault, task, check, case, before, after, *, added=False, delta='', partner='', status_change=False):
    if before not in ('agree', 'compatible'):
        result = 'baseline flag'
    elif not status_change and all(x == '' or abs(x) <= TOL for x in (delta, partner)):
        result = 'unchanged'
    elif after == 'indeterminate':
        result = 'indeterminate'
    elif after in FAILURES:
        result = 'detected'
    else:
        result = 'missed'
    return dict(fault=fault, task=task, check=check, case=case, stage='added' if added else 'existing',
                clean=before, challenged=after, change_pp=delta, partner_change_pp=partner,
                status_change=int(status_change), result=result)


def _lipid_trials(records, bound):
    """Use the complete accepted lipid panel, with original expectations held fixed."""
    groups = defaultdict(list)
    for row in records:
        groups[row['units']].append((row, decode(row['inputs'])))
    batches = [(group, decode(units)) for units, group in groups.items()]
    for fault in LIPID_FAULTS:
        scored = [pair for group, units in batches for pair in _scores(fault, group, units)]
        interior = {r['case'].split(':')[0]: value for r, value in scored if r['case'].endswith(':interior')}
        for row, value in scored:
            case, check, clean = row['case'], row['source'], row['actual_pp']
            partner = ''
            if check == 'boundary':
                check = 'workbook bound'
                before, after = bounded_outcome(clean, clean, bound), bounded_outcome(clean, value, bound)
            else:
                before, expected = row['outcome'], row['expected_pp']
                if check == 'unit pair':
                    # Mutate both calls: the same bug can affect both unit paths.
                    other = interior[case.split(':')[0]]
                    partner = other - expected
                    expected = other
                after = compare(value, expected, row['precision'])[0]
            yield _trial(fault, LAB, check, case, before, after, delta='' if value is None else value-clean,
                         partner=partner, status_change=value is None)


def _calcium_input(fault, p):
    if p['task'] == CAC and ((fault == 'absent as zero' and 'cac' not in p) or
                             (fault == 'null as zero' and 'cac' in p and p['cac'] is None)):
        return p | {'cac': 0}
    return p


def _route_outcome(result, expected):
    ok = result['status'] == expected and (result['risk_percent'] is None) == (expected == 'invalid_input')
    return 'agree' if ok else 'disagree'


def calcium_trials():
    # Only the first omitted-key assertion was present in the original routing test.
    # A recorded raw probe with no expected value is not a detection rule.
    cases = []
    for sex in (0, 1):
        p = dict(task=CAC, **controls.control(CAC, sex))
        omitted = {k: v for k, v in p.items() if k != 'cac'}
        for name, request, status in (('omitted', omitted, 'invalid_input'), ('null', p | {'cac': None}, 'invalid_input'),
                                      ('zero', p | {'cac': 0}, 'ok'), ('positive', p, 'ok'),
                                      ('without CAC', omitted | {'task': 'MESA-CHD'}, 'ok')):
            cases.append((f'{sex}:{name}', request, status))
    clean = adapters.route([p for _, p, _ in cases])
    for fault in CAC_FAULTS:
        changed = adapters.route([_calcium_input(fault, p) for _, p, _ in cases])
        for (case, p, expected), a, b in zip(cases, clean, changed, strict=True):
            x, y = a['risk_percent'], b['risk_percent']
            yield _trial(fault, p['task'], 'routing', case, _route_outcome(a, expected), _route_outcome(b, expected),
                         added=case != '0:omitted',
                         delta=y-x if x is not None and y is not None else '', status_change=a['status'] != b['status'])


def write(out, records):
    bound = _control_bound(records)
    lipids = tuple(_lipid_trials(records, bound))
    counts = defaultdict(Counter)

    def trials():
        for panel in (lipids, calcium_trials()):
            for row in panel:
                counts[row['fault'], row['stage'], row['check']][row['result']] += 1
                yield row

    bundle.write_csv(out / 'fault-cases.csv', trials())
    bundle.write_csv(out / 'fault-summary.csv', (
        dict(fault=fault, stage=stage, check=check, n=c.total(), unchanged=c['unchanged'],
             detected=c['detected'], missed=c['missed'], indeterminate=c['indeterminate'],
             baseline_flags=c['baseline flag'])
        for (fault, stage, check), c in counts.items()))
    suites.write(out, records, lipids, LIPID_FAULTS, bound)
