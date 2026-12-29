# SPDX-License-Identifier: MIT
"""Development only: compare arithmetic and known displays. No live queries or new labels."""

from collections import Counter
from decimal import Decimal as D, ROUND_HALF_UP
from itertools import combinations

from . import adapters, band_audit, bundle, controls, fingerprint, fingerprint_branch, fingerprint_resolution, fingerprint_tables, versions, worked
from .comparisons import TOL
from .conflicts import MESA_SUBSET
from .fingerprint_fit import display_range
from .fingerprint_models import predict
from .registry import HERE, read_json

DESIGN = HERE / 'fixtures/fingerprint-design.json'
DESIGN_SHA256 = '8ba7dbc5700a9bd60320ae461060cde0a10de4ac2477691c01b201d7ac1dfd87'
PLAN = read_json(DESIGN)
TASKS = tuple(PLAN['versions'])


def _mismatch(value, target):
    return max(abs(float(value.lo)-target), abs(float(value.hi)-target)) > TOL


def pce(out, cases, scores, accepted):
    """The Plus values are archived arithmetic, not newly observed displays."""
    names = tuple(PLAN['versions']['PCE-2013'])
    steps = list(map(D, PLAN['steps_pp']))
    counts = {step: Counter() for step in steps}
    for (_, p, plus), printed, eligible in zip(cases, scores, accepted, strict=True):
        if not eligible:
            continue
        actual = (printed, plus, versions.omnibus_precision(p, plus))
        model = predict('PCE-2013', p)
        mismatches = [_mismatch(model.scores[k], v) for k, v in zip(names, actual, strict=True)]
        for step, row in counts.items():
            row['accepted'] += 1
            observed = [D(str(v)).quantize(step, rounding=ROUND_HALF_UP) for v in actual]
            for k, y, miss in zip(names, observed, mismatches, strict=True):
                row[k+'_over_tolerance'] += miss
                row[k+'_different_bin'] += display_range(model.scores[k], step, 'nearest') != (y, y)
            for i, j in combinations(range(len(names)), 2):
                row[names[i]+'_vs_'+names[j]] += observed[i] != observed[j]
            row['all_different'] += len(set(observed)) == len(names)
            row['plus_unique'] += observed[1] not in (observed[0], observed[2])
    bundle.write_csv(out / 'fingerprint-pce.csv', (dict(step_pp=s, **c) for s, c in counts.items()))


def _bank(task, cases, contract):
    fixed = dict(contract['fixed'])
    if task == 'Reynolds-Women':
        fixed.update(diabetes=0, hba1c=None)
    bank = dict(versions=PLAN['versions'][task], fields=contract['fields'], fixed=fixed,
                units=controls.units(task), doi=contract['doi'])
    requests = {}
    for key, case in sorted(cases.items()):
        p = case['inputs']
        if case['kind'] == 'valid' and not (task == 'Reynolds-Women' and p['diabetes']):
            requests[key] = fingerprint.profile(bank, p)
    return bank | dict(requests=requests)


def _controls(task, p, port):
    if task.startswith('MESA-'):
        return {'table2': worked.mesa(task, p), 'four-place': worked.mesa(task, p, coarse=True)}
    if task.startswith('Reynolds-'):
        paper, cook, hybrid = worked.reynolds(p)
        checks = {'model-b': paper}
        if task == 'Reynolds-Women':
            checks.update(cook=cook, hybrid=hybrid, extrapolated=100*(1-(1-cook/100)**1.25))
        return checks
    plus = versions.acc_precision(p, port)
    q = p | {'race': 'white'} if p['race'] == 'other' else p
    return {'table-a': port, 'plus': plus, 'omnibus': versions.omnibus_precision(q, plus)}


def _parity(task, bank, menu):
    profiles = list(bank['requests'].values())
    values = adapters.probe(task, profiles, bank['units'])
    port_misses = 0
    misses = Counter()
    for p, model, y in zip(profiles, menu.values(), values, strict=True):
        if y is None:
            raise ValueError(f'{task}: generated valid profile refused')
        other = _controls(task, p, y)
        if model.scores.keys() != other.keys() or other.keys() != bank['versions'].keys():
            raise ValueError(f'{task}: incomplete fingerprint catalog')
        port_misses += _mismatch(next(iter(model.scores.values())), y)
        for key in other:
            misses[key] += _mismatch(model.scores[key], other[key])
    yield dict(task=task, comparator='cvd-risk printed', n=len(profiles), tolerance_pp=TOL, over_tolerance=port_misses)
    for name in sorted(misses):
        # Table A above already uses the local port as its control.
        if name != 'table-a':
            yield dict(task=task, comparator=name, n=len(profiles), tolerance_pp=TOL, over_tolerance=misses[name])


def _known(data, menus, diagnostics):
    sources, fixed, limits = [], [], []
    for task in TASKS:
        if task.startswith('MESA-'):
            groups = ('MESA Figure 2', 'MESA Figure 6', MESA_SUBSET)
        else:
            groups = ('paper', 'Cook SAS') if task.startswith('Reynolds-') else ('paper',)
        bank = data['tasks'][task]
        for group in groups:
            if group == MESA_SUBSET:
                archive = diagnostics[task, 'MESA archived displays'][0]
                cases = [(i, p, y) for i, p, y in archive
                         if adapters.normalize(task, adapters.entered(task, p, bank['units'])) is not None]
            else:
                cases = diagnostics[task, group][0]
            step = D('0.0001' if group == 'Cook SAS' else '0.1')
            records = [(str(i), p, D(str(y))) for i, p, y in cases]
            # Keep Table 6's two hsCRP=0.1 cases as earlier arithmetic checks,
            # not as eligible requests for the synthetic menu.
            outside = sum(adapters.normalize(task, adapters.entered(task, p, bank['units'])) is None for _, p, _ in records)
            for policy in PLAN['policies']:
                report = fingerprint.analyze(task, bank, records, step, policy, menu=menus[task])
                tag = dict(task=task, source=group, n=len(records), outside_wrapper=outside, step_pp=step, policy=policy)
                for name, row in report['fixed'].items():
                    fixed.append(tag | dict(version=name.split('/')[0], status=row['status'],
                                            misses=len(row['misses']), ambiguous=len(row['ambiguous'])))
                for name, row in report['precision'].items():
                    limits.append(tag | dict(candidate=name.rsplit('/', 1)[0], **{k: row.get(k, '') for k in (
                        'status', 'active_rows', 'scale', 'outer_lower', 'outer_upper', 'witness_shift', 'lower_case', 'upper_case')}))
                summary = tag | dict(all_printed_box_misses=len(report['outside_precision_box'][policy]))
                for kind in ('fixed', 'precision'):
                    trial = report['next_'+kind]
                    for status in ('compatible', 'indeterminate'):
                        summary[kind+'_'+status] = ';'.join(k.rsplit('/', 1)[0] for k, r in sorted(report[kind].items())
                                                           if r['status'] == status)
                    summary[kind+'_question'] = trial['next'] or ''
                    summary[kind+'_worst_left'] = trial['worst_left']
                sources.append(summary)
    return {'fingerprint-sources': sources, 'fingerprint-versions': fixed, 'fingerprint-precision': limits}


def reserve(seen, witness, pce_bank):
    def add(task, profile):
        p = adapters.entered(task, profile, controls.units(task))
        row = adapters.normalize(task, p)
        if row is None:
            raise ValueError(f'{task}: invalid supplemental profile')
        seen.reserve(task, row)

    add(fingerprint_resolution.TASK, witness['inputs'])
    for profile in fingerprint_branch.profiles(pce_bank):
        add(fingerprint_branch.TASK, profile)


def write(out, seen, catalogs, contracts, diagnostics):
    band_audit.check_design(out, DESIGN, DESIGN_SHA256)
    tasks = {t: _bank(t, catalogs[t], contracts[t]) for t in TASKS}
    data = dict(tasks=tasks, steps_pp=PLAN['steps_pp'], design_sha256=DESIGN_SHA256)
    menus = {t: fingerprint_tables.menu(t, bank) for t, bank in tasks.items()}
    bundle.write_json(out / 'fingerprint-inputs.json', data)
    parity = [dict(scope='original', **r) for t in TASKS for r in _parity(t, tasks[t], menus[t])]
    witness = fingerprint_resolution.refine(tasks[fingerprint_resolution.TASK])
    pce_bank = tasks[fingerprint_branch.TASK]
    reserve(seen, witness, pce_bank)
    bundle.write_json(out / 'fingerprint-resolution.json', witness)
    tables = fingerprint_tables.experiment(data, menus)
    tables.update(_known(data, menus, diagnostics))
    for name, rows in tables.items():
        bundle.write_csv(out / (name+'.csv'), rows)
    band_audit.check_design(out, HERE / 'fixtures' / fingerprint_branch.DESIGN, fingerprint_branch.DESIGN_SHA256)
    branch = fingerprint_branch.refine(pce_bank)
    bundle.write_json(out / 'fingerprint-branch.json', branch)
    for task, profiles in ((fingerprint_branch.TASK, fingerprint_branch.profiles(pce_bank)),
                           (fingerprint_resolution.TASK, [witness['inputs']])):
        extra = tasks[task] | dict(requests={str(i): p for i, p in enumerate(profiles)})
        parity.extend(dict(scope='supplement', **r) for r in _parity(task, extra, fingerprint_tables.menu(task, extra)))
    bundle.write_csv(out / 'fingerprint-parity.csv', parity)
