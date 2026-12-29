# SPDX-License-Identifier: MIT
"""Development-only comparison. Never feed native answers into the input generator."""

from collections import Counter, defaultdict
from fractions import Fraction
import math

from . import adapters, bundle, controls, gates, probe_banks, probe_check, probe_factory, probe_history, probe_plan
from . import reconcile, repair_banks, repair_check, evidence_scope
from .registry import FIELDS, HERE, TASKS, read_json

FIX = HERE / 'fixtures'


def _chronology():
    sequence = read_json(FIX / 'probe-sequence.json')
    for key, digest in (sequence['before'] | sequence['new']).items():
        if bundle.digest(bundle.member(FIX, key)) != digest:
            raise ValueError(f'{key}: historical probe record changed')
    events = [sequence[k+'_utc'] for k in ('before', 'first_search', 'closed', 'new_selection', 'new_run', 'new_completed')]
    if any(a >= b for a, b in zip(events, events[1:])):
        raise ValueError('invalid historical probe chronology')


def _catalogs(out, seen, needed):
    catalogs, inventory, goals = {}, [], []

    def generate():
        for task, cases, bank, facts in probe_plan.full_design(seen):
            if task in needed:
                catalogs[task] = cases
            counts = Counter(r['kind'] for r in cases.values())
            inventory.append(dict(task=task, candidates=len(cases), accepted=sum(r['accepted'] for r in cases.values()),
                                  valid=counts['valid'], **{k: counts[k] for k in probe_plan.WIRE},
                                  intake=len(facts), design_scores=bank['design_scores'],
                                  design_refusals=bank['design_refusals'], objectives=len(bank['goals'])))
            positions = {r['call']: i for i, r in enumerate(bank['calls'], 1)}
            for goal in bank['goals']:
                goals.append(dict(task=task, **goal, valid_position=positions.get(goal['case'], '')))
            yield task, cases, bank, facts

    if probe_plan.receipt(generate()) != read_json(probe_plan.BEFORE):
        raise ValueError('pre-search catalogs, projections or intake rules changed')
    bundle.write_csv(out / 'probe-inventory.csv', inventory)
    bundle.write_csv(out / 'probe-objectives.csv', goals)
    return catalogs


def _reserve_extra(seen, diagnostics, originals):
    def reserve(task, p):
        row = adapters.normalize(task, adapters.entered(task, p, controls.units(task)))
        if row is None:
            raise ValueError(f'{task}: invalid ordinary or diagnostic profile')
        seen.reserve(task, row)

    for case in diagnostics.values():
        if case['task'] is not None:
            reserve(case['task'], case['inputs'])
    for bank in originals:
        for p in bank['requests'].values():
            reserve(bank['task'], p)


def reserve(seen):
    """Apply the same exclusions before future collection without scoring new profiles."""
    for task in TASKS:
        if FIELDS[task]:
            probe_factory.catalog(task, seen)
    _reserve_originals(seen, read_json(probe_history.SELECTION)['diagnostics'],
                       read_json(HERE / 'development/probe-inputs.json'))


def _reserve_originals(seen, diagnostics, data):
    keys = {p['menus']['original'] for p in data['panels'].values() if p['cohort'] == 'new'}
    _reserve_extra(seen, diagnostics, (data['banks'][key] for key in keys))


def _contrasts(summary):
    by_patch = defaultdict(lambda: defaultdict(list))
    methods = {('original', 'balanced'): 'original_balanced', ('original', 'uniform'): 'original_uniform',
               ('original', 'boundary'): 'original_boundary', ('valid', 'ordered'): 'valid_ordered',
               ('generated', 'uniform'): 'generated_uniform', ('generated', 'boundary'): 'generated_boundary',
               ('generated', 'balanced'): 'generated_balanced', ('generated', 'ordered'): 'generated_ordered'}
    for row in summary:
        method = methods.get((row['menu'], row['strategy']))
        if row['role'] == 'repair' and method:
            key = row['cohort'], row['calls'], row['repository'], row['patch']
            by_patch[key][method].append(Fraction(row['detection']))
    for (cohort, calls, repo, patch), rates in sorted(by_patch.items()):
        means = {k: sum(rates[k])/len(rates[k]) for k in methods.values()}
        yield dict(cohort=cohort, calls=calls, repository=repo, patch=patch, **means,
                   gain_over_original=means['generated_ordered']-means['original_balanced'])


def _witnesses(cases, results):
    if cases.keys() != results.keys():
        raise ValueError('missing or extra diagnostic example')
    for name, case in sorted(cases.items()):
        a, b = results[name]
        field = 'band' if case['native'].endswith('-class') else 'score'
        change = probe_check.change(field, a, b)
        if case['role'] == 'control':
            target, criterion = a, 'unchanged response'
        elif case['native'] == 'assess':
            target = results[case['task']+' direct'][1]
            criterion = 'direct calculation when the separate high-risk flag is true'
        elif case['native'] in ('points', 'table'):
            target, criterion = 8.6, "D'Agostino et al. 2013 Table 5, 12 points"
        else:
            _, survival, _, scales = reconcile.CHART['SCORE2', 'female']
            intercept, slope = scales[0]
            x = -100*math.expm1(-math.exp(intercept+slope*math.log(-math.log(survival))))
            target, criterion = float(f'{x:.3g}'), 'zero centered terms; printed female low-region baseline and scales'
        if target is None:
            raise ValueError(f'{name}: missing diagnostic target')
        yield dict(case=name, panel=case['panel'], role=case['role'], arguments_sha256=gates.fingerprint(case['arguments']),
                   parent=a, fixed=b, result=change, target=target, criterion=criterion,
                   parent_matches=int(probe_check.change(field, a, target) == 'same'),
                   fixed_matches=int(probe_check.change(field, b, target) == 'same'))


def _validation(data, outcomes):
    for name, panel in sorted(data['panels'].items()):
        if panel['role'] != 'repair' or panel['native'] == 'table':
            continue  # The continuous port is not a comparator for the point system.
        t = panel['interface']['task']
        units = controls.units(t)
        cases = {k: p for k, p in probe_banks.requests(data, panel).items()
                 if adapters.normalize(t, adapters.entered(t, p, units)) is not None}
        values = adapters.probe(t, list(cases.values()), units)
        checks = {'local, mg/dL times 0.02586': values}
        if panel['native'] == 'assess':
            metric = [p | {k: p[k]/38.67 for k in adapters.LIPIDS} for p in cases.values()]
            checks['post hoc: mg/dL divided by 38.67'] = adapters.probe(t, metric, units | dict.fromkeys(adapters.LIPIDS, 'mmol/L'))
        for basis, scores in checks.items():
            if panel['native'] == 'percent':
                scores = [round(s, 1) for s in scores]
            elif panel['native'] == 'formula':
                scores = [float(f'{s:.3g}') for s in scores]
            for i, stage in enumerate(('parent', 'fixed')):
                diffs = [abs(outcomes[name][k][i]-s) for k, s in zip(cases, scores, strict=True)
                         if outcomes[name][k][i] is not None and s is not None]
                yield dict(panel=name, revision=stage, basis=basis, accepted=len(cases), compared=len(diffs),
                           matches=sum(d <= repair_check.TOL for d in diffs), max_abs_pp=max(diffs, default=''))


def _sensitivity(data, reply, selection, primary):
    # Compare before output formatting, and ignore a below-1 sentinel change
    # only in the point table. Never replace the primary native observations.
    responses = reply['outcomes'] | reply['unformatted']
    for name, panel in data['panels'].items():
        if panel['native'] == 'table':
            responses[name] = {k: [a, a] if (a, b) == (1, .999) else [a, b]
                               for k, (a, b) in responses[name].items()}
    alternate = probe_check.evaluate(data, responses, selection)['probe-summary']
    for basis, rows in [('native', primary), ('before formatting; ignore sentinel', alternate)]:
        for omit in (False, True):
            included = (r for r in rows if r['cohort'] == 'new' and r['role'] == 'repair'
                        and (not omit or r['patch'] != 'general-model') and (r['menu'], r['strategy']) in
                        (('original', 'balanced'), ('generated', 'ordered')))
            for r in probe_check.averages(included):
                if r['group'] == 'repairs':
                    yield dict(basis=basis, omit_replacement=int(omit), **r)


def _verify(data, stamp, path, observations):
    if stamp != read_json(path):
        raise ValueError(f'{path.name}: selection, translation or source changed')
    replay = read_json(observations)
    if replay['selection_sha256'] != gates.fingerprint(stamp) or replay['outcomes'].keys() != data['panels'].keys():
        raise ValueError(f'{path.name}: native evidence does not belong to this selection')
    return replay


def write(out, seen, retain):
    _chronology()
    known = list(probe_banks.known_panels())
    new = list(probe_history.panels(probe_history.sources_reviewed()))
    catalogs = _catalogs(out, seen, {v['interface']['task'] for _, v in known+new} | set(retain))
    prior = probe_banks.build(known, catalogs)
    current = probe_banks.build(new, catalogs)
    first = probe_banks.certificate(prior, probe_banks._arguments)
    second = probe_history.certificate(current)
    old = _verify(prior, first, FIX / 'probe-known-selection.json', FIX / 'probe-known.json')['outcomes']
    fresh = _verify(current, second, probe_history.SELECTION, probe_history.OBSERVED)
    for name, pairs in read_json(repair_banks.REPLAY)['outcomes'].items():
        if any(old[name][k] != pair for k, pair in pairs.items()):
            raise ValueError(f'{name}: original native observation changed')
    _reserve_originals(seen, second['diagnostics'], current)
    for key in prior['banks'].keys() & current['banks'].keys():
        if prior['banks'][key] != current['banks'][key]:
            raise ValueError(f'{key}: conflicting probe menus')
    data = dict(budgets=probe_plan.BUDGETS, panels=prior['panels'] | current['panels'], banks=prior['banks'] | current['banks'])
    observed = old | fresh['outcomes']
    selection = dict(inputs_sha256=gates.fingerprint(data), families=first['selection']['families'] | second['selection']['families'])
    tables = probe_check.evaluate(data, observed, selection)
    bundle.write_json(out / 'probe-inputs.json', data)
    bundle.write_json(out / 'probe-outcomes.json', observed)
    bundle.write_json(out / 'probe-receipt.json', dict(selection=selection, tables={k: gates.fingerprint(v) for k, v in tables.items()},
                      sources=[gates.fingerprint(first), gates.fingerprint(second)], rights=read_json(probe_history.TRANSLATION)['rights']))
    for key, rows in tables.items():
        bundle.write_csv(out / (key+'.csv'), rows)
    bundle.write_csv(out / 'probe-contrasts.csv', _contrasts(tables['probe-summary']))
    bundle.write_csv(out / 'probe-choice.csv', evidence_scope.choices(data, tables['probe-summary'], tables['probe-pairs']))
    bundle.write_csv(out / 'probe-validation.csv', _validation(current, fresh['outcomes']))
    bundle.write_csv(out / 'probe-sensitivity.csv', _sensitivity(current, fresh, second['selection'], tables['probe-summary']))
    bundle.write_csv(out / 'probe-witnesses.csv', _witnesses(second['diagnostics'], fresh['diagnostics']))
    return {task: catalogs[task] for task in retain}
