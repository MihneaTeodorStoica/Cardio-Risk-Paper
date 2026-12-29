# SPDX-License-Identifier: MIT
"""Post hoc reduction of the fixed Framingham lipid challenges. No new scores or references."""

from collections import defaultdict
from itertools import combinations, product

from . import bundle, lipid_check
from .comparisons import TOL
from .registry import decode, unique

VIEWS = ('alarm', 'direction', 'tenth', 'hundredth')
BASE = {'paper', 'unit pair'}
POOLS = {
    'all': BASE | {'FHS cached', 'workbook bound'},
    'no cache': BASE | {'workbook bound'},
    'cache only': BASE | {'FHS cached'},
    'neither': BASE,
    'cache and acceptance': BASE | {'FHS cached', 'acceptance'},
    'acceptance only': BASE | {'acceptance'},
}


def _signal(record, trial):
    """Use only alarms. Neither a hidden shift nor an uncertain verdict is a diagnostic feature."""
    if trial['result'] in ('unchanged', 'missed'):
        return '.'
    if trial['result'] != 'detected':
        raise ValueError('suite reduction requires resolved checks with clean baselines')
    if trial['status_change']:
        return 'R'
    change = trial['change_pp']
    if trial['check'] == 'workbook bound':
        # Centre of an interval, not a row-level workbook answer.
        return change
    residual = record['actual_pp'] + change - record['expected_pp']
    if trial['check'] == 'unit pair':
        return residual - trial['partner_change_pp']
    if trial['check'] == 'paper':
        return '+' if residual > 0 else '-'
    return residual


def _views(values, bound):
    signs = tuple(x if isinstance(x, str) else '+' if x > 0 else '-' for x in values)
    yield tuple(s != '.' for s in signs)
    yield signs
    for digits in (1, 2):
        # Never use the rounding bin of an unknown workbook residual to split two faults.
        if any(round(abs(x)-bound, digits) != round(abs(x)+bound, digits)
               for x in values if not isinstance(x, str)):
            yield signs
        else:
            yield tuple(s if isinstance(x, str) else (s, round(abs(x), digits))
                        for s, x in zip(signs, values, strict=True))


def _minimum(alarms):
    """Group equal detection sets only for search. Expand all case choices before diagnosis."""
    groups = defaultdict(list)
    for key, vector in alarms.items():
        detected = frozenset(i for i, flag in enumerate(vector) if flag)
        if detected:
            groups[detected].append(key)
    target = frozenset().union(*groups)
    best = []
    # A minimum cover cannot use two checks with identical detection sets.
    for n in range(1, len(groups)+1):
        most, minima = 0, []
        for choice in combinations(groups, n):
            covered = frozenset.union(*choice)
            most = max(most, len(covered))
            if covered == target:
                minima.extend(product(*(groups[mask] for mask in choice)))
        best.append(most)
        if minima:
            return target, best, minima
    raise ValueError('no detectable fault in the selected pool')


def _ties(names, views, keys):
    for level in range(len(VIEWS)):
        groups = defaultdict(list)
        patterns = zip(*(views[k][level] for k in keys), strict=True)
        for state, pattern in zip(names, patterns, strict=True):
            groups[pattern].append(state)
        yield ' | '.join(' ~ '.join(g) for g in groups.values() if len(g) > 1)


def _search(views, names, summary):
    for policy, sources in POOLS.items():
        alarms = {k: v[0] for k, v in views.items() if k[0] in sources}
        detected, best, suites = _minimum(alarms)
        resolved = dict.fromkeys(VIEWS, 0)
        for keys in suites:
            ties = dict(zip(VIEWS, _ties(names, views, keys), strict=True))
            for level, groups in ties.items():
                resolved[level] += not groups
            yield dict(policy=policy, checks=';'.join(f'{source}:{case}' for source, case in keys), **ties)
        summary.append(dict(policy=policy, available=len(alarms), detected=len(detected),
                            missed=';'.join(f for i, f in enumerate(names) if i and i not in detected),
                            best_by_size=';'.join(map(str, best)), minimum=len(best), suites=len(suites),
                            **{level + '_ties': ties for level, ties in zip(VIEWS, _ties(names, views, alarms), strict=True)},
                            **{level + '_separate_all': n for level, n in resolved.items()}))


def _example(records, trials, views, names):
    keys = lipid_check.PROBES
    probes = [dict(check=k[0], case=k[1], inputs=decode(records[k]['inputs']), units=decode(records[k]['units']))
              for k in keys]
    clean = [records[k]['actual_pp'] for k in keys]
    scores = {'clean': clean}
    for name in names[1:]:
        scores[name] = [None if trials[k, name]['status_change'] else v + trials[k, name]['change_pp']
                        for k, v in zip(keys, clean, strict=True)]
    # Do not use the bounded score in the portable age-74 check.
    checks = (*keys[1:4], ('acceptance', keys[4][1]))
    patterns = {name: ''.join(views[k][1][i] for k in checks) for i, name in enumerate(names)}
    data = dict(probes=probes, scores=scores, patterns=patterns, tolerance_pp=TOL,
                display_pp=records[keys[2]]['expected_pp'], step_pp=records[keys[2]]['precision'],
                cached_pp=records[keys[3]]['expected_pp'])
    if len(set(patterns.values())) != len(names) or any(
            lipid_check.signature(data, values) != patterns[name] for name, values in scores.items()):
        raise ValueError('portable observations do not separate the development challenges')
    return data


def write(out, records, panel, faults, bound):
    names = ('clean', *faults)
    inputs = unique((('workbook bound' if r['source'] == 'boundary' else r['source'], r['case']), r)
                    for r in records)
    trials = unique((((r['check'], r['case']), r['fault']), r) for r in panel)
    if trials.keys() != set(product(inputs, faults)):
        raise ValueError('incomplete or unexpected lipid challenge matrix')
    views = {}

    def signals():
        for key, record in inputs.items():
            values = ('.', *(_signal(record, trials[key, f]) for f in faults))
            radius = bound if key[0] == 'workbook bound' else 0.
            views[key] = tuple(_views(values, radius))
            yield dict(check=key[0], case=key[1], bound_pp='' if key[0] == 'paper' else radius,
                       **dict(zip(names, values, strict=True)))
            if key[0] == 'workbook bound' and key[1].endswith((':age:30:+0', ':age:74:+0')):
                # Alternative with no workbook number. This is not a 53rd original test.
                status = tuple('R' if x == 'R' else '.' for x in values)
                views['acceptance', key[1]] = tuple(_views(status, 0.))
                yield dict(check='acceptance', case=key[1], bound_pp='', **dict(zip(names, status, strict=True)))

    summary = []
    bundle.write_csv(out / 'fault-signatures.csv', signals())
    bundle.write_csv(out / 'fault-suites.csv', _search(views, names, summary))
    bundle.write_csv(out / 'fault-access.csv', summary)
    bundle.write_json(out / 'fault-probes.json', _example(inputs, trials, views, names))
