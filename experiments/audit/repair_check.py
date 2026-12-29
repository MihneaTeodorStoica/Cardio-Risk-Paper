# SPDX-License-Identifier: MIT
"""Replay the equal-cost selectors and all historical and simulated outcomes offline."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, isfinite

from . import check_data, rank_sets, transfer_check

_hash = transfer_check._hash
TOL = 1e-6
BANDS = {'category-cut': ('low', 'borderline', 'intermediate', 'high'),
         'age-gap': ('Low risk', 'Moderate risk', 'High risk')}


def _families(name, calls, tables):
    inputs = _hash(calls)
    for cost, table in tables.items():
        for strategy, (cmax, rmax, bmax), selected in rank_sets.families(table):
            counts, joint = Counter(), Counter()
            for key in selected:
                counts.update(table[key])
                joint[key[:2]] += table[key].total()
            info = dict(pool=name, n=len(calls), calls=cost, strategy=strategy, inputs_sha256=inputs,
                        Cmax=cmax, Rmax=rmax, Bmax=bmax, sets=counts.total(),
                        C_R_sets=';'.join(f'{c}/{r}:{n}' for (c, r), n in sorted(joint.items())))
            yield info | dict(selection_sha256=_hash([info, selected])), counts


def select(data):
    """Only input records enter this pass. Each digest identifies all tied sets."""
    result = []
    for name, pool in sorted((data['banks'] | data['pools']).items()):
        calls = pool['calls']
        tables = rank_sets.distribution(calls, data['budgets'])
        result.extend(row for row, _ in _families(name, calls, tables))
    return result


def _labeled(data, name, pool, expected, labels, *, additive=False):
    calls = pool['calls']
    tables = rank_sets.distribution(calls, data['budgets'], labels, additive=additive)
    for row, counts in _families(name, calls, tables):
        if row != expected[name, row['calls'], row['strategy']]:
            raise ValueError(f'{name}: outcome labels changed input selection')
        yield row, counts


def change(panel, before, after):
    if panel['field'] == 'band':
        scale = BANDS[panel['patch']]
        a, b = (scale.index(v) if v is not None else None for v in (before, after))
    else:
        for v in (before, after):
            if v is not None and (type(v) not in (int, float) or not isfinite(v) or not 0 <= v <= 100):
                raise ValueError('invalid native percentage')
        a, b = before, after
    if a is None or b is None:
        return ('both unscored' if a is b else 'gained' if a is None else 'lost'), ''
    delta = b-a
    direction = 'same' if abs(delta) <= TOL else 'up' if delta > 0 else 'down'
    return direction, delta if panel['field'] == 'score' else ''


def first_alarm(counts, cost):
    """Each of b! orders is equiprobable within every tied set, including misses."""
    total = counts.total()
    found = total-counts[0]
    spent = sum((Fraction((cost+1)*n, h+1) for h, n in counts.items() if h), Fraction())
    prefix = []
    for k in range(1, cost+1):
        all_prefixes = total*comb(cost, k)
        miss = sum(n*comb(cost-h, k) for h, n in counts.items())
        prefix.append((k, all_prefixes-miss, all_prefixes))
    return (dict(detecting=found, censored=counts[0], hit_min=min(counts), hit_max=max(counts),
                 by_hits=';'.join(str(counts[i]) for i in range(cost+1)),
                 detection=str(Fraction(found, total)), mean_calls=str((spent+cost*counts[0])/total),
                 first_if_detected=str(spent/found) if found else ''), prefix)


def _history(data, outcomes, expected):
    if set(data['panels']) != set(outcomes):
        raise ValueError('unpaired historical contrasts')
    pairs, summary, prefixes = [], [], []
    for name, panel in sorted(data['panels'].items()):
        bank = panel['bank']
        pool = data['banks'][bank]
        tag = dict(panel=name, **panel, task=pool['task'])
        labels, directions = {}, Counter()
        if outcomes[name].keys() != pool['requests'].keys():
            raise ValueError(f'{name}: unpaired historical requests')
        for r in pool['calls']:
            key = r['call']
            before, after = outcomes[name][key]
            direction, delta = change(panel, before, after)
            directions[direction] += 1
            labels[key] = int(direction not in ('same', 'both unscored'))
            pairs.append(tag | dict(call=key, entered=r['entered'], before=before, after=after,
                                    direction=direction, change_pp=delta, alarm=labels[key]))
        sizes = dict(n=len(labels), changed=sum(labels.values()), up=directions['up'], down=directions['down'],
                     gained=directions['gained'], lost=directions['lost'], both_unscored=directions['both unscored'])
        for row, counts in _labeled(data, bank, pool, expected, labels, additive=True):
            key = tag | {k: row[k] for k in ('calls', 'strategy', 'sets', 'selection_sha256')}
            stats, prefix = first_alarm(counts, row['calls'])
            summary.append(key | sizes | stats)
            for k, alarms, total in prefix:
                prefixes.append(key | dict(prefix=k, detecting_prefixes=alarms, prefixes=total,
                                           probability=str(Fraction(alarms, total))))
    return pairs, summary, prefixes


def _average(values):
    return sum(values, Fraction())/len(values)


def macro(summary):
    # First average age branches within the patch. Counting requests or sets
    # instead would let large test banks determine the study result.
    groups = defaultdict(lambda: defaultdict(list))
    for r in summary:
        if r['role'] == 'control':
            strata = ['controls']
        else:
            strata = ['all repairs', r['kind']]
            if r['kind'] != 'input guard':
                strata.append('excluding guards')
            if r['patch'] != 'low-region':
                strata.append('excluding disputed scales')
        for stratum in strata:
            groups[stratum, r['calls'], r['strategy']][r['patch']].append(r)
    for (stratum, budget, strategy), patches in sorted(groups.items()):
        def mean(key):
            return _average([_average([Fraction(r[key]) for r in entries]) for entries in patches.values()])
        rate, spent = mean('detection'), mean('mean_calls')
        yield dict(stratum=stratum, calls=budget, strategy=strategy, patches=len(patches),
                   exposed=sum(any(r['changed'] for r in rows) for rows in patches.values()),
                   detection=str(rate), probability=f'{float(rate):.6f}', mean_calls=str(spent),
                   expected_calls=f'{float(spent):.6f}', first_if_detected=str((spent-budget*(1-rate))/rate) if rate else '',
                   requests_per_alarm=str(spent/rate) if rate else '')


def _challenge(data, alarms, expected):
    if alarms.keys() != data['pools'].keys():
        raise ValueError('unpaired challenge pools')
    rows, details = [], []
    for name, pool in sorted(data['pools'].items()):
        labels, index = transfer_check._bits(pool['calls'], alarms[name])
        for row, counts in _labeled(data, name, pool, expected, labels):
            for series, targets in zip(alarms[name], index, strict=True):
                key = {k: row[k] for k in ('pool', 'calls', 'strategy', 'sets')}
                key.update(task=pool['task'], series=series['series'], resolution=series['resolution'])
                reachable = sum(any(bits & bit for bits in labels.values()) for bit in targets.values())
                result = transfer_check._results(key, counts, targets, details)
                rows.append(result | dict(reachable=reachable, selection_sha256=row['selection_sha256']))
    return rows, details


def evaluate(data, outcomes, alarms):
    sets = select(data)
    expected = {(r['pool'], r['calls'], r['strategy']): r for r in sets}
    pairs, history, prefixes = _history(data, outcomes, expected)
    challenges, targets = _challenge(data, alarms, expected)
    return {'repair-sets': sets, 'repair-pairs': pairs, 'repair-summary': history, 'repair-prefixes': prefixes,
            'repair-means': list(macro(history)), 'rank-summary': challenges, 'rank-targets': targets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all', action='store_true', help='include four-call sets and individual historical comparisons')
    args = parser.parse_args()
    data = check_data.load('repair-inputs.json')
    results = evaluate(data, check_data.load('repair-outcomes.json'), check_data.load('rank-alarms.json'))
    if {key: _hash(rows) for key, rows in results.items()} != check_data.load('repair-receipt.json'):
        raise ValueError('paired results differ from the development evidence')
    print('Verified exact selection, scores/classes, controls, prefixes and challenge counts. Not clinical rates.')
    for table, columns in [('repair-means', 'stratum calls strategy patches exposed probability expected_calls'),
                           ('repair-summary', 'panel calls strategy changed n detecting sets detection mean_calls'),
                           ('rank-summary', 'pool series calls strategy sets targets reachable mean worst best')]:
        if table == 'repair-summary' and not args.all:
            continue
        print(columns.replace(' ', '\t'))
        for r in results[table]:
            if args.all or r['calls'] == data['budgets'][0]:
                print(*(r[k] for k in columns.split()), sep='\t')


if __name__ == '__main__':
    main()
