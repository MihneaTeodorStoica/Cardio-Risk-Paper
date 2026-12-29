# SPDX-License-Identifier: MIT
"""Exact counts of feasible Framingham call sets. No resampling or tie breaking."""

from collections import Counter, defaultdict

from . import adapters, bundle, call_sets, faults, suites, transfer
from .registry import FIELDS, decode, read_csv

STRATEGIES = (*call_sets.STRATEGIES, 'original faults')


def _attributes(p, units):
    edges, categories = [], []
    for key in ('age', 'sbp', *adapters.LIPIDS):
        for side in ('low', 'high'):
            if p[key] == FIELDS[faults.LAB][key][side]:
                edges.append(f'{key}:{side}')
    for key in ('smoker', 'diabetes', 'bp_treated'):
        categories.append(f'{key}:{p[key]}')
    for key in adapters.LIPIDS:
        categories.append(f'{key}:{units[key]}')
    return edges, categories


def _calls(out, inputs, pools):
    original, later = {}, defaultdict(list)
    for r in read_csv(out / 'fault-signatures.csv'):
        original[r['check'], r['case']] = [f for f in faults.LIPID_FAULTS if r[f] != '.']
    for r in read_csv(out / 'challenge-cases.csv'):
        if r['task'] != faults.LAB or r['full'] != 'detected':
            continue
        later[r['check'], r['case']].append(r['fault'])
        if r['challenged'] == 'implementation rejected':
            later['acceptance', r['case']].append(r['fault'])
    for pool in pools:
        access = suites.POOLS[pool]
        for (src, case), row in inputs.items():
            check = src
            if src not in access:
                if ('acceptance', case) in original:
                    check = 'acceptance'
                elif case.endswith(':interior'):
                    check = 'partner only'
                else:
                    continue
            p = decode(row['inputs'])
            edges, categories = _attributes(p, decode(row['units']))
            partner = transfer.BOOK + ':' + case.split(':')[0] + ':interior' if src == 'unit pair' else ''
            hits = [] if check == 'partner only' else original[check, case]
            yield dict(pool=pool, call=src + ':' + case, sex=p['sex'], check=check, requires=partner,
                       boundary=';'.join(edges), flags_units=';'.join(categories),
                       original=';'.join(hits), later=';'.join(later[check, case]))


def _coverage(calls, criterion):
    # The original experiment records only counts. Keep individual identities
    # until both sexes are combined, as in the multi-calculator analysis.
    index, alarms = {}, {}
    original = 0
    for row in calls:
        hits = 0
        for field in ('original', 'later'):
            for name in filter(None, row[field].split(';')):
                bit = index.setdefault((field, name), 1 << len(index))
                hits |= bit
                if field == 'original':
                    original |= bit
        alarms[row['call']] = hits
    results = {}
    for cost, (score, distribution) in call_sets.optimal(calls, criterion, alarms).items():
        totals = Counter()
        for mask, n in distribution.items():
            totals[(mask & original).bit_count(), (mask & ~original).bit_count()] += n
        results[cost] = score, totals
    return results


def _summarize(pool, cost, name, maximum, counts):
    n = counts.total()
    original = sum(old*v for (old, _), v in counts.items())
    later = sum(new*v for (_, new), v in counts.items())
    histogram = Counter()
    for (_, new), count in counts.items():
        histogram[new] += count
    return dict(pool=pool, calls=cost, strategy=name, objective=maximum, sets=n,
                original_sum=original, later_sum=later, original_mean=f'{original/n:.6f}',
                later_mean=f'{later/n:.6f}', later_min=min(histogram), later_max=max(histogram),
                all_18=counts[7, 11], **{f'later_{i}': histogram[i] for i in range(12)})


def distributions(pool, calls):
    criteria = {name: _coverage(calls, field) for name, field in call_sets.STRATEGIES.items()}
    for cost in sorted(criteria['uniform']):
        for name, results in criteria.items():
            score, counts = results[cost]
            yield _summarize(pool, cost, name, score if name != 'uniform' else '', counts)
        all_counts = criteria['uniform'][cost][1]
        maximum = max(k[0] for k in all_counts)
        ties = Counter({k: n for k, n in all_counts.items() if k[0] == maximum})
        yield _summarize(pool, cost, STRATEGIES[-1], maximum, ties)


def write(out, inputs, pools):
    calls = list(_calls(out, inputs, pools))
    bundle.write_csv(out / 'budget-calls.csv', calls)
    bundle.write_csv(out / 'budgets.csv', (row for pool in pools for row in
                     distributions(pool, [c for c in calls if c['pool'] == pool])))
