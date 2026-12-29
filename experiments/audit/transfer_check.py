# SPDX-License-Identifier: MIT
"""Replay test selection and all tied outcomes from compact input and alarm records."""

import argparse
from collections import Counter
import hashlib
import json
from math import comb

from . import call_sets, check_data


def _hash(obj):
    data = json.dumps(obj, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    return hashlib.sha256((data+'\n').encode()).hexdigest()


def _bits(calls, series):
    alarms = {r['call']: 0 for r in calls}
    if len(alarms) != len(calls):
        raise ValueError('duplicate entered request ID')
    index, bit = [], 1
    for group in series:
        targets = {}
        for fault, ids in sorted(group['detected'].items()):
            targets[fault] = bit
            for key in ids:
                alarms[key] |= bit
            bit <<= 1
        index.append(targets)
    return alarms, index


def _results(tag, counts, targets, details):
    mask = sum(targets.values())
    histogram = Counter()
    for hits, n in counts.items():
        histogram[(hits & mask).bit_count()] += n
    total = histogram.total()
    for fault, bit in targets.items():
        detected = sum(n for hits, n in counts.items() if hits & bit)
        details.append(tag | dict(fault=fault, detected_sets=detected, missed_sets=total-detected))
    found = sum(hits*n for hits, n in histogram.items())
    return tag | dict(targets=len(targets), detected_sum=found, mean=f'{found/total:.6f}',
                      worst=min(histogram), best=max(histogram), none=histogram[0], all=histogram[len(targets)],
                      histogram=';'.join(str(histogram[i]) for i in range(len(targets)+1)))


def _selections(pool, costs, alarms):
    calls = pool['calls']
    # The predicate and bound input list specify the entire family, not a
    # randomly chosen representative. No target names or alarm masks enter it.
    inputs = _hash(calls)
    for name, criterion in call_sets.STRATEGIES.items():
        best = call_sets.optimal(calls, criterion, alarms, max(costs))
        for cost in costs:
            score, counts = best[cost]
            if not criterion and not any(r['requires'] for r in calls) and counts.total() != comb(len(calls), cost):
                raise ValueError('uniform subset count differs')
            rule = dict(inputs_sha256=inputs, calls=cost, strategy=name, objective=score if criterion else '', ids='')
            yield rule, counts
    if pool['extremes']:
        ids = pool['extremes']
        if len(set(ids)) != 4 or len(ids) != 4:
            raise ValueError('age control requires four distinct calls')
        hits = 0
        for key in ids:
            hits |= alarms[key]
        yield dict(inputs_sha256=inputs, calls=4, strategy='age extremes', objective='', ids=';'.join(ids)), Counter({hits: 1})


def evaluate(inputs, series):
    if inputs['pools'].keys() != series.keys():
        raise ValueError('evidence pools differ')
    sets, summary, details = [], [], []
    for name, pool in sorted(inputs['pools'].items()):
        calls = pool['calls']
        alarms, index = _bits(calls, series[name])
        info = dict(pool=name, n=len(calls), distinct_entered=len({r['entered'] for r in calls}),
                    distinct_standard=len({r['standard'] for r in calls}))
        for rule, counts in _selections(pool, inputs['budgets'], alarms):
            key = dict(pool=name, calls=rule['calls'], strategy=rule['strategy'], sets=counts.total())
            sets.append(info | rule | dict(sets=counts.total(), selection_sha256=_hash(rule)))
            for group, targets in zip(series[name], index, strict=True):
                tag = key | {k: group[k] for k in ('task', 'series', 'resolution')}
                summary.append(_results(tag, counts, targets, details))
    return sets, summary, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all', action='store_true', help='include four-call sets and historical branch checks')
    args = parser.parse_args()
    inputs = check_data.load('transfer-inputs.json')
    series = check_data.load('transfer-alarms.json')
    sets, summary, details = evaluate(inputs, series)
    receipt = check_data.load('transfer-receipt.json')
    if any(_hash(rows) != receipt[key] for key, rows in (('sets', sets), ('summary', summary), ('details', details))):
        raise ValueError('transfer results do not match the development evidence')
    print('Verified all tied sets and per-target counts. Development IDs, not clinical rates.')
    print('task\tseries\tresolution\tcalls\tstrategy\tsets\tmean\ttargets\tworst\tbest\tall')
    for r in summary:
        if args.all or (r['calls'] == inputs['budgets'][0] and r['series'] in ('previous', 'common')):
            print(*(r[k] for k in ('task', 'series', 'resolution', 'calls', 'strategy', 'sets', 'mean',
                                    'targets', 'worst', 'best', 'all')), sep='\t')


if __name__ == '__main__':
    main()
