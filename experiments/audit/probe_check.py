# SPDX-License-Identifier: MIT
"""Offline replay of paired changes at identical scalar request budgets."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import math

from . import check_data, rank_sets, repair_check
from .transfer_check import _hash


def change(field, a, b):
    """Only a documented native refusal is None. A driver exception is never data."""
    if field == 'band':
        if any(x is not None and (not isinstance(x, str) or not x) for x in (a, b)):
            raise ValueError('invalid native class')
    elif field == 'score':
        if any(x is not None and x != 'nonfinite display' and
               (type(x) not in (int, float) or not math.isfinite(x) or not 0 <= x <= 100) for x in (a, b)):
            raise ValueError('invalid native percentage')
    else:
        raise ValueError('unknown paired field')
    if a is None or b is None:
        return 'both unscored' if a is b else 'gained' if a is None else 'lost'
    if field == 'band' or isinstance(a, str) or isinstance(b, str):
        return 'changed label' if a != b else 'same'
    return repair_check.change({'field': 'score'}, a, b)[0]


def _families(pool, budgets, labels=None):
    calls = pool['calls']
    tables = rank_sets.distribution(calls, budgets, labels, additive=True)
    for cost, table in tables.items():
        for name, _, selected in rank_sets.families(table):
            counts = Counter()
            for k in selected:
                counts.update(table[k])
            yield cost, name, selected, counts


def selection(data):
    """Bind every optimizer tie, the call order, the projections and the candidate inputs."""
    families = {}
    for name, pool in sorted(data['banks'].items()):
        families[name] = {f'{cost}:{strategy}': [counts.total(), _hash(keys)]
                          for cost, strategy, keys, counts in _families(pool, data['budgets'])}
    return dict(inputs_sha256=_hash(data), families=families)


def _ordered(pool, cost, labels):
    hits = [i for i, r in enumerate(pool['calls'][:cost], 1) if labels[r['call']]]
    first = hits[0] if hits else ''
    return dict(detecting=int(bool(hits)), detection=str(int(bool(hits))),
                mean_calls=str(first or cost), first_if_detected=str(first), hit_min=len(hits), hit_max=len(hits))


def _summary(info, total, choice):
    return info | dict(sets=total, **{k: choice[k] for k in ('detecting', 'detection', 'mean_calls',
                                              'first_if_detected', 'hit_min', 'hit_max')})


def _mean(seq):
    values = list(seq)
    return sum(values, Fraction())/len(values)


def averages(rows):
    """Average branches within a patch before weighting patches or repositories."""
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for r in rows:
        for group in (['controls'] if r['role'] == 'control' else ['repairs', r['kind']]):
            key = r['cohort'], group, r['calls'], r['menu'], r['strategy']
            groups[key][r['repository']][r['patch']].append(r)
    for (cohort, group, cost, menu, strategy), repos in sorted(groups.items()):
        patches = [rs for repo in repos.values() for rs in repo.values()]
        def rate(rs):
            return _mean(Fraction(r['detection']) for r in rs)
        det = _mean(map(rate, patches))
        equal = _mean(_mean(map(rate, repo.values())) for repo in repos.values())
        loo = [_mean(rate(rs) for k, repo in repos.items() if k != omit for rs in repo.values())
               for omit in repos] if len(repos) > 1 else []
        yield dict(cohort=cohort, group=group, calls=cost, menu=menu, strategy=strategy,
                   patches=len(patches), repositories=len(repos),
                   exposed=sum(any(r['changed'] for r in rs) for rs in patches),
                   detection=str(det), probability=f'{float(det):.6f}', equal_repository=str(equal),
                   omit_one_low=str(min(loo)) if loo else '', omit_one_high=str(max(loo)) if loo else '',
                   mean_calls=str(_mean(_mean(Fraction(r['mean_calls']) for r in rs) for rs in patches)))


def evaluate(data, observed, receipt):
    if (receipt['inputs_sha256'] != _hash(data) or data['panels'].keys() != observed.keys()
            or data['banks'].keys() != receipt['families'].keys()):
        raise ValueError('input or paired comparison coverage differs')
    pairs, summary = [], []
    for name, panel in sorted(data['panels'].items()):
        info = dict(panel=name, **{k: panel[k] for k in ('cohort', 'repository', 'patch', 'kind', 'role', 'field')})
        answers = observed[name]
        entered = {}
        for bank in panel['menus'].values():
            pool = data['banks'][bank]
            for r in pool['calls']:
                k = r['call']
                signature = _hash({f: v for f, v in pool['requests'][k].items() if f not in pool['omitted']})
                if entered.setdefault(k, signature) != signature:
                    raise ValueError(f'{name}: same ID, different input')
        if entered.keys() != answers.keys():
            raise ValueError(f'{name}: missing or extra paired call')
        signals = {}
        for k, sig in sorted(entered.items()):
            a, b = answers[k]
            result = change(panel['field'], a, b)
            alarm = int(result not in ('same', 'both unscored'))
            signals[k] = alarm
            pairs.append(info | dict(call=k, entered=sig, parent=a, fixed=b, result=result, alarm=alarm))
        for menu, bank in sorted(panel['menus'].items()):
            pool = data['banks'][bank]
            labels = {r['call']: signals[r['call']] for r in pool['calls']}
            statuses = Counter(change(panel['field'], *answers[k]) for k in labels)
            row = info | dict(task=pool['task'], menu=menu, n=len(labels), changed=sum(labels.values()),
                              both_unscored=statuses['both unscored'], gained=statuses['gained'], lost=statuses['lost'])
            verified = {}
            for cost, strategy, keys, counts in _families(pool, data['budgets'], labels):
                verified[f'{cost}:{strategy}'] = [counts.total(), _hash(keys)]
                stats, _ = repair_check.first_alarm(counts, cost)
                summary.append(_summary(row | dict(calls=cost, strategy=strategy), counts.total(), stats))
            if verified != receipt['families'][bank]:
                raise ValueError(f'{bank}: labels affected selection')
            if menu != 'original':
                for cost in data['budgets']:
                    summary.append(_summary(row | dict(calls=cost, strategy='ordered'), 1, _ordered(pool, cost, labels)))
    return {'probe-pairs': pairs, 'probe-summary': summary, 'probe-means': list(averages(summary))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all', action='store_true', help='include secondary strata, costs and individual comparisons')
    args = parser.parse_args()
    stamp = check_data.load('probe-receipt.json')
    results = evaluate(check_data.load('probe-inputs.json'), check_data.load('probe-outcomes.json'), stamp['selection'])
    if {k: _hash(v) for k, v in results.items()} != stamp['tables']:
        raise ValueError('paired generation comparison differs from evidence')
    print('Verified paired development changes. One paired scalar input costs one call per revision.')
    for table, columns in [('probe-means', 'cohort group calls menu strategy patches exposed probability'),
                           ('probe-summary', 'cohort panel calls menu strategy n changed detection mean_calls')]:
        if table == 'probe-summary' and not args.all:
            break
        print(columns.replace(' ', '\t'))
        for r in results[table]:
            if args.all or (r['calls'] == 5 and r['group'] in ('repairs', 'controls')):
                print('\t'.join(str(r[k]) for k in columns.split()))


if __name__ == '__main__':
    main()
