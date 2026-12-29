# SPDX-License-Identifier: MIT
"""Retrospective upper bounds. Do not select test IDs from these outcomes."""

from . import call_sets, transfer_check


def ceilings(inputs, series, sets, summary):
    maxima = {(r['pool'], r['calls']): r['objective'] for r in sets if r['strategy'] == 'flags and units'}
    observed = {(r['pool'], r['calls'], r['task'], r['series'], r['resolution'], r['strategy']): r for r in summary}
    for pool, info in sorted(inputs['pools'].items()):
        alarms, targets = transfer_check._bits(info['calls'], series[pool])
        scores = call_sets.by_score(info['calls'], 'flags_units', alarms, max(inputs['budgets']))
        for group, bits in zip(series[pool], targets, strict=True):
            if group['series'] == 'post':
                # No positive targets: silence is the expected result here.
                if any(group['detected'].values()):
                    raise ValueError('unexpected alarm on unchanged releases')
                continue
            mask = sum(bits.values())
            available = sum(bool(ids) for ids in group['detected'].values())
            for cost in inputs['budgets']:
                tag = pool, cost, group['task'], group['series'], group['resolution']
                uniform = observed[*tag, 'uniform']
                rule = observed[*tag, 'flags and units']
                maximum = maxima[pool, cost]
                # At each input coverage, count all ties for the highest
                # possible number of distinct targets. Do not retain any IDs.
                frontier = {}
                for (n, score), counts in scores.items():
                    if n != cost:
                        continue
                    for hits, count in counts.items():
                        k = (hits & mask).bit_count()
                        best, ties = frontier.get(score, (-1, 0))
                        if k >= best:
                            frontier[score] = k, count + (ties if k == best else 0)
                attainable, coverage = max((best, score) for score, (best, _) in frontier.items())
                if (attainable != uniform['best'] or max(frontier) != maximum
                        or frontier[maximum][0] != rule['best'] or available < attainable):
                    raise ValueError(f'{tag}: inconsistent detection ceiling')
                yield dict(pool=pool, calls=cost, task=group['task'], series=group['series'], resolution=group['resolution'],
                           targets=len(bits), in_pool=available, feasible=attainable, best_tie=rule['best'], worst_tie=rule['worst'],
                           no_alarm=len(bits)-available, budget_loss=available-attainable, rule_loss=attainable-rule['best'],
                           tie_range=rule['best']-rule['worst'], max_states=maximum, states_at_ceiling=coverage,
                           minimum_states_lost=maximum-coverage, sets_at_ceiling_with_most_states=frontier[coverage][1])
