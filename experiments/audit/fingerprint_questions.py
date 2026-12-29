# SPDX-License-Identifier: MIT
"""One-step minimax questions for a finite set of display hypotheses."""

from collections import Counter, defaultdict
from itertools import combinations

from .fingerprint_fit import display_range


def matrix(predictions, step, policies):
    return {case: {name+'/'+rule: display_range(p, step, rule)
                   for name, p in model.scores.items() for rule in policies}
            for case, model in predictions.items()}


def _worst(bounds):
    # The maximum overlap of closed integer-bin ranges occurs at a left edge.
    if all(a == b for a, b in bounds):
        return max(Counter(a for a, _ in bounds).values())
    return max(sum(a <= x <= b for a, b in bounds) for x, _ in bounds)


def question(matrix, labels, *, common=False):
    """Minimize the largest possible reply group; count guaranteed pair separations."""
    labels = sorted(labels)
    pairs = list(combinations(labels, 2))
    result = dict(candidates=labels, menu_size=len(matrix), pairs=[], next=None,
                  sum_separated=0, sum_worst=0, worst_left=len(labels), separated=0)
    if not pairs or common:
        result['pairs'] = [dict(left=a, right=b, separating_inputs=0, witness='') for a, b in pairs]
        result['sum_worst'] = len(matrix)*len(labels)
        return result
    counts = Counter()
    first = {}
    best = None
    for case in sorted(matrix):
        row = matrix[case]
        worst = _worst([row[k] for k in labels])
        separated = 0
        for pair in pairs:
            a, b = pair
            if row[a][1] < row[b][0] or row[b][1] < row[a][0]:
                counts[pair] += 1
                first.setdefault(pair, case)
                separated += 1
        result['sum_separated'] += separated
        result['sum_worst'] += worst
        key = worst, -separated, case
        if separated and (best is None or key < best):
            best = key
            result.update(next=case, worst_left=worst, separated=separated)
    result['pairs'] = [dict(left=a, right=b, separating_inputs=counts[a, b], witness=first.get((a, b), ''))
                       for a, b in pairs]
    return result


def _paths(matrix, labels, trial, history=()):
    case = trial['next']
    if not case:
        for name in sorted(labels):
            yield dict(candidate=name, queries=len(history), remaining=len(labels),
                       survivors=';'.join(sorted(labels)), transcript=';'.join(history))
        return
    groups = defaultdict(list)
    for name in labels:
        low, high = matrix[case][name]
        if low != high:
            raise ValueError(f'{case}: ambiguous synthetic display; cannot simulate a unique answer')
        groups[low].append(name)
    for answer, group in sorted(groups.items()):
        # A question already asked is constant within this group. It cannot
        # separate another pair, so retaining the matrix does not repeat it.
        follow = question(matrix, group) if len(group) > 1 else {'next': None}
        yield from _paths(matrix, group, follow, (*history, f'{case}={answer}'))


def experiment(task, predictions, steps):
    """Exhaustive closed-catalog exercise. These are not independent builds."""
    for step in steps:
        full = matrix(predictions, step, ('nearest', 'truncate'))
        if any(lo != hi for row in full.values() for lo, hi in row.values()):
            raise ValueError(f'{task}: one or more fixed menu bins could not be decided')
        for mode in ('nearest', 'either'):
            labels = sorted(k for k in next(iter(full.values())) if mode == 'either' or k.endswith('/nearest'))
            trial = question(full, labels)
            paths = list(_paths(full, labels, trial))
            tag = dict(task=task, step_pp=step, policy=mode)
            pairs = trial['pairs']
            summary = dict(**tag, inputs=len(full), candidates=len(labels), pairs=len(pairs),
                           separable=sum(bool(p['separating_inputs']) for p in pairs),
                           first=trial['next'] or '', worst_left=trial['worst_left'], first_separated=trial['separated'],
                           uniform_sum_worst=trial['sum_worst'], uniform_sum_separated=trial['sum_separated'],
                           max_queries=max(r['queries'] for r in paths), singletons=sum(r['remaining']==1 for r in paths))
            yield summary, [tag | r for r in pairs], [tag | r for r in paths]
