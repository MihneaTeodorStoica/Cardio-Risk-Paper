# SPDX-License-Identifier: MIT
"""Count tied sets exactly. Outcomes label sets but cannot affect input selection."""

from collections import Counter, defaultdict
from itertools import combinations, product

STRATEGIES = {'uniform': '', 'boundary': 'boundary', 'flags and units': 'flags_units'}


def _blocks(calls):
    groups = defaultdict(list)
    for r in calls:
        groups[r['requires'] or r['call']].append(r)
    for key, group in groups.items():
        # A standard-unit request can support several assertions for the price
        # of one call. A base without its own check needs at least one variant.
        base, = (r for r in group if r['call'] == key)
        variants = [r for r in group if r is not base]
        yield base, variants, int(base['check'] == 'partner only')


def _options(calls, criterion, alarms):
    bits = {}
    for base, variants, minimum in _blocks(calls):
        choices = []
        for n in range(minimum, len(variants)+1):
            for extra in combinations(variants, n):
                hits = covered = 0
                for row in (base, *extra):
                    hits |= alarms[row['call']]
                    if criterion:
                        for token in row[criterion].split(';'):
                            if token:
                                covered |= bits.setdefault(token, 1 << len(bits))
                choices.append((n+1, hits, covered))
        yield choices


def _by_sex(calls, criterion, alarms, limit):
    states = {(0, 0, 0): 1}
    for group in _options(calls, criterion, alarms):
        updated = states.copy()
        for size, hits, features in group:
            for (n, alarms_so_far, covered), count in states.items():
                if n + size > limit:
                    continue
                state = (n+size, alarms_so_far | hits, covered | features)
                updated[state] = updated.get(state, 0) + count
        states = updated
    totals = defaultdict(Counter)
    for (n, hits, covered), count in states.items():
        totals[n, covered.bit_count()][hits] += count
    return totals


def _maxima(by_cost_and_score):
    best = {}
    for (cost, score), counts in by_cost_and_score.items():
        if cost not in best or score > best[cost][0]:
            best[cost] = score, counts
    return best


def by_score(calls, criterion, alarms, limit, *, prune=False):
    """Count outcomes at each achievable (cost, coverage). Prune only to find maxima."""
    def groups(sex):
        table = _by_sex([r for r in calls if r['sex'] == sex], criterion, alarms, limit)
        if prune:
            # A nonmaximal score for one sex can never win at this cost split.
            return {(cost, score): counts for cost, (score, counts) in _maxima(table).items()}
        return table

    result = defaultdict(Counter)
    # Sex-specific objectives add. Alarm identities can overlap between sexes.
    for ((a, x), female), ((b, y), male) in product(groups('female').items(), groups('male').items()):
        cost = a+b
        if not 0 < cost <= limit:
            continue
        totals = result[cost, x+y]
        for first, n in female.items():
            for second, m in male.items():
                totals[first | second] += n*m
    return result


def optimal(calls, criterion, alarms, limit=None):
    """For each feasible cost, return (maximal input coverage, alarm mask counts)."""
    return _maxima(by_score(calls, criterion, alarms, len(calls) if limit is None else limit, prune=True))
