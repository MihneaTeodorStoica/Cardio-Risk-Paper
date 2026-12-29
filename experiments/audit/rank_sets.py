# SPDX-License-Identifier: MIT
"""Exact small-suite selection. A family is a predicate on the inputs, not a sampled winner."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, gcd, lcm
from operator import add, or_

from . import call_sets

STRATEGIES = ('uniform', 'boundary', 'flags and units', 'rank', 'balanced')


def _primitive(x, y, z):
    divisor = gcd(x, y, z)
    if not divisor:
        return ()
    if (x or y or z) < 0:
        divisor = -divisor
    return x//divisor, y//divisor, z//divisor


def direction(age, sbp, center):
    if age is None or sbp is None:
        return ()
    u = Fraction(str(age)) - Fraction(str(center['age']))
    v = Fraction(str(sbp)) - Fraction(str(center['sbp']))
    scale = lcm(u.denominator, v.denominator, (u*v).denominator)
    return _primitive(int(u*scale), int(v*scale), int(u*v*scale))


def _extend(space, vector):
    # The canonical state is the zero space, a primitive line direction,
    # a primitive plane normal, or all of Q^3. There is no intercept.
    if not vector or space[0] == 3:
        return space
    if space[0] == 0:
        return (1, *vector)
    rank, x, y, z = space
    a, b, c = vector
    if rank == 2:
        return (3,) if x*a+y*b+z*c else space
    normal = _primitive(y*c-z*b, z*a-x*c, x*b-y*a)
    return (2, *normal) if normal else space


def _options(calls, labels, merge, limit):
    bits = {}

    def tokens(text):
        mask = 0
        for token in text.split(';'):
            if token:
                mask |= bits.setdefault(token, 1 << len(bits))
        return mask

    flags = {r['call']: tokens(r['flags_units']) for r in calls}
    flag_mask = (1 << len(bits))-1
    bits.clear()
    edges = {r['call']: tokens(r['boundary']) << flag_mask.bit_length() for r in calls}
    groups = []
    for base, variants, minimum in call_sets._blocks(calls):
        choices = Counter({(0, 0, (), 0): 1})
        for n in range(minimum, min(len(variants)+1, limit)):
            for extra in combinations(variants, n):
                mask = hit = 0
                vectors = set()
                for r in (base, *extra):
                    key = r['call']
                    mask |= flags[key] | edges[key]
                    if labels is not None:
                        hit = merge(hit, labels[key])
                    if any(r['direction']):
                        vectors.add(tuple(r['direction']))
                choices[n+1, mask, tuple(sorted(vectors)), hit] += 1
        groups.append(choices)
    return flag_mask, groups


def _by_sex(calls, labels, merge, limit):
    flag_mask, groups = _options(calls, labels, merge, limit)
    # After the last occurrence, a token cannot overlap a later call. Keep
    # its contribution to the count but retire its identity from the key.
    future = [0]*(len(groups)+1)
    for i in reversed(range(len(groups))):
        mask = future[i+1]
        for _, tokens, _, _ in groups[i]:
            mask |= tokens
        future[i] = mask
    extend = cache(_extend)
    states = {(0, 0, 0, 0, (0,), 0): 1}
    result = [[] for _ in range(limit+1)]
    totals = Counter()
    for i, group in enumerate(groups, 1):
        updated = defaultdict(int)
        for (size, tokens, vectors, signal), multiplicity in group.items():
            for (n, c, b, used, space, hits), count in states.items():
                cost = n+size
                if cost > limit:
                    continue
                more = tokens & ~used
                coverage = c + (more & flag_mask).bit_count()
                boundary = b + more.bit_count() - (coverage-c)
                span = space
                for v in vectors:
                    span = extend(span, v)
                label = merge(hits, signal)
                if cost == limit:
                    # No more calls fit: there is exactly one empty continuation.
                    totals[cost, coverage, span[0], boundary, label] += count*multiplicity
                else:
                    updated[cost, coverage, boundary, (used | tokens) & future[i], span, label] += count*multiplicity
        states = updated
    for (n, c, b, _, space, hits), count in states.items():
        totals[n, c, space[0], b, hits] += count
    for (n, c, r, b, hits), count in totals.items():
        result[n].append((c, r, b, hits, count))
    return result


def distribution(calls, budgets, labels=None, *, additive=False):
    """Label by alarm-ID union (challenges) or number of changed requests (pairs)."""
    keys = {r['call'] for r in calls}
    if len(keys) != len(calls) or (labels is not None and keys != labels.keys()):
        raise ValueError('duplicate or unpaired call IDs')
    if any(r['sex'] not in ('female', 'male') for r in calls) or not budgets or min(budgets) < 1:
        raise ValueError('invalid sex or budget')
    merge = add if additive else or_
    first, second = (_by_sex([r for r in calls if r['sex'] == sex], labels, merge, max(budgets))
                     for sex in ('female', 'male'))
    tables = {}
    for budget in budgets:
        table = defaultdict(Counter)
        for n in range(budget+1):
            for c, r, b, hits, count in first[n]:
                for x, y, z, others, multiplicity in second[budget-n]:
                    table[c+x, r+y, b+z][merge(hits, others)] += count*multiplicity
        if not table:
            raise ValueError(f'no feasible sets at cost {budget}')
        if not any(r['requires'] or r['check'] == 'partner only' for r in calls):
            if sum(h.total() for h in table.values()) != comb(len(calls), budget):
                raise ValueError('incomplete feasible-set enumeration')
        tables[budget] = table
    return tables


def families(table):
    """Choose on the support of (C, R, B) alone. Integer products avoid rounded ties."""
    cmax, rmax, bmax = map(max, zip(*table))

    def balanced(key):
        c, r, _ = key
        # All comparisons share the denominator max(1,Cmax)*max(1,Rmax).
        x = (c if cmax else 1)*max(1, rmax)
        y = (r if rmax else 1)*max(1, cmax)
        return min(x, y), x+y

    optimum = max(map(balanced, table))
    for name in STRATEGIES:
        selected = []
        for key in sorted(table):
            c, r, b = key
            if (name == 'uniform' or (name == 'boundary' and b == bmax)
                    or (name == 'flags and units' and c == cmax) or (name == 'rank' and r == rmax)
                    or (name == 'balanced' and balanced(key) == optimum)):
                selected.append(key)
        yield name, (cmax, rmax, bmax), selected
