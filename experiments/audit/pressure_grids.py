# SPDX-License-Identifier: MIT
"""Compare uniform and blockwise uniform interpolation of QRISK3 pressure lines."""

from decimal import Decimal as D

from .domain_bounds import Curve, _ceil_root
from .enclosure import NEAREST, UNIT, UP, Interval, enclose, upper


def _shape(h):
    return (h * (1-h) * (-h).exp()).abs_max()


def _peaks():
    # The derivative of h(1-h)exp(-h) has the sign of h² - 3h + 1.
    # Enclose the correctly rounded square root between its two neighbors.
    root = NEAREST.sqrt(D(5))
    radical = Interval(NEAREST.next_minus(root), NEAREST.next_plus(root))
    for h in ((3-radical)/2, (3+radical)/2):
        yield h, _shape(h)


_PEAKS = tuple(_peaks())


def _cell_caps(curve, start, end):
    """Bound |p''| in units of 1e-14 pp/mmHg² on each closed 1 mmHg cell."""
    b = curve.b.abs_max()
    scale = UP.multiply(100, UP.multiply(b, b))
    caps = []
    for x in range(start, end):
        h = curve.hazard(Interval(D(x), D(x+1)))
        # |p''| = 100 b² |h(1-h)exp(-h)|. At h=1 the absolute value is zero.
        peak = max(_shape(enclose(h.lo)), _shape(enclose(h.hi)))
        for point, value in _PEAKS:
            if point.lo <= h.hi and h.lo <= point.hi:
                peak = max(peak, value)
        caps.append(int(UP.divide(upper(UP.multiply(scale, peak)), UNIT)))
    return caps


def _bound(product, chords):
    return upper(UP.divide(UP.multiply(product, UNIT), 8*chords**2))


def _grids(curve, start, caps, budgets):
    """Minimize chords only among integer-boundary blocks with one cap per block.

    Each run a:b:k denotes the knots a + j(b-a)/k, j = 0,...,k. Runs
    share endpoints, so a connected grid has one more knot than chords.
    """
    states = []
    for label, error in budgets:
        if not error.is_finite() or error <= 0 or error != upper(error):
            raise ValueError('error must be a positive multiple of 1e-14 pp')
        states.append((label, error, 8*int(UP.divide(error, UNIT)), [0], [(0, 0)]))

    # For every possible last block [i,j], store M(i,j) * (j-i)² in
    # integer units. All budgets and both methods use the same products.
    n = len(caps)
    products = [0]*n
    for j in range(1, n+1):
        peak = 0
        for i in range(j-1, -1, -1):
            peak = max(peak, caps[i])
            products[i] = peak*(j-i)**2
        for _, _, limit, costs, parents in states:
            # Start with one uniform block. Keep the earliest split on ties.
            best = _ceil_root(products[0], limit) or 1
            split = 0
            for i in range(1, j):
                candidate = costs[i] + (_ceil_root(products[i], limit) or 1)
                if candidate < best:
                    best, split = candidate, i
            costs.append(best)
            parents.append((split, products[split]))

    for label, error, limit, costs, parents in states:
        uniform = _ceil_root(products[0], limit) or 1
        runs = []
        worst = D(0)
        j = n
        while j:
            i, product = parents[j]
            chords = costs[j]-costs[i]
            runs.append(f'{start+i}:{start+j}:{chords}')
            worst = max(worst, _bound(product, chords))
            j = i
        yield dict(curve=curve, budget=label, error_pp=error,
                   uniform_knots=uniform+1, adaptive_knots=costs[n]+1,
                   uniform_upper_pp=_bound(products[0], uniform), adaptive_upper_pp=worst,
                   uniform_blocks=f'{start}:{start+n}:{uniform}', adaptive_blocks=';'.join(reversed(runs)))


def _target(row):
    return row['task'] == 'QRISK3' and row['axis'] == 'sbp' and row['scope'] == 'interior'


def evaluate(data, old_rows):
    """Use the original per-line guarantee separately from the common budgets."""
    start, end, _ = data['plan']['sbp']
    common = tuple(('common', D(e)) for e in data['plan']['errors_pp'])
    original = {}
    for row in old_rows:
        if _target(row):
            key = row['curve']
            if key in original:
                raise ValueError(f'duplicate pressure guarantee: {key}')
            original[key] = D(row['grid_upper_pp'])

    shared = [0]*(end-start)
    rows = []
    for r in data['curves']:
        if not _target(r):
            continue
        key = r['curve']
        if key not in original:
            raise ValueError(f'missing or reused pressure guarantee: {key}')
        curve = Curve(Interval(*map(D, r['z'])), Interval(*map(D, r['b'])), r['pivot'], False)
        caps = _cell_caps(curve, start, end)
        for i, cap in enumerate(caps):
            shared[i] = max(shared[i], cap)
        budgets = (('grid_upper_pp', original.pop(key)), *common)
        rows.extend(_grids(key, start, caps, budgets))
    if original or not rows:
        raise ValueError('unmatched QRISK3 pressure lines and guarantees')
    rows.extend(_grids('shared', start, shared, common))
    return rows
