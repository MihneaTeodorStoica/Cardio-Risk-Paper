# SPDX-License-Identifier: MIT
"""Certify and complete the centered log-product design on the fixed Framingham inputs."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial, prod

from . import adapters, bundle
from .anchor_bounds import Geometry
from .registry import decode, read_csv

SCALE = 10**24


def products(levels, p):
    # Exact decimal inputs here. Subtract their individually rounded logarithms,
    # not a rounded ratio. All fixed levels are between 1 and 320.
    with localcontext() as ctx:
        ctx.prec = 48
        logs = [Decimal(str(p[k])).ln()-Decimal(str(mid)).ln() for k, (_, mid, _) in levels.items()]
        return tuple(a*b for a, b in combinations(logs, 2))


def minor(rows, remaining):
    """Bound the determinant of SCALE times the old columns not supplied by new rows."""
    n = len(rows)
    matrix = [[round(row[j]*SCALE) for j in remaining] for row in rows]
    # Every rounded entry is within one integer of the scaled exact product.
    # Telescoping each permutation product contributes at most n (M+1)^(n-1).
    m = max(abs(x) for row in matrix for x in row)
    error = factorial(n)*n*(m+1)**(n-1)
    determinant = 0
    supported = False
    for cols in permutations(range(n)):
        if any(not rows[i][remaining[j]] for i, j in enumerate(cols)):
            continue
        supported = True
        inversions = sum(a > b for a, b in combinations(cols, 2))
        determinant += (-1)**inversions * prod(matrix[i][j] for i, j in enumerate(cols))
    verdict = ('independent' if abs(determinant) > error else
               'inconclusive' if supported else 'dependent')
    return verdict, determinant, error


def _gain(rows):
    """Maximum coefficient error for unit sup-norm errors in the transformed scores."""
    n = len(rows)
    a = [[Fraction(round(v*SCALE), SCALE) for v in row] + [Fraction(i == j) for j in range(n)]
         for i, row in enumerate(rows)]
    for col in range(n):
        pivot = next(i for i in range(col, n) if a[i][col])
        a[col], a[pivot] = a[pivot], a[col]
        scale = a[col][col]
        a[col] = [x/scale for x in a[col]]
        for i, row in enumerate(a):
            if i != col and row[col]:
                a[i] = [x-row[col]*y for x, y in zip(row, a[col], strict=True)]
    return float(round(max(sum(map(abs, row[n:])) for row in a), 9))


def complete(basis, candidates):
    """One observation gives at most one direction. Each new row occupies one column."""
    n = len(candidates)
    old = list(basis)
    layouts = []
    for chosen in combinations(range(n), n-len(old)):
        remaining = [j for j in range(n) if j not in chosen]
        result, det, error = minor(old, remaining)
        rows = [*old, *(candidates[i][1] for i in chosen)]
        layouts.append(dict(added=';'.join(candidates[i][0] for i in chosen), status=result,
                            scaled_minor=det, error_bound=error,
                            gain_z=_gain(rows) if result == 'independent' else ''))
    certified = [r for r in layouts if r['status'] == 'independent']
    if not certified:
        raise ValueError('could not certify a completion of the proposed size')
    best = min(r['gain_z'] for r in certified)
    for row in layouts:
        row['best'] = int(row['gain_z'] == best)
    return layouts


def write(out, panels, panel):
    ranks = list(read_csv(out / 'anchor-rank.csv'))
    details, counts = [], []
    for task, records in panels.items():
        g = Geometry(bmi=task.endswith('BMI'))
        # Only nonzero rows carry information. Retain the first example for duplicates.
        previous = []
        for r in records:
            p = adapters.entered(task, decode(r['inputs']), decode(r['units']))
            x = products(g.levels, p)
            if any(x):
                previous.append((r['source'], str(p['sex']), x, r['case']))
        for sex in ('both', '0', '1'):
            representative = '0' if sex == 'both' else sex
            candidates = []
            for key, rect in panel['rectangles'].items():
                if rect['task'] != task or rect['sex'] != representative:
                    continue
                x = products(g.levels, panel['requests'][key]['inputs'])
                if [j for j, v in enumerate(x) if v] != [len(candidates)] or x[len(candidates)] != Decimal(rect['product']):
                    raise ValueError('new input does not isolate its stated product')
                candidates.append((key, x))
            basis = {}
            for r in ranks:
                if r['task'] != task or r['sex'] != sex:
                    continue
                through = r['through']
                for src, s, x, case in previous:
                    if (s == sex or sex == 'both') and (src == through or through == 'boundary' and src == 'unit pair'):
                        basis.setdefault(x, f'{src}:{case}')
                if len(basis) != int(r['rank']) or len(candidates) != int(r['terms']):
                    raise ValueError('old upper bound or number of terms differs from the original rank analysis')
                choices = complete(basis, candidates)
                scope = dict(task=task, through=through, sex=sex)
                details.extend(scope | row for row in choices)
                best = [row for row in choices if row['best']]
                counts.append(scope | dict(terms=len(candidates), old_rank=len(basis),
                    minimum=len(candidates)-len(basis), old_directions=';'.join(basis.values()),
                    candidates=len(choices), independent=sum(row['status'] == 'independent' for row in choices),
                    inconclusive=sum(row['status'] == 'inconclusive' for row in choices),
                    best_ties=len(best), gain_z=best[0]['gain_z'], first_best=best[0]['added']))
    bundle.write_csv(out / 'interaction-layouts.csv', details)
    bundle.write_csv(out / 'interaction-minima.csv', counts)
