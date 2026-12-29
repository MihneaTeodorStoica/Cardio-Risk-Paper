# SPDX-License-Identifier: MIT
"""Exact lower bounds from existing age controls. No model fitting or new scores."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import prod

from . import check_data


@dataclass(frozen=True)
class Point:
    case: str
    age: int
    score: Fraction


def _difference(points):
    """Weights of the divided difference, including on unequally spaced ages."""
    return tuple(Fraction(1, prod(p.age-q.age for q in points if q != p)) for p in points)


def certificate(first, second=()):
    # One order d+1 difference annihilates any degree d polynomial. Two order d
    # differences cancel its common leading age coefficient across fixed lines.
    points = first + second
    weights = _difference(first) + tuple(-w for w in _difference(second))
    result = sum(w*p.score for w, p in zip(weights, points, strict=True))
    scale = sum(map(abs, weights))
    if result < 0:
        weights = tuple(-w for w in weights)
    raw = abs(result)/scale
    # Below this cap, clipping cannot help in the direction required to
    # invalidate the contrast. The opposite clipping direction is harmless.
    cap = min(p.score if w > 0 else 100-p.score for p, w in zip(points, weights, strict=True))
    return min(raw, cap), raw, cap, points, tuple(w/scale for w in weights)


def _floor(value):
    units = value*10**9 // 1
    return f'{units//10**9}.{units%10**9:09d}'


def _ids(points):
    return ';'.join(p.case for p in points)


def _breaks(task, line, triples, tolerance):
    # Earliest finish gives a maximum disjoint collection of OPEN intervals.
    bad = [r for r in triples if r[0] > tolerance]
    selected = []
    for r in sorted(bad, key=lambda x: x[3][-1].age):
        if not selected or r[3][0].age >= selected[-1][3][-1].age:
            selected.append(r)
    return dict(task=task, sex=line['fixed']['sex'], triples=len(triples), violating=len(bad),
                slope_changes_at_least=len(selected), open_intervals=';'.join(
                    f'({p[0].age},{p[-1].age})' for _, _, _, p, _ in selected),
                witness_cases='|'.join(_ids(r[3]) for r in selected),
                clipped_lower_pp=';'.join(_floor(r[0]) for r in selected))


def _eliminate(rows):
    """Project linear inequalities onto all but their first variable."""
    upper, lower, keep = [], [], []
    for (a, *terms), rhs in rows:
        if a == 0:
            keep.append((terms, rhs))
        elif a > 0:
            upper.append((a, terms, rhs))
        else:
            lower.append((-a, terms, rhs))
    # Add every upper/lower pair after scaling by positive integers.
    for a, xs, u in upper:
        for b, ys, v in lower:
            keep.append(([b*x+a*y for x, y in zip(xs, ys, strict=True)], b*u+a*v))
    return keep


def feasible(lines, degree, error, *, common, clipped):
    """Whether an error radius is attainable; no coefficients are recovered."""
    lo, hi = None, None
    for line in lines:
        if not common:
            lo, hi = None, None
        rows = []
        for point in line:
            terms = [point.age**i for i in range(degree+1)]
            if not clipped or point.score+error < 100:
                rows.append((terms, point.score+error))
            if not clipped or point.score-error > 0:
                rows.append(([-x for x in terms], error-point.score))
        for _ in range(degree):
            rows = _eliminate(rows)
        for (a,), rhs in rows:
            if a == 0:
                if rhs < 0:
                    return False
                continue
            bound = Fraction(rhs, a)
            if a < 0:
                lo = bound if lo is None else max(lo, bound)
            else:
                hi = bound if hi is None else min(hi, bound)
        if lo is not None and hi is not None and lo > hi:
            return False
    return True


def _sharpness(task, lines, degree, singles, mixed):
    for common in (False, True):
        candidates = singles+mixed if common else singles
        for clipped in (False, True):
            column = 0 if clipped else 1
            best = max(candidates, key=lambda x: x[column])
            radius = best[column]
            attained = feasible(lines, degree, radius, common=common, clipped=clipped)
            yield dict(task=task, degree=degree, lines=len(lines),
                       leading='common' if common else 'separate', output='clipped' if clipped else 'raw',
                       lower_pp=_floor(radius), exact_lower_pp=str(radius),
                       status='minimum' if attained else 'lower bound only',
                       cases=_ids(best[3]), weights=';'.join(map(str, best[4])))


def evaluate(data):
    bounds, breaks, minima = [], [], []
    tolerance = Fraction(data['tolerance_pp'])
    for entry in data['tasks']:
        t = entry['task']
        lines = [tuple(Point(case, age, Fraction(score)) for case, age, score in line['points'])
                 for line in entry['lines']]
        for degree in (1, 2):
            record = dict(task=t, degree=degree, n=sum(map(len, lines)), within_pp='', between_pp='',
                          lower_pp='', exact_lower_pp='', witness='', cases='', weights='',
                          witness_raw_pp='', witness_clip_cap_pp='')
            if not lines:
                bounds.append(record | {'witness': 'implementation unavailable'})
                continue
            singles = []
            for info, line in zip(entry['lines'], lines, strict=True):
                tests = [certificate(p) for p in combinations(line, degree+2)]
                singles.extend(tests)
                if degree == 1:
                    breaks.append(_breaks(t, info, tests, tolerance))
            best = max(singles, key=lambda r: r[0])
            record.update(within_pp=_floor(best[0]), witness='one line')
            mixed_tests = []
            if len(lines) == 2:
                pairs = product(*(combinations(line, degree+1) for line in lines))
                mixed_tests = [certificate(a, b) for a, b in pairs]
                mixed = max(mixed_tests, key=lambda r: r[0])
                record['between_pp'] = _floor(mixed[0])
                if mixed[0] > best[0]:
                    best = mixed
                    record['witness'] = 'two lines'
            minima.extend(_sharpness(t, lines, degree, singles, mixed_tests))
            lower, raw, cap, points, weights = best
            record.update(lower_pp=_floor(lower), exact_lower_pp=str(lower), cases=_ids(points),
                          weights=';'.join(map(str, weights)), witness_raw_pp=str(raw), witness_clip_cap_pp=str(cap))
            bounds.append(record)
    return bounds, breaks, minima


def project(rows, tasks, fields, specs):
    """Only constructed, accepted, unrounded implementation responses are projected."""
    found = {t: {} for t in tasks}
    for r in rows:
        case = r['case']
        if (r['origin'] != 'constructed' or r['wrapper'] != 'accepted' or
                not (case.endswith(':interior') or ':age:' in case)):
            continue
        t = r['task']
        if (r['source'] not in ('boundary', 'ClinRisk 2017 C') or r['implementation'] != 'accepted'
                or r['precision'] != 'full' or case in found[t]):
            raise ValueError(f'{t}: missing, duplicate or wrong age control')
        values = check_data.decode(r['inputs'])
        age = values.pop('age')
        score = str(r['actual_pp'])
        if type(age) is not int or not 0 <= Fraction(score) <= 100:
            raise ValueError(f'{t}: invalid age or score')
        found[t][case] = age, score, values, check_data.decode(r['units'])
    for t in tasks:
        lines = []
        if fields[t]:
            f = fields[t]['age']
            low, high = f['low'], f['high']
            for sex, label in enumerate(fields[t]['sex']['labels']):
                if specs[t]['fixed'].get('sex', sex) != sex:
                    continue
                keys = [f'{sex}:age:{low}:+0', f'{sex}:age:{low}:+1', f'{sex}:interior',
                        f'{sex}:age:{high}:-1', f'{sex}:age:{high}:+0']
                fixed, units = found[t][keys[2]][2:]
                points = []
                for key, x in zip(keys, (low, low+1, (low+high)//2, high-1, high), strict=True):
                    age, score, inputs, entered = found[t].pop(key)
                    if (age != x or inputs != fixed or entered != units or units['age'] != 'years'
                            or inputs['sex'] != label):
                        raise ValueError(f'{t}/{key}: inputs are not a fixed age line')
                    points.append([key, age, score])
                lines.append(dict(fixed=fixed, units=units, points=points))
        if found[t]:
            raise ValueError(f'{t}: extra age controls')
        yield dict(task=t, lines=lines)


def write(out, rows):
    from . import bundle, gates
    from .registry import FIELDS, PROTOCOL, SPECS, TASKS

    source = bundle.digest(out / 'comparisons.csv')
    if source != PROTOCOL['secondary']['age_controls']['comparisons_sha256']:
        raise ValueError('age analysis requires the original development comparisons')
    data = dict(comparisons_sha256=source, tolerance_pp=str(PROTOCOL['agreement']['tolerance_pp']),
                tasks=list(project(rows, TASKS, FIELDS, SPECS)))
    bounds, breaks, minima = evaluate(data)
    bundle.write_csv(out / 'approximation-bounds.csv', bounds)
    bundle.write_csv(out / 'age-breaks.csv', breaks)
    bundle.write_json(out / 'age-controls.json', data | {'results_sha256': gates.fingerprint([bounds, breaks])})
    for name, digest in PROTOCOL['secondary']['age_feasibility']['initial_sha256'].items():
        if bundle.digest(out / name) != digest:
            raise ValueError(f'initial age analysis changed: {name}')
    bundle.write_csv(out / 'age-minimax.csv', minima)


def main():
    import csv
    import hashlib
    import io
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--task', help='show the exact audit witnesses for one inventory ID')
    args = parser.parse_args()
    data = check_data.load('age-controls.json')
    bounds, breaks, minima = evaluate(data)
    raw = json.dumps([bounds, breaks], sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    if hashlib.sha256((raw+'\n').encode()).hexdigest() != data['results_sha256']:
        raise ValueError('age bounds differ from the development evidence')
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=tuple(minima[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(minima)
    if stream.getvalue().encode() != check_data.checked_bytes('age-minimax.csv'):
        raise ValueError('age feasibility differs from the development evidence')
    print('Development controls only. Maximum absolute error lower bounds in pp, rounded down.')
    print('QRISK3: see development/ClinRisk.md. Not for patient care.')
    if args.task:
        records = [r for r in bounds+breaks+minima if r['task'] == args.task]
        if not records:
            parser.error('unknown inventory task')
        print(json.dumps(records, indent=2))
    else:
        print(f'{sum(r["status"] == "minimum" for r in minima)}/{len(minima)} finite bounds attained.')
        print('task\tlinear\tquadratic')
        for left, right in zip(bounds[::2], bounds[1::2], strict=True):
            print(left['task'], left['lower_pp'] or 'unavailable', right['lower_pp'] or 'unavailable', sep='\t')


if __name__ == '__main__':
    main()
