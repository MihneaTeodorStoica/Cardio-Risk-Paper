# SPDX-License-Identifier: MIT
"""Check real-equation certificates on continuous input intervals, without fitting."""

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
import io
from itertools import groupby
from math import comb, isqrt

from . import check_data, cutoffs
from .enclosure import DOWN, Interval, enclose, lower, upper


@dataclass(frozen=True, slots=True)
class Curve:
    """Log cumulative hazard equals z + b times displacement from the pivot."""
    z: Interval
    b: Interval
    pivot: int
    logarithmic: bool

    def hazard(self, x):
        offset = (x / self.pivot).ln() if self.logarithmic else x - self.pivot
        return (self.z + self.b * offset).exp()

    def score(self, x):
        return 100 * (1 - (-self.hazard(x)).exp())

    def derivatives(self, x):
        """Enclose derivatives 2 through 4 using the product rule in log hazard."""
        h, b = self.hazard(x), self.b
        u = b * (1-h)
        t = int(self.logarithmic)
        v = b*b*h
        second = u-t
        third = (u-2*t)*second - v
        fourth = (u-3*t)*third - v*(2*u-3*t+b)
        scale = 100*h*(-h).exp()*b
        results = []
        for factor in (second, third, fourth):
            if t:
                scale = scale/x
            value = scale*factor
            if t:
                value = value/x
            elif not results:
                # The cap applies to every intercept, even outside the controls.
                cap = self.global_max()
                value = Interval(max(cap.copy_negate(), value.lo), min(cap, value.hi))
            results.append(Interval(lower(value.lo), upper(value.hi)))
        return tuple(results)

    def global_max(self):
        if self.logarithmic:
            raise ValueError('global pressure cap requires an affine log hazard')
        return upper((100 * enclose(self.b.abs_max()) * self.b.abs_max() / 3).hi)


def polynomial(curve, start, end, degree):
    """A finite difference inside each continuous line. Keep the clipping cap."""
    order = degree + 1
    step = enclose(end-start) / order
    values = [curve.score(start + j*step) for j in range(order+1)]
    contrast = sum((-1)**j * comb(order, j) * v for j, v in enumerate(values))
    cap = min(min(v.lo, 100-v.hi) for v in values)
    return lower(max(D(0), min(cap, contrast.abs_min() / (2**order))))


def _ceil_root(n, d):
    """Exact ceil(sqrt(n/d)); equality does not force another segment."""
    return isqrt((n-1)//d)+1 if n else 0


@dataclass(frozen=True, slots=True)
class Slab:
    start: int
    end: int
    score: Interval
    second: Interval
    third: Interval
    fourth: Interval

    def forced(self, degree):
        # The order-r finite difference divided by step**r is an rth
        # derivative at an interior point. Bound that contrast on every line.
        r = degree+1
        derivative = (self.second, self.third, self.fourth)[degree-1]
        contrast = DOWN.divide(derivative.abs_min()*(self.end-self.start)**r, (2*r)**r)
        return lower(max(D(0), min(self.score.lo, 100-self.score.hi, contrast)))

    def record(self):
        length2 = (self.end-self.start)**2
        return dict(start=self.start, end=self.end, score_lo_pp=self.score.lo, score_hi_pp=self.score.hi,
                    second_lo=self.second.lo, second_hi=self.second.hi,
                    third_lo=self.third.lo, third_hi=self.third.hi,
                    fourth_lo=self.fourth.lo, fourth_hi=self.fourth.hi,
                    affine_lower_pp=self.forced(1), quadratic_lower_pp=self.forced(2),
                    cubic_lower_pp=self.forced(3),
                    chord_middle_lower_pp=lower(3*length2*self.second.abs_min()/32),
                    chord_upper_pp=upper(length2*self.second.abs_max()/8))


def slabs(curve, start, end, step):
    for a in range(start, end, step):
        x = Interval(D(a), D(a+step))
        p = curve.score(x)
        yield Slab(a, a+step, Interval(lower(p.lo), upper(p.hi)), *curve.derivatives(x))


def regions(grid, error):
    """Count forced internal knots on disjoint open blocks, not network units."""
    # Stored derivative bounds and tolerances are integer multiples of 1e-14.
    scale = 10**14
    e = int(error*scale)
    if e <= 0 or e != error*scale:
        raise ValueError('error must be a positive multiple of 1e-14 pp')
    required, witnesses = [0], [[]]
    sufficient = 0
    for j, last in enumerate(grid):
        length = last.end-last.start
        sufficient += max(1, _ceil_root(int(last.second.abs_max()*scale)*length**2, 8*e))
        best, chosen = required[-1], witnesses[-1]
        lo, hi = last.second.lo, last.second.hi
        for i in range(j, -1, -1):
            first = grid[i]
            if first.score.lo <= error or first.score.hi >= 100-error:
                break  # clipping could invalidate the affine lower bound on this block
            lo, hi = min(lo, first.second.lo), max(hi, first.second.hi)
            if lo <= 0 <= hi:
                break
            m = int(max(lo, -hi)*scale)
            need = _ceil_root(m*(last.end-first.start)**2, 16*e) - 1
            if required[i]+need > best:
                best, chosen = required[i]+need, witnesses[i]+[(first.start, last.end, need)]
        required.append(best)
        witnesses.append(chosen)
    if required[-1]+1 > sufficient:
        raise ValueError('inconsistent piece bounds')
    return dict(error_pp=error, necessary_pieces=required[-1]+1, sufficient_chords=sufficient,
                open_blocks=';'.join(f'{a}:{b}:{k}' for a, b, k in witnesses[-1]))


def _guards(data):
    plan = data['plan']
    for rule, limits in sorted(data['bands'].items()):
        for cut in map(D, limits['cuts']):
            for step in map(D, plan['display_pp']):
                for err in map(D, plan['errors_pp']):
                    left, right = cutoffs.guard(cut, step, err)
                    yield dict(rule=rule, age_min=limits['ages'][0], age_max=limits['ages'][1], cut_pp=cut,
                               display_pp=step, error_pp=err, below_exclusive_pp=left, above_inclusive_pp=right)


def _pressure(curve, grid, cut, steps):
    # Use the same error envelope at all pressures, including shared knots.
    start, end = grid[0].start, grid[-1].end
    error = max(s.record()['chord_upper_pp'] for s in grid)
    cells = [curve.score(Interval(D(i), D(i+1))) for i in range(start, end)]
    for step in map(D, steps):
        left, right = cutoffs.guard(cut, step, error)
        sides = ('below' if p.hi < left else 'above' if p.lo >= right else 'unresolved' for p in cells)
        a = start
        for side, run in groupby(sides):
            n = sum(1 for _ in run)
            yield dict(cut_pp=cut, display_pp=step, error_pp=error, start=a, end=a+n, cells=n, verdict=side)
            a += n


def evaluate(data):
    with localcontext() as ctx:
        # Between interval operations the tabulated 14-place decimals are
        # combined only with small integers and exact terminating quotients.
        ctx.prec = 60
        plan = data['plan']
        curves, bounds, pieces, pressure = [], [], [], []
        for r in data['curves']:
            start, end, step = plan[r['axis']]
            q = r['task'] == 'QRISK3'
            curve = Curve(Interval(*map(D, r['z'])), Interval(*map(D, r['b'])), r['pivot'], not q)
            grid = list(slabs(curve, start, end, step))
            if grid[-1].end != end:
                raise ValueError('incomplete input grid')
            key = dict(curve=r['curve'], task=r['task'], axis=r['axis'], scope=r['scope'], sex=r['sex'],
                       age_min=r['age_min'], age_max=r['age_max'], bp_treated=r['bp_treated'],
                       smoker=r['smoker'], diabetes=r['diabetes'])
            tag = dict(curve=r['curve'])
            intervals = [tag | s.record() for s in grid]
            bounds.extend(intervals)
            pieces.extend(tag | regions(grid, e) for e in map(D, plan['errors_pp']))
            m = Interval(min(s.second.lo for s in grid), max(s.second.hi for s in grid)).abs_min()
            forced = {}
            for d, name in enumerate(('affine_lower_pp', 'quadratic_lower_pp', 'cubic_lower_pp'), 1):
                forced[name] = max(polynomial(curve, start, end, d), max(s[name] for s in intervals))
            curves.append(key | forced | dict(
                full_chord_middle_lower_pp=lower(3*(end-start)**2*m/32),
                grid_upper_pp=max(s['chord_upper_pp'] for s in intervals),
                all_other_inputs_upper_pp=upper(curve.global_max()*step**2/8) if q else ''))
            if q:
                cut, = data['bands']['qrisk']['cuts']
                pressure.extend(tag | row for row in _pressure(curve, grid, D(cut), plan['display_pp']))
        return {'domain-curves': curves, 'domain-intervals': bounds, 'domain-pieces': pieces,
                'domain-guards': list(_guards(data)), 'domain-pressure': pressure}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--curve', help='show the bounds and witnesses for a curve ID from domain-curves.csv')
    args = parser.parse_args()
    results = evaluate(check_data.load('domain-inputs.json'))
    for name, rows in results.items():
        stream = io.StringIO()
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
        if stream.getvalue().encode() != check_data.checked_bytes(name+'.csv'):
            raise ValueError(f'{name}: certificate differs from the stored evidence')
    print('Verified continuous real-equation bounds from stored slope and intercept enclosures.')
    print('QRISK3: retain development/ClinRisk.md. Not clinical tolerances or fitted errors.')
    curves = {r['curve']: r for r in results['domain-curves']}
    if args.curve:
        if args.curve not in curves:
            parser.error('unknown curve ID')
        for name, rows in results.items():
            for r in rows:
                if r.get('curve') == args.curve:
                    print(name, *(f'{k}={v}' for k, v in r.items()), sep='\t')
    else:
        print('task\taxis\terror_pp\tmost necessary pieces on a line\twitness')
        grouped = {}
        for r in results['domain-pieces']:
            c = curves[r['curve']]
            key = c['task'], c['axis'], r['error_pp']
            if key not in grouped or r['necessary_pieces'] > grouped[key]['necessary_pieces']:
                grouped[key] = r
        for key, r in grouped.items():
            print(*key, r['necessary_pieces'], r['curve'], sep='\t')


if __name__ == '__main__':
    main()
