# SPDX-License-Identifier: MIT
"""Resolve undecided QRISK3 pressure cells for the original piecewise chord."""

from decimal import Context, Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from functools import cache
from itertools import groupby
from operator import itemgetter

from .cutoffs import effective_cut
from .enclosure import Interval


_DOWN = Context(prec=64, rounding=ROUND_FLOOR)
_UP = Context(prec=64, rounding=ROUND_CEILING)
# A unit cell needs at most 60 halvings. Its endpoints and the witness
# midpoint have at most 3 integer and 61 fractional digits, all exact.
_RESOLUTION = D('1e-18')


def _reference(z, b, pivot):
    @cache
    def score(x):
        offset = x - pivot
        lo, hi = (b.lo, b.hi) if offset >= 0 else (b.hi, b.lo)
        # Decimal exp rounds to nearest. Take the adjacent outward value
        # at each exponential. Survival decreases as the hazard increases.
        h_min = _DOWN.next_minus(_DOWN.exp(_DOWN.fma(lo, offset, z.lo)))
        h_max = _UP.next_plus(_UP.exp(_UP.fma(hi, offset, z.hi)))
        s_min = _DOWN.next_minus(_DOWN.exp(h_max.copy_negate()))
        s_max = _UP.next_plus(_UP.exp(h_min.copy_negate()))
        return Interval(_DOWN.fma(-100, s_max, 100), _UP.fma(-100, s_min, 100))

    return score


def _chord(score, start, end):
    left, right = score(start), score(end)

    def at(x):
        if x == start:
            return left
        if x == end:
            return right
        # Both weights are nonnegative on the original chord.
        a, b = end - x, x - start
        lo = _DOWN.fma(a, left.lo, _DOWN.multiply(b, right.lo))
        hi = _UP.fma(a, left.hi, _UP.multiply(b, right.hi))
        return Interval(_DOWN.divide(lo, end - start), _UP.divide(hi, end - start))

    return at


def _switch(score, cut, low, high, strict):
    """Bracket the first upper-band pressure in order of increasing score.

    Clip to the low-score end for all upper, the high-score end for all
    below. The latter is not proof of agreement at the closed endpoint.
    """
    first, last = score(low), score(high)
    if first.lo >= cut and (strict or last.lo >= cut):
        return Interval(low, low)
    if last.hi < cut and (strict or first.hi < cut):
        return Interval(high, high)
    if not strict:
        return Interval(min(low, high), max(low, high))
    if last.lo == last.hi == cut:
        return Interval(high, high)

    def refine(a, b, edge=0):
        while abs(b - a) > _RESOLUTION:
            mid = (a + b) / 2
            p = score(mid)
            if p.lo == p.hi == cut:
                return mid, mid
            if p.hi < cut:
                a = mid
            elif p.lo >= cut:
                b = mid
            elif not edge:
                # The input enclosure can straddle the cut. Locate both
                # edges of the uncertainty instead of choosing a side.
                return refine(a, mid, -1)[0], refine(mid, b, 1)[1]
            elif edge < 0:
                b = mid
            else:
                a = mid
        return a, b

    a, b = refine(low, high)
    return Interval(min(a, b), max(a, b))


def _side(p, cut):
    if p.hi < cut:
        return False
    if p.lo >= cut:
        return True
    return None


def _resolve(reference, chord, slope, start, cut, chord_cut):
    end = start + 1
    low, high = (end, start) if slope.hi < 0 else (start, end)
    strict = slope.hi < 0 or slope.lo > 0
    r = _switch(reference, cut, low, high, strict)
    c = _switch(chord, chord_cut, low, high, strict)
    # The two scores have the same monotonicity. Their discordant set
    # has length equal to the distance between the clipped switches.
    lower = max(D(0), r.lo - c.hi, c.lo - r.hi)
    upper = max(D(0), r.hi - c.lo, c.hi - r.lo)
    result = dict(verdict='unresolved', direction='', width_lower_mmHg=lower, width_upper_mmHg=upper,
                  reference_switch_lower_mmHg=r.lo, reference_switch_upper_mmHg=r.hi,
                  chord_switch_lower_mmHg=c.lo, chord_switch_upper_mmHg=c.hi,
                  witness_mmHg='', witness_location='', reference_lower_pp='', reference_upper_pp='',
                  chord_lower_pp='', chord_upper_pp='')
    for side, x in (('left', start), ('right', end)):
        raw, shown = _side(reference(x), cut), _side(chord(x), chord_cut)
        result[side+'_verdict'] = ('unresolved' if raw is None or shown is None else
                                   'agreement' if raw == shown else 'disagreement')
    # Try the interior of the gap first. An isolated endpoint mismatch
    # has zero width but still refutes agreement on this closed cell.
    middle = (max(r.lo, c.lo) + min(r.hi, c.hi)) / 2
    for x in (middle, start, end):
        p, q = reference(x), chord(x)
        raw, shown = _side(p, cut), _side(q, chord_cut)
        if raw is None or shown is None:
            continue
        if raw != shown:
            result.update(verdict='disagreement', direction='up' if shown else 'down', witness_mmHg=x,
                          witness_location='interior' if start < x < end else 'endpoint',
                          reference_lower_pp=p.lo, reference_upper_pp=p.hi,
                          chord_lower_pp=q.lo, chord_upper_pp=q.hi)
            break
        if upper == 0 and x == r.lo:
            result['verdict'] = 'agreement'
            break
    return result


def evaluate(data, old_rows):
    """Return one certificate per previously unresolved closed 1 mmHg cell."""
    origin, _, spacing = data['plan']['sbp']
    lines = {r['curve']: r for r in data['curves'] if r['task'] == 'QRISK3'}
    undecided = (r for r in old_rows if r['verdict'] == 'unresolved')
    rows = []
    with localcontext(_DOWN):
        for name, runs in groupby(undecided, itemgetter('curve')):
            line = lines[name]
            slope = Interval(*map(D, line['b']))
            score = _reference(Interval(*map(D, line['z'])), slope, line['pivot'])
            for run in runs:
                cut, display = D(run['cut_pp']), D(run['display_pp'])
                boundary = effective_cut(cut, display)
                for i in range(int(run['start']), int(run['end'])):
                    left = origin + (i - origin) // spacing * spacing
                    right = left + spacing
                    chord = _chord(score, D(left), D(right))
                    key = dict(curve=name, cut_pp=cut, display_pp=display, start=i, end=i + 1,
                               chord_start=left, chord_end=right, chord_cut_pp=boundary)
                    rows.append(key | _resolve(score, chord, slope, D(i), cut, boundary))
    return rows
