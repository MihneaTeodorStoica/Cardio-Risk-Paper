# SPDX-License-Identifier: MIT
"""Conditional results about the named formulas, not about unevaluated software."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from itertools import product

from . import versions
from .band_stats import RAW, TENTH, WHOLE, number
from .cutoffs import effective_cut
from .registry import FIELDS, SPECS

# Printed survival, Plus survival, printed minus Omnibus mean. Appendix 7 and
# the two product specifications use the same log-predictor parameterization.
PCE = {('female', 'white'): ('0.9665', '0.96652', '0.0017'),
       ('female', 'african_american'): ('0.9533', '0.95334', '0.0019'),
       ('male', 'white'): ('0.9144', '0.91436', '-0.0016'),
       ('male', 'african_american'): ('0.8954', '0.89536', '-0.0025')}


def _log_ends(name):
    return [number(FIELDS['PCE-2013'][name][edge]).ln() for edge in ('low', 'high')]


def pce_shifts(sex, race):
    """Include zero (printed) and both alternatives on log cumulative hazard."""
    with localcontext() as context:
        context.prec = 50
        printed, plus, offset = map(Decimal, PCE[sex, race])
        base = (plus.ln()/printed.ln()).ln()
        shifts = [RAW]
        if (sex, race) == ('female', 'african_american'):
            # Slope differences in units of 0.0001. The pressure multiplier is
            # 1 when treated, 3 otherwise. Each coordinate enters affinely.
            ends = map(_log_ends, ('age', 'total_chol', 'hdl_chol', 'sbp'))
            for a, t, h, b, smoke, dm, k in product(*ends, (0, 1), (0, 1), (1, 3)):
                delta = (a - 4*t + 4*h - 2*a*h - 2*(smoke+dm) - (3+k*a)*b) / 10000
                shifts.extend((base + delta, base + delta + offset))
        else:
            shifts.extend((base, base + offset))
        return min(shifts), max(shifts)


def prevent_shifts(task, sex, diabetes):
    """Corrected minus old on log odds. Missing HbA1c makes the shift zero."""
    opts = SPECS[task]['options']
    coef = versions._coefficients()
    field = opts['outcome'] + '_' + sex
    dm, other = (number(coef[opts['model'], label][field]) for label in ('hba1c_dm', 'hba1c_no_dm'))
    slope = (dm-other) * (2*diabetes-1)
    shifts = [RAW] + [(number(FIELDS[task]['hba1c'][end])-Decimal('5.3')) * slope for end in ('low', 'high')]
    return min(shifts), max(shifts)


def preimage(cut, shift, *, logit):
    """Solve T(score) + shift = T(cut), with inputs and output in percent."""
    if not shift:
        return cut
    with localcontext() as context:
        context.prec = 50
        q = cut/100
        if logit:
            return 100*q / (q + (1-q)*shift.exp())
        return 100 * (1 - ((1-q).ln()*(-shift).exp()).exp())


def windows(task, scope, cuts, pairs, limits):
    logit = task != 'PCE-2013'
    low, high = limits
    for step, cut in product((RAW, TENTH, WHOLE), map(number, cuts)):
        boundary = effective_cut(cut, step)
        left = preimage(boundary, high, logit=logit).quantize(Decimal('0.000001'), rounding=ROUND_FLOOR)
        right = preimage(boundary, low, logit=logit).quantize(Decimal('0.000001'), rounding=ROUND_CEILING)
        inside = different = 0
        for pair in pairs:
            possible = left <= pair.left < right
            discordant = any((x >= boundary) != (pair.left >= boundary) for x in pair.right)
            if discordant and not possible:
                raise ValueError(f'{task}/{pair.case}: crossing outside the formula window')
            inside += possible
            different += discordant
        yield dict(task=task, scope=scope, step_pp=step, cut=cut, effective_cut_pp=boundary,
                   scale='log odds' if logit else 'log cumulative hazard', min_shift=low, max_shift=high,
                   lower_inclusive_pp=left, upper_exclusive_pp=right, n=len(pairs), outside=len(pairs)-inside,
                   same_inside=inside-different, different_inside=different)
