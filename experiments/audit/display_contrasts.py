# SPDX-License-Identifier: MIT
"""Post hoc display contrasts. A common MESA build is a counterfactual, not evidence."""

from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import combinations

from .enclosure import Interval, enclose, lower, upper
from .fingerprint_fit import ROUNDING, _edges
from .fingerprint_models import MESA, REYNOLDS, predict

_ARCHIVE = 'MESA archived displays'
_SOURCES = ('MESA Figure 2', 'MESA Figure 6', _ARCHIVE)
_STEP = D('0.1')


@dataclass(frozen=True, slots=True)
class _Window:
    # The display requires lo < common offset + x·slope changes < hi.
    case: str
    x: dict
    lo: Interval
    hi: Interval


def _extreme(op, values):
    return Interval(op(v.lo for v in values), op(v.hi for v in values))


def _offset(windows, term=None, change=0):
    lows, highs = [], []
    for w in windows:
        if term is None:
            lows.append(w.lo)
            highs.append(w.hi)
        else:
            shift = w.x[term]*change
            lows.append(w.lo-shift)
            highs.append(w.hi-shift)
    return _extreme(max, lows), _extreme(min, highs)


def _increasing(windows, term):
    for a, b in combinations(windows, 2):
        if a.x[term] == b.x[term]:
            continue
        if a.x[term].lo < b.x[term].lo:
            a, b = b, a
        yield a, b, a.x[term]-b.x[term]


def _witness(windows, half, lo, hi):
    """Use a strict interior offset. If necessary, intersect along each box axis."""
    if lo.hi < hi.lo:
        return '', '', 0 if lo.hi < 0 < hi.lo else (lo.hi+hi.lo)/2
    for term, width in half.items():
        left, right = -width, width
        for a, b, dx in _increasing(windows, term):
            left = max(left, ((a.lo-b.hi)/dx).hi)
            right = min(right, ((a.hi-b.lo)/dx).lo)
            if left >= right:
                break
        if left < right:
            change = (left+right)/2
            # Recheck all rows, including equal predictors. A pairwise pass is insufficient.
            low, high = _offset(windows, term, change)
            if low.hi < high.lo:
                return term, change, (low.hi+high.lo)/2
    return '', '', ''


def _women(windows, beta):
    """Project the unrestricted two-slope region, not the half-digit box."""
    # A free parental coefficient gives each history group its own intercept.
    groups = [[w for w in windows if w.x['parental_history'] == enclose(h)] for h in (0, 1)]
    lows, highs, knots = [], [], []
    for group in groups:
        for a, b, dx in _increasing(group, 'hscrp'):
            lows.append((a.lo-b.hi)/dx)
            highs.append((a.hi-b.lo)/dx)
            # The lower or upper intercept envelope can switch rows only here.
            knots.extend(((a.lo-b.lo)/dx, (a.hi-b.hi)/dx))
    lo, hi = _extreme(max, lows), _extreme(min, highs)
    if lo.hi >= hi.lo:
        raise ValueError('no certified interior for the Table 6 log-hsCRP projection')
    # The parental slope is the difference of the intercepts. Its extrema
    # occur at endpoints or knots of these piecewise linear envelopes.
    left, right = [], []
    for change in (lo, hi, *knots):
        if change.hi < lo.lo or change.lo > hi.hi:
            continue
        (l0, u0), (l1, u1) = (_offset(g, 'hscrp', change) for g in groups)
        left.append((l1-u0+beta['parental_history']).lo)
        right.append((u1-l0+beta['parental_history']).hi)
    return (lower((lo+beta['hscrp']).lo), upper((hi+beta['hscrp']).hi),
            lower(min(left)), upper(max(right)))


def _summary(task, source, policy, windows, equation):
    limits = equation.limits()
    half = {k: limits['slope:'+k].hi for k in equation.beta
            if any(w.x[k] != windows[0].x[k] for w in windows[1:])}
    lo, hi = _offset(windows)
    excluded = defaultdict(list)
    gaps = []
    # Minimum common-offset width over the whole slope box, including i=j.
    width = min((w.hi-w.lo).lo for w in windows)
    for a, b in combinations(windows, 2):
        # Shared slopes multiply DIFFERENCES, not two independent row errors.
        radius = sum((enclose(h)*(a.x[k]-b.x[k]).abs_max() for k, h in half.items()
                      if a.x[k] != b.x[k]), enclose(0))
        gap = _extreme(max, (a.lo-b.hi, b.lo-a.hi))
        width = min(width, (-gap-radius).lo)
        excess = (gap-radius).lo
        if excess > 0:
            excluded[a.case].append(b.case)
            gaps.append((excess, a.case, b.case))
    term, change, offset = ('', '', '') if gaps else _witness(windows, half, lo, hi)
    status = ('excluded by pair' if gaps else 'every slope vector in box' if width > 0 else
              'interior witness' if offset != '' else 'indeterminate')
    bounds = _women(windows, equation.beta) if task == 'Reynolds-Women' else ('',)*4
    weakest = min(gaps) if gaps else None
    n = len(windows)
    return dict(task=task, source=source, policy=policy, step_pp=_STEP, n=n,
                distinct_predictors=len({tuple(w.x[k] for k in equation.beta) for w in windows}),
                varying_terms=';'.join(half), pairs=n*(n-1)//2, excluded_pairs=len(gaps),
                exclusions='; '.join(f'{a} vs {", ".join(bs)}' for a, bs in excluded.items()),
                smallest_excess_log_hazard=lower(weakest[0]) if weakest else '',
                weakest_exclusion=' vs '.join(weakest[1:]) if weakest else '',
                printed_slopes_offset_lower=lower(lo.lo), printed_slopes_offset_upper=upper(hi.hi),
                worst_box_offset_width_lower=lower(width), box_status=status,
                witness_slope_term=term, witness_slope_change=change, witness_log_hazard_offset=offset,
                free_log_hscrp_slope_lower=bounds[0], free_log_hscrp_slope_upper=bounds[1],
                free_parental_slope_lower=bounds[2], free_parental_slope_upper=bounds[3])


def _observations(data, task, sources):
    for source in sources:
        for case, profile, display in data[task, source][0]:
            if source == _ARCHIVE and not 45 <= profile['age'] <= 84:
                continue  # Age-eligible archive, not the narrower synthetic CAC range.
            label = f'archive:{case}' if source == _ARCHIVE else str(case)
            yield source, label, predict(task, profile), D(str(display))


def rows(data):
    """Compare existing tenths only. The nested MESA subsets reuse the same observations."""
    for task, equation in (MESA | REYNOLDS).items():
        sources = _SOURCES if task in MESA else ('paper',)
        scopes = (sources, sources[1:]) if task == 'MESA-CHD' else (sources,)
        with localcontext(prec=65):
            observations = list(_observations(data, task, sources))
        for policy in ROUNDING:
            with localcontext(prec=65):
                windows = defaultdict(list)
                for source, case, model, display in observations:
                    low, high = _edges(display, _STEP, policy)
                    windows[source].append(_Window(case, model.factors, low-model.z, high-model.z))
            for subset in scopes:
                name = ('counterfactual only: '+'; '.join(subset)+' (archive age 45-84)' if task in MESA
                        else 'paper: Appendix C' if task == 'Reynolds-Men' else 'paper: Table 6')
                selected = [w for src in subset for w in windows[src]]
                with localcontext(prec=65):
                    result = _summary(task, name, policy, selected, equation)
                yield result
