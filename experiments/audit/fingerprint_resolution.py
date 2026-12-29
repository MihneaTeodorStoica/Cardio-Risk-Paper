# SPDX-License-Identifier: MIT
"""An extra input-resolution diagnostic, outside the fixed comparison menu."""

from decimal import Decimal as D, ROUND_CEILING, localcontext

from .enclosure import enclose
from .fingerprint_fit import display_range
from .fingerprint_models import predict, transform

TASK = 'Reynolds-Women'
PAIR = ('hybrid', 'extrapolated')
STEP = D('0.1')


def _index(root, scale, low, high):
    def clip(x):
        i = int((x*scale).to_integral_value(rounding=ROUND_CEILING))
        return min(high*scale+1, max(low*scale, i))
    if clip(root.lo) != clip(root.hi):
        raise ValueError('pressure switch too close to a grid knot to classify')
    return clip(root.lo)


def refine(bank):
    """Invert each half-up edge, not just the two scores at the reported point."""
    base = bank['requests']['0:center']
    low, high = (bank['fields']['sbp'][k] for k in ('low', 'high'))
    endpoints = [predict(TASK, base | {'sbp': x}).scores for x in (low, high)]
    log_span = (enclose(high)/low).ln()
    roots = []
    # z is affine in log(SBP) with a positive slope for both hypotheses.
    domain = []
    values = []
    for key in PAIR:
        left, right = (transform(v[key]) for v in endpoints)
        if left.hi >= right.lo:
            raise ValueError('expected rising Reynolds pressure line')
        domain.append((left, right))
        values.extend(display_range(v[key], STEP, 'nearest') for v in endpoints)
    if any(a != b for a, b in values):
        raise ValueError('ambiguous pressure endpoint')
    edge = min(a for a, _ in values)+STEP/2
    while edge < max(b for _, b in values):
        cut = transform(edge)
        roots.append(tuple(low*(log_span*(cut-a)/(b-a)).exp() for a, b in domain))
        edge += STEP
    grids = []
    with localcontext(prec=60):
        for places in range(7):
            scale = 10**places
            intervals = []
            for pair in roots:
                i, j = sorted(_index(root, scale, low, high) for root in pair)
                if i < j:
                    intervals.append((i, j))
            # Count distinct grid readings even if several display edges differ.
            end = count = 0
            for i, j in sorted(intervals):
                count += max(0, j-max(i, end))
                end = max(j, end)
            grids.append(dict(decimals=places, pressures=(high-low)*scale+1, distinguishing=count))
            if not count:
                continue
            pressure = D(min(intervals)[0])/scale
            p = base | {'sbp': float(pressure)}
            values = predict(TASK, p).scores
            bins = {key: display_range(values[key], STEP, 'nearest') for key in PAIR}
            if any(a != b for a, b in bins.values()) or len(set(bins.values())) != 2:
                raise ValueError('pressure witness did not reproduce both claimed displays')
            return dict(task=TASK, inputs=p, grids=grids, step_pp=str(STEP), policy='nearest',
                        display_pp={k: str(v[0]) for k, v in bins.items()},
                        bounds_pp={k: [str(values[k].lo), str(values[k].hi)] for k in PAIR})
    raise ValueError('no separating pressure in the supported precision range')
