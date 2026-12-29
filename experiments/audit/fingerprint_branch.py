# SPDX-License-Identifier: MIT
"""Post hoc PCE branch analysis, separate from the original question menus."""

from decimal import Decimal as D, localcontext
import hashlib
from importlib.resources import files

from . import check_data
from .enclosure import enclose, upper
from .fingerprint_fit import display_range
from .fingerprint_models import _COOK, _PCE, REYNOLDS, log, predict

TASK = 'PCE-2013'
DESIGN = 'fingerprint-followup.json'
DESIGN_SHA256 = '7ebdf5c08b821881890549110c5ce082cd4adb604457868dcf17c087e24f6fcf'
STEP = D('0.1')


def _spans():
    """The derivative of the score with respect to z is at most 100/e."""
    def cap(*shifts):
        width = enclose(max(z.hi for z in shifts))-min(z.lo for z in shifts)
        return str(upper((100*width/enclose(1).exp()).hi))

    spans = {}
    for key, (printed, plus, mean) in _PCE.items():
        if key == 'female/african_american':
            continue  # Different slopes: an intercept-only bound is invalid.
        offset = (-log(D(plus))).ln() - (-log(printed.survival)).ln()
        spans[key] = cap(enclose(0), offset, offset+printed.center-D(mean))
    hybrid = (-log(REYNOLDS['Reynolds-Women'].survival)).ln()
    extrapolated = (-log(_COOK.survival)).ln()+log(D('1.25'))
    spans['Reynolds-Women/hybrid-vs-extrapolated'] = cap(hybrid, extrapolated)
    return spans


def profiles(bank):
    raw = (files(__package__)/'fixtures'/DESIGN).read_bytes()
    if hashlib.sha256(raw).hexdigest() != DESIGN_SHA256:
        raise ValueError('fingerprint follow-up design changed')
    plan = check_data.decode(raw)
    sex, race = plan['branch'].split('/')
    base = bank['requests']['0:center'] | dict(sex=sex, race=race)
    low, high, stride = plan['sbp_grid']
    for age in plan['ages']:
        for sbp in range(low, high+1, stride):
            yield base | dict(age=age, sbp=sbp)


def refine(bank):
    n = splits = 0
    best = None
    witness = None
    by_age = {}
    # All displays are on the same tenth grid. Prefer separation that is
    # least sensitive to small numerical changes near the half-tenth edges.
    with localcontext(prec=65):
        for p in profiles(bank):
            n += 1
            age = str(p['age'])
            by_age.setdefault(age, 0)
            scores = predict(TASK, p).scores
            bins = {name: display_range(value, STEP, 'nearest') for name, value in scores.items()}
            if any(a != b for a, b in bins.values()):
                raise ValueError('inconclusive PCE display on the supplemental grid')
            if len(set(bins.values())) != 3:
                continue
            splits += 1
            by_age[age] += 1
            distance = min(STEP/2-(value-bins[name][0]).abs_max() for name, value in scores.items())
            if best is None or distance > best:
                best = distance
                witness = dict(inputs=p, margin_lower_pp=str(distance),
                               display_pp={name: str(pair[0]) for name, pair in bins.items()},
                               bounds_pp={k: [str(v.lo), str(v.hi)] for k, v in scores.items()})
    return dict(task=TASK, display_step_pp=str(STEP), policy='nearest', request_count=n,
                three_way=splits, three_way_by_age=by_age, equal_slope_span_upper_pp=_spans(),
                witness=witness, design_sha256=DESIGN_SHA256)
