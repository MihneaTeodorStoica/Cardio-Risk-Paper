# SPDX-License-Identifier: MIT
"""Post hoc checks on the two European charts. No inferred parameter is used for scoring."""

from collections import defaultdict
from decimal import Decimal, ROUND_HALF_DOWN, ROUND_HALF_EVEN, ROUND_HALF_UP
from itertools import combinations
import math
from struct import Struct

from . import reconcile
from .registry import unique


def order(task, grid, article):
    """A shared predictor with increasing regional maps cannot reverse strict orders."""
    groups = defaultdict(list)
    for i, p, label, _ in grid:
        profile = tuple(sorted((k, v) for k, v in p.items() if k != 'region'))
        groups[p['sex'], p['region']].append((profile, (i, article[i], label)))
    panels = {key: unique(values) for key, values in groups.items()}
    for sex in ('female', 'male'):
        for first, second in combinations(reconcile.REGIONS, 2):
            left, right = panels[sex, first], panels[sex, second]
            if not left or left.keys() != right.keys():
                raise ValueError(f'{task}: unpaired regional panels')
            for col, source in enumerate(('article', 'guideline'), 1):
                ties, reversals = 0, []
                for x, y in combinations(left, 2):
                    a, b, c, d = left[x], left[y], right[x], right[y]
                    product = (a[col]-b[col]) * (c[col]-d[col])
                    if not product:
                        ties += 1
                    elif product < 0:
                        if a[col] > b[col]:
                            a, b, c, d = b, a, d, c
                        reversals.append(f'{a[0]}:{b[0]}/{c[0]}:{d[0]}')
                yield dict(task=task, sex=sex, source=source, first=first, second=second,
                           profiles=len(left), pairs=math.comb(len(left), 2), tied_in_either=ties,
                           reversed=len(reversals), reversed_cells=';'.join(reversals))


def op_terms(p, store=float):
    """Terms in the pinned SCORE2-OP program's order, after centering."""
    age, sbp = store(p['age']-73), store(p['sbp']-150)
    chol, hdl = store(p['total_chol']-6), store(p['hdl_chol']-1.4)
    smoke, dm = p['smoker'], p['diabetes']
    return (age, dm, age*dm, smoke, age*smoke, sbp, age*sbp, chol, age*chol, hdl, age*hdl)


_SINGLE = Struct('f')


def _single(x):
    return _SINGLE.unpack(_SINGLE.pack(x))[0]


def _stored(p, program, a, b, inputs, store):
    # Simulate storage after each assignment, not single-precision arithmetic.
    raw = {k: inputs(v) if k != 'region' and k != 'sex' else v for k, v in p.items()}
    lp = store(math.sumprod(op_terms(raw, store), program.beta[0])-program.center)
    unscaled = store(1-store(program.survival)**math.exp(lp))
    scaled = store(1-math.exp(-math.exp(store(a)+store(b)*math.log(-math.log(1-unscaled)))))
    return store(100*scaled)


def _bounds(terms, beta, survival, center, a, b, *, slope_half, survival_half,
            center_half, intercept_half, scale_half):
    # Linear in each slope. Log cumulative hazard decreases with survival.
    # The positive calibration slope can move either way, depending on sign.
    z = math.sumprod(terms, beta)-center
    radius = slope_half*math.fsum(map(abs, terms))+center_half
    for direction in (-1, 1):
        endpoint = z + direction*radius + math.log(-math.log(survival-direction*survival_half))
        calibrated = a + b*endpoint + direction*(intercept_half + scale_half*abs(endpoint))
        yield -100*math.expm1(-math.exp(calibrated))


def _log_hazard(percent):
    return math.log(-math.log1p(-percent/100))


def precision(task, grid, article, programs):
    """Only exceptions left by the translated defaults. Intersect over the entire panel."""
    panels = defaultdict(list)
    for i, p, label, values in grid:
        panels[p['sex'], p['region']].append((i, p, label, values['source']))
    for (sex, region), panel in panels.items():
        exceptions = [row for row in panel if math.floor(row[3]+.5) != row[2]]
        if not exceptions:
            continue
        # Offset added to the regional intercept; all other source terms fixed.
        lower, lo_id = max((_log_hazard(y-.5)-_log_hazard(v), i) for i, _, y, v in panel)
        upper, hi_id = min((_log_hazard(y+.5)-_log_hazard(v), i) for i, _, y, v in panel)
        r = reconcile.REGIONS.index(region)
        for i, p, label, value in exceptions:
            fixed = ('', '')
            storage = ('', '', '')
            if task == 'SCORE2':
                beta, s, center, scales = reconcile.CHART[task, sex]
                box = 'printed equation'
                low, high = _bounds(reconcile._terms(p, False), beta, s, center, *scales[r],
                                    slope_half=5e-5, survival_half=5e-5, center_half=0,
                                    intercept_half=5e-5, scale_half=5e-5)
            else:
                program = programs[sex]
                a, b = program.scales[r]
                box = 'program literals'
                # Pinned OP literals: 10 decimal slopes, 8 for baseline risk,
                # 8 (men) or 7 (women) for the mean, 6 for both scales.
                args = op_terms(p), program.beta[0], program.survival, program.center, a, b
                widths = dict(slope_half=5e-11, survival_half=5e-9, scale_half=5e-7,
                              center_half=5e-9 if sex == 'male' else 5e-8)
                low, high = _bounds(*args, intercept_half=5e-7, **widths)
                fixed = tuple(_bounds(*args, intercept_half=0, **widths))
                storage = tuple(_stored(p, program, a, b, inputs, store) for inputs, store in
                                ((_single, float), (float, _single), (_single, _single)))
            yield dict(task=task, case=i, sex=sex, region=region, article=article[i], guideline=label,
                       translated_pp=value, half_digit_box=box, low_pp=low, high_pp=high,
                       gap_to_guideline_bin_pp=max(0., low-label-.5, label-.5-high),
                       fixed_intercept_low_pp=fixed[0], fixed_intercept_high_pp=fixed[1],
                       binary32_inputs_pp=storage[0], binary32_assignments_pp=storage[1],
                       binary32_both_pp=storage[2], panel_n=len(panel), shift_lower=lower,
                       lower_case=lo_id, shift_upper=upper, upper_case=hi_id)


def presentation(task, grid, article):
    """Apply one rule throughout a chart. A tie policy is a hypothesis, not a finding."""
    cells = [(Decimal(str(values['source'])), article[i], label) for i, _, label, values in grid]
    for places in range(7):
        step = Decimal(1).scaleb(-places)
        scores = [(x.quantize(step, rounding=ROUND_HALF_UP) if places else x, a, g) for x, a, g in cells]
        ties = sum(x % 1 == Decimal('.5') for x, _, _ in scores)
        for policy in (ROUND_HALF_UP, ROUND_HALF_EVEN, ROUND_HALF_DOWN):
            am = gm = 0
            for x, a, g in scores:
                displayed = x.to_integral_value(rounding=policy)
                am += displayed != a
                gm += displayed != g
            yield dict(task=task, intermediate_places=places or 'direct', final_rule=policy,
                       n=len(cells), half_integers=ties, article_misses=am, guideline_misses=gm)


def analyze(task, grid, article, programs, details):
    details['score2-order.csv'].extend(order(task, grid, article))
    details['score2-precision.csv'].extend(precision(task, grid, article, programs))
    details['score2-presentation.csv'].extend(presentation(task, grid, article))
