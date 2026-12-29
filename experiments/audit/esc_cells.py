# SPDX-License-Identifier: MIT
"""Post hoc analysis of grouped SCORE2 inputs. Counts are of cells, not people."""

from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import product
import math

from . import esc_figure, esc_steps, reconcile
from .comparisons import TOL, cuts_for
from .registry import PROTOCOL, SPECS


def printed_score(task, p):
    beta, survival, center, scales = reconcile.CHART[task, p['sex']]
    a, b = scales[reconcile.REGIONS.index(p['region'])]
    lp = math.sumprod(reconcile._terms(p, task == 'SCORE2-OP'), beta)
    return -100*math.expm1(-math.exp(a+b*(lp-center+math.log(-math.log(survival)))))


def corners(p):
    # Printed inclusive endpoints, not the next category's lower bounds.
    # Holding HDL fixed makes the non-HDL displacement the total-C displacement.
    for age, pressure, lipid in product((-2.5, 1.5), (-10, 9), (-.5, .4)):
        yield p | dict(age=p['age']+age, sbp=p['sbp']+pressure,
                       total_chol=round(p['total_chol']+lipid, 1))


def _summary(task, scope, rows, score, examples):
    cuts = PROTOCOL['bands'][scope]['cuts']
    counts = {name: Counter() for name in ('printed', 'source')}
    split, changed = defaultdict(set), defaultdict(set)
    nearest = dict.fromkeys(counts, math.inf)
    exceptions = []
    for i, p, label, values, color, article in rows:
        label_band = bisect_right(cuts, label)
        ambiguous = any(abs(label-cut) <= .5 for cut in cuts)
        if label_band != color:
            exceptions.append(str(i))
        vertices = tuple(corners(p))
        for name, c in counts.items():
            raw = values[name]
            if abs(raw-score(name, p)) > TOL:
                raise ValueError(f'{task} {i}: inconsistent midpoint calculation')
            band = bisect_right(cuts, raw)
            agrees = math.floor(raw+.5) == label
            c['integer_misses'] += not agrees
            c['band_from_integer_up'] += label_band > band
            c['band_from_integer_down'] += label_band < band
            c['interval_touches_cut'] += ambiguous
            if color != band:
                changed[name].add(i)
                c['color_up'] += color > band
                c['color_down'] += color < band
                c['color_change_matching_integer'] += agrees
                c['color_change_touches_cut'] += ambiguous
                c['at_lower_cut'] += min(color, band) == 0
                c['at_upper_cut'] += max(color, band) == 2
            # Both linear predictors are affine separately in age, pressure and
            # cholesterol. The calibrated risk is monotone in this predictor.
            scores = [score(name, v) for v in vertices]
            low, high = min(scores), max(scores)
            lo, hi = bisect_right(cuts, low), bisect_right(cuts, high)
            nearest[name] = min(nearest[name], *(abs(x-cut) for x in (low, high) for cut in cuts))
            if lo != hi:
                split[name].add(i)
            c['lower_than_color_possible'] += lo < color
            c['higher_than_color_possible'] += hi > color
            c['spans_both_cuts'] += hi-lo == 2
            c['color_at_extreme'] += color in (lo, hi)
            if label_band != color:
                # Illustrate each inconsistent legend entry at the middle
                # completed age, holding non-HDL and all other factors fixed.
                q = p | dict(age=math.floor(p['age']))
                examples.append(dict(task=task, case=i, parameters=name, region=p['region'], sex=p['sex'],
                                     smoker=p['smoker'], age=q['age'], hdl_mmol_l=q['hdl_chol'],
                                     non_hdl_mmol_l=round(q['total_chol']-q['hdl_chol'], 1), sbp=q['sbp'],
                                     article_integer=article, guideline_integer=label, number_band=label_band,
                                     color_band=color, midpoint_pp=raw,
                                     minus_one_mmhg_pp=score(name, q | dict(sbp=q['sbp']-1)),
                                     first_pp=score(name, q),
                                     plus_one_mmhg_pp=score(name, q | dict(sbp=q['sbp']+1))))
    fields = ('integer_misses', 'band_from_integer_up', 'band_from_integer_down', 'interval_touches_cut',
              'color_up', 'color_down', 'color_change_matching_integer', 'color_change_touches_cut',
              'at_lower_cut', 'at_upper_cut', 'lower_than_color_possible', 'higher_than_color_possible',
              'spans_both_cuts', 'color_at_extreme')
    for name, c in counts.items():
        other = 'source' if name == 'printed' else 'printed'
        yield dict(task=task, scope=scope, parameters=name, cells=len(rows), lower_cut=cuts[0], upper_cut=cuts[1],
                   number_color_conflicts=';'.join(exceptions), **{k: c[k] for k in fields},
                   multiple_bands=len(split[name]), split_in_both=len(split[name] & split[other]),
                   split_only_here=';'.join(map(str, sorted(split[name]-split[other]))),
                   different_color_in_both=len(changed[name] & changed[other]),
                   different_color_only_here=';'.join(map(str, sorted(changed[name]-changed[other]))),
                   nearest_endpoint_to_cut_pp=nearest[name])


def analyze(task, grid, article, score, examples, steps):
    """Use the same cell IDs across both parameter sets and both publications."""
    groups = defaultdict(list)
    scopes = {tuple(PROTOCOL['bands'][key]['cuts']): key for key in SPECS[task]['bands']}
    for (i, p, label, values), color in zip(grid, esc_figure.observed(task, grid, article), strict=True):
        scope = scopes[tuple(cuts_for(task, p['age']))]
        groups[scope].append((i, p, label, values, color, article[i]))
    for scope in SPECS[task]['bands']:
        yield from _summary(task, scope, groups[scope], score, examples)
        steps.extend(esc_steps.analyze(task, scope, groups[scope], score))
