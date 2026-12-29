# SPDX-License-Identifier: MIT
"""Grade an implementation, not a population. Every finding identifies its input set."""

from collections import Counter
from decimal import Decimal, ROUND_HALF_UP
from math import fsum

from . import rectangles, worked
from .port_cases import REFUSED

KINDS = ('validation', 'intake', 'units', 'missing', 'numeric', 'interaction', 'bands')
STATES = ('match', 'different', 'blocked', 'indeterminate')


def _validate(suite, answers, step):
    if answers.keys() != suite.requests.keys():
        missing = sorted(suite.requests.keys() - answers.keys())
        extra = sorted(answers.keys() - suite.requests.keys())
        raise ValueError(f'expected one answer per request; missing {len(missing)} {missing[:2]}, '
                         f'unexpected {len(extra)} {extra[:2]}')
    for key, value in answers.items():
        if suite.requests[key]['kind'] == 'intake':
            if value not in ('eligible', 'ineligible', 'unknown'):
                raise ValueError(f'{key}: expected eligible, ineligible or unknown')
        elif value != REFUSED:
            if type(value) not in (int, float) or not 0 <= value <= 100:
                raise ValueError(f'{key}: expected a percentage from 0 to 100 or "refused"')
            if step and Decimal(str(value)) % Decimal(step):
                raise ValueError(f'{key}: answer is not a multiple of {step} pp')


def _difference(different):
    return 'different' if different else 'match'


def _numeric(expected, observed, tolerance, step):
    if observed == REFUSED:
        return dict(status='blocked')
    if step:
        decision, gap = worked.interval(expected, observed, Decimal(step))
        return dict(status={'compatible': 'match', 'disagree': 'different', 'indeterminate': 'indeterminate'}[decision],
                    outside_interval_pp=gap)
    delta = Decimal(str(observed)) - Decimal(str(expected))
    return dict(status=_difference(abs(delta) > Decimal(str(tolerance))), signed_pp=float(delta))


def _movement(left, right, cuts):
    crossed = [c for c in cuts if (left >= c) != (right >= c)]
    return ('unchanged' if not crossed else 'up' if right > left else 'down'), crossed


def _bands(expected, observed, cuts, step):
    left, right = Decimal(str(expected)), Decimal(str(observed))
    if step and any(abs(right-Decimal(str(c))) <= Decimal(step)/2 for c in cuts):
        return dict(status='indeterminate', reason='display interval touches a cutoff')
    direction, crossed = _movement(left, right, cuts)
    result = dict(status=_difference(bool(crossed)), direction=direction, crossed=crossed)
    if not step:
        shown = [v.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP) for v in (left, right)]
        after, _ = _movement(*shown, cuts)
        result['at_tenths'] = after
    return result


def _contrast(expected, observed, tolerance, step):
    """Four scores have four error allowances. A common shift cancels."""
    def mixed(values):
        center, a, b, joint = (Decimal(str(v)) for v in values)
        return (joint - b) - (a - center)

    target, actual = mixed(expected), mixed(observed)
    delta = actual - target
    result = dict(expected_contrast_pp=float(target))
    if not step:
        return result | dict(status=_difference(abs(delta) > 4*Decimal(str(tolerance))),
                             contrast_pp=float(actual), contrast_difference_pp=float(delta))
    # Each rounded input has a closed bin. Respect the 0 and 100 percent boundaries.
    half = Decimal(step)/2
    bins = [(max(0, Decimal(str(x))-half), min(100, Decimal(str(x))+half)) for x in observed]
    lo = mixed([bins[i][side] for i, side in enumerate((0, 1, 1, 0))])
    hi = mixed([bins[i][side] for i, side in enumerate((1, 0, 0, 1))])
    status = 'indeterminate' if target in (lo, hi) else _difference(not lo < target < hi)
    return result | dict(status=status, contrast_interval_pp=[float(lo), float(hi)])


def _grade(check, expected, actual, tolerance, step):
    if check.kind == 'intake':
        return dict(status=_difference(expected != actual))
    if check.kind in ('validation', 'missing', 'units'):
        if len(actual) == 1:
            refused = expected[0] == REFUSED
            if refused or check.kind == 'validation' or actual[0] == REFUSED:
                return dict(status=_difference(refused != (actual[0] == REFUSED)),
                            expected_acceptance=not refused, accepted=actual[0] != REFUSED)
            # Missing optional fields must select the correct numerical branch as well.
            return _numeric(expected[0], actual[0], tolerance, step)
        if REFUSED in actual:
            return dict(status='blocked' if actual[0] == actual[1] else 'different', reason='unit-pair refusal')
        if step:
            gap = abs(Decimal(str(actual[0])) - Decimal(str(actual[1])))
            return dict(status='indeterminate' if gap == Decimal(step) else _difference(gap > Decimal(step)))
        return _numeric(actual[0], actual[1], tolerance, step)
    if REFUSED in actual:
        return dict(status='blocked', reason='score refused')
    if check.kind == 'numeric':
        return _numeric(expected[0], actual[0], tolerance, step)
    if check.kind == 'bands':
        return _bands(expected[0], actual[0], check.detail['cuts'], step)
    if 'product' in check.detail:
        panel = dict(requests=dict.fromkeys(check.ids), tolerance_pp=tolerance,
                     rectangles={'pair': dict(corners=check.ids, product=check.detail['product'])})
        bounds = rectangles.evaluate(panel, dict(zip(check.ids, actual, strict=True)), step)['pair']
        status = {'alarm': 'different', 'compatible': 'match', 'unbounded': 'indeterminate'}[bounds['status']]
        return dict(status=status, interaction_interval=[bounds['lower'], bounds['upper']])
    return _contrast(expected, actual, tolerance, step)


def _summary(checks):
    counts = Counter((r['kind'], r['status']) for r in checks.values())
    groups = {k: {s: counts[k, s] for s in STATES} for k in KINDS}
    errors = {r['ids'][0]: r['signed_pp'] for r in checks.values() if r['kind'] == 'numeric' and 'signed_pp' in r}
    numeric = None
    if errors:
        worst = max(errors, key=lambda k: abs(errors[k]))
        numeric = dict(n=len(errors), mean_signed_pp=fsum(errors.values()) / len(errors),
                       mae_pp=fsum(map(abs, errors.values())) / len(errors),
                       max_abs_pp=abs(errors[worst]), worst_id=worst, worst_signed_pp=errors[worst])
    movements = Counter()
    for r in checks.values():
        if r['kind'] == 'bands' and 'direction' in r:
            movements[r['direction']] += 1
            if 'at_tenths' in r and r['direction'] != r['at_tenths']:
                movements['created' if r['direction'] == 'unchanged' else 'hidden'] += 1
    decisions = [r for r in checks.values() if 'accepted' in r]
    return dict(by_kind=groups, numeric=numeric,
                unexpected_acceptances=sum(r['accepted'] and not r['expected_acceptance'] for r in decisions),
                unexpected_refusals=sum(not r['accepted'] and r['expected_acceptance'] for r in decisions),
                unit_pairs=sum(r['kind'] == 'units' and len(r['ids']) == 2 for r in checks.values()),
                bands={k: movements[k] for k in ('up', 'down', 'unchanged', 'hidden', 'created')})


def report(suite, answers, step=''):
    _validate(suite, answers, step)
    checks = {}
    for key, c in suite.checks.items():
        expected = [suite.expected[i] for i in c.ids]
        observed = [answers[i] for i in c.ids]
        result = _grade(c, expected, observed, suite.tolerance, step)
        checks[key] = dict(kind=c.kind, ids=c.ids, **c.detail, **result)
    summary = _summary(checks)
    if step:
        for k in ('hidden', 'created'):
            summary['bands'].pop(k)
    return dict(format='portcheck-report-v1', task=suite.task, scope=suite.meta['scope'],
                version=suite.meta['version'], comparator=suite.meta['comparator'],
                source_sha256=suite.meta['development_sha256'], limitations=suite.meta['limitations'],
                tolerance_pp=None if step else suite.tolerance, display_step_pp=float(step) if step else None,
                population_rules=suite.meta['population']['rules'] if any(c.kind == 'intake' for c in suite.checks.values()) else None,
                population_scope=suite.meta['population_scope'],
                band_rules=suite.meta['bands'], summary=summary, checks=checks, batch=suite.batch(),
                expected=suite.expected, observed=answers,
                ok=all(row['status'] == 'match' for row in checks.values()))
