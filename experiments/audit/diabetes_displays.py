# SPDX-License-Identifier: MIT
"""Post hoc display feasibility on known SCORE2-Diabetes answers, not a scoring rule.

For a score x and a displayed tenth y, the pre-rounding bias b must lie
between y - x - .05 and y - x + .05 pp. Restrict b to [-.05, .05] so the
switch falls within each tenth. Direct rounding uses 0; half-up first to
hundredths and then to tenths switches at .045, equivalent to b = .005.
Positive slack means an interior match, negative means impossible, and zero
requires checking ties. Use decimal representations of the supplied scores.
"""

from collections import Counter, defaultdict
from decimal import Decimal
from typing import NamedTuple

from .gates import fingerprint

_HALF = Decimal('.05')
_TENTH = Decimal('.1')
_TWICE = Decimal('.005')
_PREFIX = {'graphical abstract': 'figure', 'paper': 'paper', 'U-Prevent Diabetes': 'form'}
_ANY = 'any per claim'


class _Window(NamedTuple):
    case: str
    display: Decimal
    low_score: Decimal
    high_score: Decimal
    lower: Decimal
    upper: Decimal


def _sweep(windows):
    """Find the first best open interval and the best possible deterministic ties."""
    starts, ends = defaultdict(Counter), defaultdict(Counter)
    active = 0
    for w in windows:
        active += w.lower < -_HALF <= w.upper
        if abs(w.lower) <= _HALF:
            starts[w.lower][w.high_score] += 1
        if abs(w.upper) <= _HALF:
            ends[w.upper][w.low_score] += 1
    n = len(windows)
    best = tied = (n + 1,)
    left = -_HALF
    for b in sorted({-_HALF, _HALF, *starts, *ends}):
        if left < b:
            best = min(best, (n - active, left, b))
        # At a boundary, a start needs a tie up and an end needs a tie down.
        # Allow either choice per score, but never both at an identical score.
        up, down = starts[b], ends[b]
        entering = up.total()
        tied = min(tied, (n - active - entering + (up & down).total(), b))
        active += entering - down.total()
        left = b
    missed, lo, hi = best
    cases = ';'.join(w.case for w in windows if w.lower >= hi or w.upper <= lo)
    return dict(min_open_misses=missed, best_open_lower_pp=lo, best_open_upper_pp=hi,
                open_missed_cases=cases, min_misses_with_ties=min(missed, tied[0]),
                improving_tie_pp=tied[1] if tied[0] < missed else '')


def _summary(claims, values, method):
    windows = []
    repeated = []
    adjacent = []
    for key, answers in claims.items():
        scores = values[key]
        choices = scores.values() if method == _ANY else (scores[method],)
        low, high = min(choices), max(choices)
        # Each choice permits a .1-wide interval. Overlap makes their union
        # exactly the window below, not an interpolation between calculators.
        if high - low >= _TENTH:
            raise ValueError('SCORE2-Diabetes score alternatives no longer overlap within a tenth')
        for y, cases in answers.items():
            case = '/'.join(cases)
            windows.append(_Window(case, y, low, high, y - high - _HALF, y - low + _HALF))
            adjacent.append((_TENTH - min(abs(y-x) for x in choices), case))
        if len(answers) > 1:
            # Even allow *different* thresholds and calculations for these two answers.
            a, b = min(answers), max(answers)
            repeated.append((b - a - 2*_TENTH - (high - low), ';'.join(answers[a] + answers[b])))

    lower = max(-_HALF, max(w.lower for w in windows))
    upper = min(_HALF, min(w.upper for w in windows))
    lower_cases = ';'.join(w.case for w in windows if w.lower == lower) or 'bias limit'
    upper_cases = ';'.join(w.case for w in windows if w.upper == upper) or 'bias limit'
    # A monotone display needs strict order between different answers. A
    # grid-preserving rule also needs each answer to be an adjacent tenth.
    # In the relaxed row order is the worst separation over all choices.
    order, *pair = min(((b.low_score - a.high_score, a.case, b.case)
                        for a in windows for b in windows if a.display < b.display), default=('',))
    room, case = min(adjacent)
    gap, reused = max(repeated, default=('', ''))
    return dict(parameters=method, inputs=len(claims), claims=len(windows),
                lower_bias_pp=lower, lower_cases=lower_cases, upper_bias_pp=upper, upper_cases=upper_cases,
                direct_slack_pp=min(-lower, upper), two_stage_slack_pp=min(_TWICE-lower, upper-_TWICE),
                **_sweep(windows), order_margin_pp=order, order_pair=';'.join(pair),
                adjacent_margin_pp=room, adjacent_case=case, conflicting_inputs=len(repeated),
                separate_threshold_gap_pp=gap, conflict_pair=reused)


def rows(groups):
    """Count each (normalized input, answer) once; keep contradictory claims.

    The joint scopes are counterfactuals, not additional observations. The
    'any per claim' row relaxes the requirement for one calculation throughout.
    It does not identify a build or change any underlying score.
    A positive adjacency margin requires at least one score choice strictly
    less than .1 pp from each answer. A positive separate-threshold gap
    rules out the conflicting pair even with two independent switches.
    """
    values, observations = {}, {}
    for name, group in groups.items():
        observations[name] = []
        for i, profile, expected, scores in group:
            key = fingerprint(profile)
            if key not in values:
                values[key] = {m: Decimal(str(x)) for m, x in scores.items()}
            observations[name].append((key, Decimal(str(expected)), f'{_PREFIX[name]}:{i}'))
    methods = (*next(iter(values.values())), _ANY)
    scopes = [(name,) for name in groups] + [('graphical abstract', 'U-Prevent Diabetes'), tuple(groups)]
    for scope in scopes:
        claims = defaultdict(dict)
        for name in scope:
            for key, y, case in observations[name]:
                claims[key].setdefault(y, []).append(case)
        n = sum(len(observations[name]) for name in scope)
        for method in methods:
            yield dict(target=' + '.join(scope), observations=n, **_summary(claims, values, method))
