# SPDX-License-Identifier: MIT
"""Intersect display constraints across rows of one build; never fit each row separately."""

from dataclasses import dataclass
from decimal import Decimal as D, ROUND_DOWN, ROUND_HALF_UP, localcontext
from functools import lru_cache

from .enclosure import Interval, enclose
from .fingerprint_models import Prediction, log, score, transform

ROUNDING = {'nearest': ROUND_HALF_UP, 'truncate': ROUND_DOWN}


def display_range(p, step, policy):
    """All increments are powers of ten. Both rules include the lower edge."""
    rnd = ROUNDING[policy]
    lo, hi = p.lo.quantize(step, rounding=rnd), p.hi.quantize(step, rounding=rnd)
    if policy == 'truncate':
        # Finite cumulative hazards imply strictly less than 100% even if the upper enclosure reaches 100.
        lo, hi = min(lo, 100-step), min(hi, 100-step)
    return lo, hi


@lru_cache(maxsize=512)
def _edges(display, step, policy):
    low = display - step/2 if policy == 'nearest' else display
    high = low + step
    return transform(low) if low > 0 else None, transform(high) if high < 100 else None


@dataclass(frozen=True, slots=True)
class Observation:
    case: str
    prediction: Prediction
    display: D


def fixed(rows, versions, step, policies):
    result = {}
    for policy in policies:
        for name in versions:
            misses, ambiguous = [], []
            for row in rows:
                lo, hi = display_range(row.prediction.scores[name], step, policy)
                if not lo <= row.display <= hi:
                    misses.append(row.case)
                elif lo != hi:
                    ambiguous.append(row.case)
            status = 'excluded' if misses else 'indeterminate' if ambiguous else 'compatible'
            result[name+'/'+policy] = dict(status=status, misses=misses, ambiguous=ambiguous)
    return result


def outside_box(rows, step, policy):
    """Conservative exclusions even if all printed parameters can vary at once."""
    for row in rows:
        model = row.prediction
        limits = model.printed.limits()
        z = model.z + limits.get('joint-offset', limits['survival'])
        for name, shift in limits.items():
            if name.startswith('slope:'):
                z += model.factor(name)*shift
        a, b = display_range(score(z), step, policy)
        if not a <= row.display <= b:
            yield row.case


def _survival(eq, delta):
    return (-((-log(eq.survival)).ln()+delta).exp()).exp()


def _natural(eq, mechanism, delta):
    if mechanism == 'survival':
        return _survival(eq, delta)
    if mechanism == 'joint-offset':
        return delta
    value = eq.center if mechanism == 'center' else eq.beta[mechanism[6:]]
    return delta + value


def _inside(eq, mechanism, delta):
    # The transformed survival prior has outward-rounded edges. Prove that a
    # proposed real shift maps back inside the printed half-digit box.
    if mechanism in ('survival', 'joint-offset'):
        if mechanism == 'joint-offset':
            # Use as much of the allowed center change as necessary before
            # assigning the remaining offset to survival.
            width = eq.limits()['center'].hi
            delta = enclose(delta) - max(-width, min(width, delta))
        s = eq.survival
        half = D(5).scaleb(s.as_tuple().exponent-1)
        witness = _survival(eq, delta)
        return s-half <= witness.lo <= witness.hi <= s+half
    return True


@dataclass(frozen=True, slots=True)
class Fit:
    branch: str
    mechanism: str
    policy: str
    status: str
    delta: Interval | None
    witness: D | None
    active_rows: int
    lower_case: str
    upper_case: str

    @property
    def name(self):
        return f'{self.branch}/{self.mechanism}/{self.policy}'

    def possible(self, other, step):
        p = other.scores[next(iter(other.scores))]
        if other.branch == self.branch:
            p = score(other.z+other.factor(self.mechanism)*self.delta)
        return display_range(p, step, self.policy)

    def report(self, eq):
        info = dict(status=self.status, active_rows=self.active_rows, lower_case=self.lower_case, upper_case=self.upper_case)
        if self.delta is not None:
            limits = _natural(eq, self.mechanism, self.delta)
            info.update(outer_lower=str(limits.lo), outer_upper=str(limits.hi),
                        scale='log hazard shift' if self.mechanism == 'joint-offset' else 'parameter',
                        witness_shift=str(self.witness) if self.witness is not None else '')
        return info


def _fit(branch, eq, key, prior, policy, rows, step):
    lo, hi = prior.lo, prior.hi
    low_case = high_case = 'print precision'
    constraints = []
    active = sum(r.prediction.branch == branch and bool(r.prediction.factor(key).abs_max()) for r in rows)
    for row in rows:
        model = row.prediction
        x = model.factor(key) if model.branch == branch else enclose(0)
        constraints.append((row, x))
        if policy == 'truncate' and row.display == 100:
            return Fit(branch, key, policy, 'excluded', None, None, active, row.case, row.case)
        if not x.abs_max():
            predicted = next(iter(model.scores.values()))
            a, b = display_range(predicted, step, policy)
            if not a <= row.display <= b:
                return Fit(branch, key, policy, 'excluded', None, None, active, row.case, row.case)
            continue
        if not x.abs_min():
            # A factor too close to zero to sign cannot safely be divided out.
            continue
        a, b = _edges(row.display, step, policy)
        if x.hi < 0:
            a, b = b, a
        if a is not None:
            edge = ((a-model.z)/x).lo
            if edge > lo:
                lo, low_case = edge, row.case
        if b is not None:
            edge = ((b-model.z)/x).hi
            if edge < hi:
                hi, high_case = edge, row.case
        if lo > hi:
            return Fit(branch, key, policy, 'excluded', None, None, active, low_case, high_case)
    # A nonempty outer intersection is not a proof of feasibility. Replay one
    # shared shift against every original bin, including zero and negative terms.
    delta = Interval(lo, hi)
    with localcontext(prec=65):
        d = D(0) if lo <= 0 <= hi else (lo+hi)/2
        verified = _inside(eq, key, d) and all(
            display_range(score(r.prediction.z+x*d), step, policy) == (r.display, r.display) for r, x in constraints)
    return Fit(branch, key, policy, 'compatible' if verified else 'indeterminate', delta,
               d if verified else None, active, low_case, high_case)


def precision(rows, step, policies):
    """One printed parameter in one branch at a time, plus its joint intercept."""
    branches = {r.prediction.branch: r.prediction.printed for r in rows}
    for branch, equation in sorted(branches.items()):
        for key, prior in equation.limits().items():
            for policy in policies:
                yield _fit(branch, equation, key, prior, policy, rows, step)
