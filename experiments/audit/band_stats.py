# SPDX-License-Identifier: MIT
"""Finite-panel risk categories. All distances use the unrounded first calculation."""

from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_UP

from . import gates
from .comparisons import TOL
from .cutoffs import effective_cut

RAW, TENTH, WHOLE = Decimal(0), Decimal('0.1'), Decimal(1)


def number(x):
    return Decimal(str(x))


def display_side(value, cut, half):
    """Do not infer a latent class if the closed display interval touches the cut."""
    if value - half <= cut <= value + half:
        return None
    return value > cut


def _ids(names):
    if len(names) > 20:
        return 'sha256:' + gates.fingerprint(sorted(names))
    return ';'.join(sorted(names))


@dataclass(frozen=True, slots=True)
class Pair:
    case: str
    profile: object
    left: Decimal
    right: tuple

    @classmethod
    def make(cls, case, left, *others, profile=None):
        name = str(case)
        values = tuple(map(number, (left, *others)))
        if not others or not all(v.is_finite() and 0 <= v <= 100 for v in values):
            raise ValueError(f'{name}: need valid paired percentages')
        return cls(name, name if profile is None else profile, values[0], values[1:])

    def shifts(self, cuts, step):
        """One direction per cut. On a given cut the anchor is on only one side."""
        values = (self.left, *self.right)
        shown = tuple(v.quantize(step, rounding=ROUND_HALF_UP) for v in values) if step else values
        result = []
        for cut, boundary in cuts:
            sides = tuple(v >= cut for v in shown)
            if step and sides != tuple(v >= boundary for v in values):
                raise ValueError(f'{self.case}: rounding boundary mismatch')
            result.append(-int(not all(sides)) if sides[0] else int(any(sides)))
        return result


def _direction(shifts):
    # The only multi-alternative panel has one cut. A pair cannot move both ways.
    if -1 in shifts and 1 in shifts:
        raise ValueError('opposing changes cannot be collapsed into one direction')
    return next((d for d in shifts if d), 0)


def _changes(rows, raw, shown):
    counts, ids, profiles = Counter(), {}, {-1: set(), 1: set()}
    for r, old, new in zip(rows, raw, shown, strict=True):
        if new:
            ids.setdefault('up' if new > 0 else 'down', []).append(r.case)
            profiles[new].add(r.profile)
        if old == new == 0:
            counts['concordant_both'] += 1
            continue
        change = 'retained' if old == new else 'hidden' if not new else 'created' if not old else 'reversed'
        counts[change + ('_up' if (new or old) > 0 else '_down')] += 1
        if change != 'retained':
            ids.setdefault(change, []).append(r.case)
    return dict(up=len(ids.get('up', ())), down=len(ids.get('down', ())),
                distinct_up=len(profiles[1]), distinct_down=len(profiles[-1]),
                concordant_both=counts['concordant_both'],
                **{name + '_' + d: counts[name + '_' + d] for name in ('retained', 'hidden', 'created', 'reversed')
                   for d in ('up', 'down')},
                **{name + '_ids': _ids(ids.get(name, [])) for name in ('up', 'down', 'hidden', 'created', 'reversed')})


def _displacements(rows):
    shifts = [v - r.left for r in rows for v in r.right]
    rise, fall = max(0, max(shifts)), max(0, -min(shifts))
    stats = dict(higher='', lower='', within_tolerance='', mean_signed_pp='', mean_abs_pp='',
                 largest_increase_pp='', largest_decrease_pp='', increase_ids='', decrease_ids='')
    if len(rows[0].right) == 1:
        tol = number(TOL)
        signs = Counter((d > tol) - (d < -tol) for d in shifts)
        stats.update(higher=signs[1], lower=signs[-1], within_tolerance=signs[0],
                     mean_signed_pp=sum(shifts)/len(rows), mean_abs_pp=sum(map(abs, shifts))/len(rows))
    for name, peak in (('increase', rise), ('decrease', -fall)):
        if peak:
            stats['largest_' + name + '_pp'] = peak
            stats[name + '_ids'] = _ids([r.case for r in rows if r.left + peak in r.right])
    return stats, (rise, fall)


def _distances(rows, shifts, cut, step, limits):
    for upper in (False, True):
        # `upper` always refers to the original score, even if it rounds across.
        side = [(abs(r.left-cut), r.case, d) for r, d in zip(rows, shifts, strict=True) if (r.left >= cut) == upper]
        maximum = max((x for x, _, d in side if d), default=None)
        farthest = [i for x, i, d in side if d and x == maximum]
        bound = rule = covered = ''
        if limits is not None:
            bound = limits[upper] + step/2
            rule = '>=' if upper else '>'
            covered = 0
            for distance, _, d in side:
                if (distance >= bound if upper else distance > bound):
                    if d:
                        raise ValueError('disagreement outside the directional displacement bound')
                    covered += 1
        yield dict(side='at or above' if upper else 'below', side_n=len(side),
                   different=sum(bool(d) for _, _, d in side), max_distance_pp='' if maximum is None else maximum,
                   farthest_ids=_ids(farthest), strictly_farther='' if maximum is None else sum(x > maximum for x, _, _ in side),
                   sufficient_if_distance=rule, displacement_bound_pp=bound, sufficient_n=covered)


class Tables:
    def __init__(self):
        self.shifts, self.changes, self.distances = [], [], []
        self.windows = []

    def compare(self, task, scope, contrast, cuts, rows, *, kind='numerical', refused=()):
        cuts = tuple(map(number, cuts))
        names = {r.case for r in rows}
        if (not rows or len(names) != len(rows) or names.intersection(refused) or not cuts
                or len({len(r.right) for r in rows}) != 1 or tuple(sorted(set(cuts))) != cuts):
            raise ValueError(f'{task}: incomplete or duplicate band contrast')
        tag = dict(task=task, scope=scope, contrast=contrast, kind=kind, n=len(rows),
                   distinct_inputs=len({r.profile for r in rows}))
        stats, limits = _displacements(rows) if kind == 'numerical' else ({}, None)
        if limits is not None:
            self.shifts.append(tag | dict(refused=len(refused), refused_ids=_ids(refused)) | stats)
        steps = {'numerical': (RAW, TENTH, WHOLE), 'chart': (RAW, WHOLE), 'labels': (RAW,)}[kind]
        for step in steps:
            boundaries = [(c, effective_cut(c, step)) for c in cuts]
            current = [r.shifts(boundaries, step) for r in rows]
            if not step:
                original = current
            for index, (cut, boundary) in enumerate([*boundaries, (None, None)]):
                def select(values):
                    return [_direction(v) if cut is None else v[index] for v in values]

                raw = select(original)
                shown = select(current) if step else raw
                group = tag | dict(step_pp=step, cut='any' if cut is None else cut,
                                   effective_cut_pp=boundary if kind != 'labels' and cut is not None else '')
                self.changes.append(group | _changes(rows, raw, shown))
                if cut is not None and kind != 'labels':
                    self.distances.extend(group | r for r in _distances(rows, shown, cut, step, limits))
