# SPDX-License-Identifier: MIT
"""Post hoc SCORE2 grid checks. No sampled panels, chart labels or live calculator calls."""

from bisect import bisect_left
from collections import defaultdict
from decimal import Decimal
from itertools import product

import numpy as np

from . import adapters, controls, reconcile
from .cutoffs import effective_cut
from .registry import HERE, PROTOCOL, SPECS, read_csv

PRESSURES = range(100, 180)
WIDTH = 20  # Four consecutive printed rows, each 20 mmHg wide.
HDL = {'female': 14, 'male': 12}  # Tenths of a mmol/L, as in the chart reconstruction.
OFFSETS = (0, -4, -2, 2, 4)
DIGITS = (0, 1, 2)


def _lipids(task, ages, sex):
    """Keep non-HDL fixed when HDL changes. Total cholesterol changes with it."""
    units = controls.units(task, mmol=True)
    # The validator's pressure and age bounds are rectangular for both tasks.
    ends = [dict(sex=sex, age=age, smoker=0, diabetes=0, sbp=sbp, region=reconcile.REGIONS[0])
            for age, sbp in zip(ages, (PRESSURES[0], PRESSURES[-1]), strict=True)]
    valid = {}
    for delta in OFFSETS:
        h = HDL[sex] + delta
        valid[delta] = set()
        for non in range(30, 70):
            p = dict(hdl_chol=h/10, total_chol=(non+h)/10)
            if all(adapters.normalize(task, adapters.entered(task, q | p, units)) is not None for q in ends):
                valid[delta].add(non)
    return sorted(valid[0]), set.intersection(*valid.values())


def _lines(task, ages):
    for sex in HDL:
        original, common = _lipids(task, ages, sex)
        for age, region, smoker, non in product(range(ages[0], ages[1]+1), reconcile.REGIONS, (0, 1), original):
            yield dict(age=age, sex=sex, region=region, smoker=smoker, diabetes=0), non, non in common


def _targets(cuts):
    # A whole percentage cannot equal 2.5 or 7.5. Subtracting half a unit
    # directly from those cutoffs would incorrectly move their boundaries.
    return (*cuts, *(float(effective_cut(Decimal(str(c)), Decimal(1).scaleb(-d))) for d in DIGITS for c in cuts))


def first_indices(risk, targets):
    """First on/above each cutoff: 0 if already reached, 80 if never reached."""
    lo, hi = risk(PRESSURES[0]), risk(PRESSURES[-1])
    if not 0 <= lo < hi <= 100:
        raise ValueError('expected rising risk over the pressure range')
    # The transformed predictor is affine in pressure. Neighboring decimal
    # boundaries usually visit the same bisection points on this line.
    cache = {}

    def value(sbp):
        if sbp not in cache:
            cache[sbp] = risk(sbp)
        return cache[sbp]

    return [0 if c <= lo else len(PRESSURES) if c > hi else
            bisect_left(PRESSURES, c, 1, len(PRESSURES)-1, key=value) for c in targets]


def _positions(score, name, targets, lines, delta):
    def risk(sbp):
        p['sbp'] = sbp
        return score(name, p)

    result = np.empty((len(lines), len(targets)), dtype=np.int16)
    for i, (base, non, _) in enumerate(lines):
        h = HDL[base['sex']] + delta
        p = base | dict(hdl_chol=h/10, total_chol=(h+non)/10)
        result[i] = first_indices(risk, targets)
    return result.reshape(len(lines), -1, 2)


def _bands(first):
    x = np.arange(len(PRESSURES))
    return (x >= first[:, :1]).astype(np.int8) + (x >= first[:, 1:])


def profile_counts(raw, shown):
    """One observation per input. Matrix rows are raw and columns are displayed bands."""
    cells = np.bincount((3*raw+shown).ravel(), minlength=9).reshape(3, 3)
    return dict(inputs=raw.size, same=cells.trace(), up=np.triu(cells, 1).sum(), down=np.tril(cells, -1).sum(),
                **{f'band_{i}_to_{j}': cells[i, j] for i, j in np.ndindex(cells.shape)})


def boundary_counts(r, s):
    """Match one cutoff per line. Endpoints outside the observable range are censored."""
    observed = lambda x: (x > 0) & (x < len(PRESSURES))
    a, b = observed(r), observed(s)
    both = a & b
    # An upper pressure of 120, 140 or 160 starts a cell and was not a step in it.
    within_r, within_s = a & (r % WIDTH != 0), b & (s % WIDTH != 0)
    paired = within_r & within_s & (r//WIDTH == s//WIDTH)
    count = np.count_nonzero
    return dict(lines=len(r), raw=count(a), rounded=count(b), same=count(both & (r == s)),
                earlier=count(both & (s < r)), later=count(both & (s > r)),
                raw_only=count(a & ~b), rounded_only=count(b & ~a),
                raw_split_only=count(within_r & ~paired), raw_recovered=count(within_r & ~paired & b),
                rounded_split_only=count(within_s & ~paired), rounded_recovered=count(within_s & ~paired & a),
                up=np.maximum(r-s, 0).sum(), down=np.maximum(s-r, 0).sum(),
                max_shift=abs(r[both]-s[both]).max(initial=0))


def interval_counts(raw, shown):
    """Every integer start, and each aligned subgrid. Count the same cutoff on the same pair."""
    # A joint histogram of first indices retains all pairing information for
    # interval counts. Its weights count line-cutoffs, not distinct inputs.
    n = len(PRESSURES)
    hist = np.bincount(((n+1)*raw+shown).ravel(), minlength=(n+1)**2).reshape(n+1, n+1)
    r, s = hist.nonzero()
    weights = hist[r, s]
    for h in (1, 2, 5, 10):
        start = np.arange(n-h)
        a = (start < r[:, None]) & (r[:, None] <= start+h)
        b = (start < s[:, None]) & (s[:, None] <= start+h)
        totals = np.array([np.full(len(start), len(raw)), weights @ a, weights @ b, weights @ (a & b)])
        for span in ('within', 'joined'):
            keep = start//WIDTH == (start+h)//WIDTH if span == 'within' else slice(None)
            counts = totals[:, keep]
            groups = [('all', counts.sum(axis=1))]
            if h > 1:
                groups.extend((k, counts[:, k::h].sum(axis=1)) for k in range(h))
            for phase, (pairs, original, displayed, retained) in groups:
                yield dict(span=span, step_mmhg=h, start_mod=phase, pairs=pairs, raw=original,
                           rounded=displayed, retained=retained, hidden=original-retained, created=displayed-retained)


def analyze(task, score, names=('printed', 'source')):
    for scope in SPECS[task]['bands']:
        spec = PROTOCOL['bands'][scope]
        cuts = spec['cuts']
        targets = _targets(cuts)
        lines = list(_lines(task, spec['ages']))
        common = np.array([ok for _, _, ok in lines])
        midpoint = np.array([non % 10 == 5 for _, non, _ in lines])
        shared = [line for line in lines if line[2]]
        default = {}
        for delta in OFFSETS:
            grids = {'common': slice(None)} if delta else {'original': slice(None), 'midpoints': midpoint, 'common': common}
            printed = {}
            for name in names:
                positions = _positions(score, name, targets, shared if delta else lines, delta)
                for support, subset in grids.items():
                    frame = positions[subset]
                    raw = frame[:, 0]
                    bands = _bands(raw)
                    for i, d in enumerate(DIGITS, 1):
                        key = dict(task=task, scope=scope, parameters=name, support=support,
                                   hdl_delta_mmol_l=delta/10, decimals=d)
                        shown = frame[:, i]
                        displayed = _bands(shown)
                        changed = bands != displayed
                        if name == 'printed':
                            printed[support, d] = changed
                        if support == 'common' and not delta:
                            default[name, d] = changed
                        panel = profile_counts(bands, displayed)
                        panel['also_default_hdl'] = np.count_nonzero(changed & default[name, d]) if delta else ''
                        panel['also_printed'] = np.count_nonzero(changed & printed[support, d]) if name != 'printed' else ''
                        yield 'esc-profile-bands.csv', key | panel
                        for j, cut in enumerate(cuts):
                            yield 'esc-boundary-shifts.csv', key | dict(cut_pp=cut) | boundary_counts(raw[:, j], shown[:, j])
                        for row in interval_counts(raw, shown):
                            yield 'esc-step-sensitivity.csv', key | row


def main():
    """Offline replay of the printed equations; full development also reads the pinned programs."""
    from . import esc_cells, readiness, sources
    sources.environment()
    readiness.development()
    tables = defaultdict(list)
    for task in ('SCORE2', 'SCORE2-OP'):
        def score(name, p):
            return esc_cells.printed_score(task, p)

        for filename, row in analyze(task, score, ('printed',)):
            tables[filename].append({k: str(v) for k, v in row.items()})
    for filename, rows in tables.items():
        stored = [r for r in read_csv(HERE / 'development' / filename) if r['parameters'] == 'printed']
        if stored != rows:
            raise ValueError(f'{filename}: printed-equation rows differ')
        print(f'{filename}: verified {len(rows)} printed-equation rows')
    for d in DIGITS:
        panel = [r for r in tables['esc-profile-bands.csv'] if r['support'] == 'original' and int(r['decimals']) == d]
        n, up, down = (sum(int(r[field]) for r in panel) for field in ('inputs', 'up', 'down'))
        print(f'{d} decimals: {up:,} higher, {down:,} lower among {n:,} grid inputs. Not patient rates.')


if __name__ == '__main__':
    main()
