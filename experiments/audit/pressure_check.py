# SPDX-License-Identifier: MIT
"""Verify QRISK3 chord crossings and blockwise grid certificates, without a scorer."""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal as D, localcontext
import hashlib
from importlib.resources import files
import io

from . import check_data, pressure_crossings, pressure_grids

DESIGN_SHA256 = 'dda9cd3a3e4e12350614270e7d3d4b1078d86ed6d2e22e152a8f342770366725'


def _rows(raw):
    return list(csv.DictReader(io.StringIO(raw.decode())))


def evaluate(read):
    plan = (files(__package__)/'fixtures'/'pressure-design.json').read_bytes()
    if hashlib.sha256(plan).hexdigest() != DESIGN_SHA256:
        raise ValueError('pressure design changed')
    baseline = check_data.decode(plan)['inputs_sha256']

    def old(name):
        raw = read(name)
        if hashlib.sha256(raw).hexdigest() != baseline[name]:
            raise ValueError(f'{name}: baseline differs from pressure design')
        return raw

    data = check_data.decode(old('domain-inputs.json'))
    old('domain-intervals.csv')
    prior = _rows(old('domain-pressure.csv'))
    rows = pressure_crossings.evaluate(data, prior)
    grids = pressure_grids.evaluate(data, _rows(old('domain-curves.csv')))
    return {'pressure-crossings': rows, 'pressure-grids': grids,
            'pressure-summary': list(_counts(prior, rows)), 'pressure-costs': list(_costs(grids))}


def _counts(prior, rows):
    old = defaultdict(Counter)
    for r in prior:
        old[D(r['display_pp'])][r['verdict']] += int(r['cells'])
    for step, original in old.items():
        cases = [r for r in rows if r['display_pp'] == step]
        if len({(r['curve'], r['start']) for r in cases}) != original['unresolved'] or len(cases) != original['unresolved']:
            raise ValueError('incomplete or duplicated pressure decisions')
        counts = Counter(r['verdict'] for r in cases)
        directions = Counter(r['direction'] for r in cases)
        lines = {r['curve'] for r in cases if r['verdict'] == 'disagreement'}
        integers = {(r['curve'], r['start']+i) for r in cases for i, side in enumerate(('left', 'right'))
                    if r[side+'_verdict'] == 'disagreement'}
        with localcontext(prec=80):
            yield dict(display_pp=step, cells=sum(original.values()), previously_open=len(cases),
                       additional_agreements=counts['agreement'], agreements=sum(original.values())-len(cases)+counts['agreement'],
                       up=directions['up'], down=directions['down'], unresolved=counts['unresolved'], affected_lines=len(lines),
                       discordant_integer_readings=len(integers),
                       unresolved_endpoints=sum(r[side+'_verdict']=='unresolved' for r in cases for side in ('left', 'right')),
                       width_lower_mmHg=sum(r['width_lower_mmHg'] for r in cases),
                       width_upper_mmHg=sum(r['width_upper_mmHg'] for r in cases))


def _costs(grids):
    groups = defaultdict(list)
    for r in grids:
        if max(r['uniform_upper_pp'], r['adaptive_upper_pp']) > r['error_pp']:
            raise ValueError('uncertified grid budget')
        scope = 'shared' if r['curve'] == 'shared' else 'line-specific'
        groups[scope, r['budget'], r['error_pp'] if r['budget'] == 'common' else ''].append(r)
    for (scope, budget, error), group in groups.items():
        diffs = [r['uniform_knots']-r['adaptive_knots'] for r in group]
        yield dict(scope=scope, budget=budget, error_pp=error, grids=len(group),
                   uniform_knots=sum(r['uniform_knots'] for r in group), adaptive_knots=sum(r['adaptive_knots'] for r in group),
                   fewer=sum(d>0 for d in diffs), tied=diffs.count(0), more=sum(d<0 for d in diffs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--curve', help='show the original undecided cells and the constructive grids on one curve')
    args = parser.parse_args()
    notice = check_data.checked_bytes('ClinRisk.md')
    tables = evaluate(check_data.checked_bytes)
    for name, rows in tables.items():
        check_data.verify_table(name, rows)
    print('Verified the stored QRISK3 real-equation certificates. No clinical use. Retain development/ClinRisk.md.')
    if args.curve:
        if args.curve not in {r['curve'] for r in tables['pressure-grids']}:
            parser.error('unknown curve ID')
        print(notice.decode().strip())
        for name in ('pressure-crossings', 'pressure-grids'):
            for row in tables[name]:
                if row['curve'] == args.curve:
                    print(name, *(f'{k}={v}' for k, v in row.items()), sep='\t')
    else:
        for name in ('pressure-summary', 'pressure-costs'):
            print(*tables[name][0], sep='\t')
            for row in tables[name]:
                print(*row.values(), sep='\t')


if __name__ == '__main__':
    main()
