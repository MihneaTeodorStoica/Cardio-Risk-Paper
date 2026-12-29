# SPDX-License-Identifier: MIT
"""Build and fingerprint the historical and challenge inputs without reading their alarm maps."""

import argparse
from collections import Counter
from itertools import product
from pathlib import Path

from . import adapters, band_audit, bundle, controls, gates, rank_sets, repair_check, transfer, transfer_audit
from .registry import FIELDS, HERE, SPECS, decode, read_csv, read_json

DESIGN = HERE / 'fixtures/repair-design.json'
SCREEN = HERE / 'fixtures/repair-screen.json'
SOURCES = HERE / 'fixtures/repair-sources.json'
SELECTION = HERE / 'fixtures/repair-selection.json'
REPLAY = HERE / 'fixtures/repair-replay.json'
QRISK = 'QRISK3'
ADDED = 'QRISK3 + corners'
# Each adapter is fixed for both revisions. Filter unsupported categories,
# not numerical answers. A field absent from the source API cannot earn credit.
BANKS = {
    'white': ('PCE-2013', {'race': ('white',)}, ()),
    'white men': ('PCE-2013', {'race': ('white',), 'sex': ('male',)}, ()),
    'pce': ('PCE-2013', {'race': ('white', 'african_american')}, ()),
    'low': ('SCORE2', {'region': ('low',)}, ()),
    'older low': ('SCORE2-OP', {'region': ('low',)}, ()),
    'regions': ('SCORE2', {}, ()),
    'hf': ('PREVENT-HF', {}, ('statin', 'total_chol', 'hdl_chol')),
    'ascvd': ('PREVENT-ASCVD', {}, ('bmi',)),
    'lab': ('Framingham-CVD-labs', {}, ()),
    'qrisk': (QRISK, {}, ()),
}
# name, distinct patch, bank, observed field. The unit/centering repair has
# two age branches; it is one defect in the equal-patch summaries.
REPAIRS = (
    ('female terms', 'female-terms', 'white', 'score'),
    ('PCE bands', 'category-cut', 'pce', 'band'),
    ('SCORE2 steps', 'unit-steps', 'low', 'score'),
    ('SCORE2-OP centers', 'unit-steps', 'older low', 'score'),
    ('SCORE2-OP scales', 'low-region', 'older low', 'score'),
    ('fractional age', 'age-gap', 'regions', 'band'),
    ('HF interaction', 'heart-failure', 'hf', 'score'),
    ('mixed ages', 'batch-index', 'ascvd', 'score'),
    ('pressure guard', 'pressure-guard', 'lab', 'score'),
    ('age guard', 'age-guard', 'lab', 'score'),
    ('lipid order', 'lipid-order', 'lab', 'score'),
    ('positive lipids', 'positive-lipids', 'pce', 'score'),
    ('diabetes type', 'diabetes-type', 'qrisk', 'score'),
)
CONTROLS = (
    ('male terms', 'female-terms', 'white men', 'score'),
    ('PCE numeric', 'category-cut', 'pce', 'score'),
    ('younger scales', 'low-region', 'low', 'score'),
    ('age numeric', 'age-gap', 'regions', 'score'),
    ('numeric smoking', 'heart-failure', 'ascvd', 'score'),
)


def _corners(task, allowed, *, enriched):
    fields = FIELDS[task]
    for sex, high, a, b in product((0, 1), (False, True) if enriched else (False,), ('low', 'high'), ('low', 'high')):
        p = controls.control(task, sex)
        if high:
            for k, f in fields.items():
                if k == 'sex' or k in SPECS[task]['fixed']:
                    continue
                if f['kind'] == 'flag':
                    p[k] = int(k != 'erectile_dysfunction' or sex == 1)
                if f['kind'] == 'category':
                    p[k] = f['labels'].index(allowed.get(k, f['labels'])[-1])
        p.update(age=fields['age'][a], sbp=fields['sbp'][b])
        row = adapters.normalize(task, p)
        if row is None:
            raise ValueError(f'{task}: invalid corner')
        name = f'{sex}:corner:{int(high)}:{a}:{b}'
        yield name, adapters.labelled(task, row), row


def _probes(task, counts):
    for case, p, _, row in controls.probes(task):
        parts = case.split(':')
        if parts[1] == 'equivalent':
            counts['equivalent units'] += 1
        elif (len(parts) == 4 and parts[-1] in ('-1', '+1') and parts[1] in FIELDS[task]
              and FIELDS[task][parts[1]]['kind'] == 'continuous'):
            counts['nextafter'] += 1
        elif row is None:
            counts['invalid'] += 1
        else:
            yield case, p, row


def _directions(task, calls, profiles):
    centers = {sex: controls.control(task, i) for i, sex in enumerate(('female', 'male'))}
    for r in calls:
        p = profiles[r['call']]
        if p['sex'] != r['sex']:
            raise ValueError('sex assignment differs from the entered profile')
        r['direction'] = rank_sets.direction(p['age'], p['sbp'], centers[r['sex']])


def _bank(task, allowed, omitted):
    counts, ids, profiles = Counter(), set(), {}
    entries = [*_probes(task, counts), *_corners(task, allowed, enriched=True)]
    for case, p, row in entries:
        if any(p[k] not in choices for k, choices in allowed.items()):
            counts['API filter'] += 1
            continue
        key = tuple(v for k, v in zip(FIELDS[task], row, strict=True) if k not in omitted)
        if key in ids:
            counts['duplicate projected input'] += 1
            continue
        ids.add(key)
        profiles['paired', case] = p
        counts['kept corners' if ':corner:' in case else 'kept probes'] += 1
    units = controls.units(task)
    calls = transfer_audit._calls(task, profiles, dict.fromkeys(profiles, units), historical=True, omitted=omitted)
    records = {':'.join(k): p for k, p in profiles.items()}
    _directions(task, calls, records)
    return dict(task=task, calls=calls, requests=records, units=units, omitted=omitted, allowed=allowed, counts=counts)


def _examples(banks):
    """Separately identified witnesses, never additional members of an alarm set."""
    def example(bank, **changes):
        return banks[bank]['requests']['paired:0:interior'] | changes

    examples = {
        'female-terms': [example('white', age=55, sbp=120, total_chol=213, hdl_chol=50)],
        'category-cut': [5., 7.5, 20.],
        'unit-steps': [example('low', sex='male', age=55, smoker=1, sbp=160,
                               total_chol=7/adapters.FACTOR, hdl_chol=1.3/adapters.FACTOR)],
        'low-region': [example('older low', sex=sex, age=75, sbp=140, smoker=1,
                               total_chol=5.5/adapters.FACTOR, hdl_chol=1.3/adapters.FACTOR)
                       for sex in ('female', 'male')],
        'age-gap': [example('regions', age=69.5)],
        'heart-failure': [example('hf', age=50, sex=sex, sbp=160, bp_treated=1, diabetes=1, egfr=90, bmi=35)
                          for sex in ('female', 'male')],
        'batch-index': [example('ascvd', sex='male', age=79), example('ascvd', smoker=1)],
        'pressure-guard': [example('lab', sbp=3000)],
        'age-guard': [example('lab', age=95)],
        'lipid-order': [example('lab', total_chol=50, hdl_chol=200)],
        'positive-lipids': [example('pce', hdl_chol=-40)],
        'diabetes-type': [example('qrisk', diabetes='both')],
    }
    return examples


def build_banks(seen=None):
    banks = {key: _bank(*args) for key, args in BANKS.items()}
    examples = _examples(banks)
    if seen is not None:
        for bank in banks.values():
            for p in bank['requests'].values():
                t = bank['task']
                seen.reserve(t, adapters.normalize(t, adapters.entered(t, p, bank['units'])))
        for _, patch, key, _ in REPAIRS:
            if patch in ('category-cut', 'diabetes-type') or (patch == 'unit-steps' and key != 'low'):
                continue
            t = banks[key]['task']
            for p in examples[patch]:
                row = adapters.normalize(t, adapters.entered(t, p, banks[key]['units']))
                if row is not None:
                    seen.reserve(t, row)
    return banks, examples


def baseline():
    """Use exactly the previous study's source/case IDs, not its scores or trial labels."""
    challenges = transfer.Challenges()
    for row in read_csv(HERE / 'development/comparisons.csv'):
        challenges.add(row)
    return challenges


def inputs(banks, examples, challenges, folder):
    screen = read_json(SCREEN)
    design = band_audit.check_design(folder, DESIGN, screen['design_sha256'])
    pins = read_json(SOURCES)
    if set(pins) != set(examples) or set(pins) != {k for _, k, _, _ in REPAIRS}:
        raise ValueError('historical patch identities differ')
    panels = {name: dict(patch=patch, bank=bank, field=field, role=role, kind=pins[patch]['kind'])
              for role, cases in (('repair', REPAIRS), ('control', CONTROLS)) for name, patch, bank, field in cases}
    prior = read_json(folder / 'transfer-inputs.json')
    pools = {}
    for task, entries in challenges.rows.items():
        profiles = {':'.join(k): decode(r['inputs']) for k, r in entries}
        calls = prior['pools'][task]['calls']
        if set(profiles) != {r['call'] for r in calls}:
            raise ValueError(f'{task}: missing source profiles')
        _directions(task, calls, profiles)
        pools[task] = dict(task=task, calls=calls)
    profiles = {('ClinRisk 2017 C', key): p for key, p, _ in _corners(QRISK, {}, enriched=False)}
    extra = transfer_audit._calls(QRISK, profiles, dict.fromkeys(profiles, controls.units(QRISK)))
    requests = {':'.join(k): p for k, p in profiles.items()}
    _directions(QRISK, extra, requests)
    calls = pools[QRISK]['calls'] + extra
    if len(calls) != 115 or len({r['entered'] for r in calls}) != len(calls):
        raise ValueError('QRISK3 extension must add exactly eight new inputs')
    pools[ADDED] = dict(task=QRISK, calls=calls, added=requests)
    return dict(budgets=design['selection']['budgets'], banks=banks, witnesses=examples, panels=panels, pools=pools,
                sources_sha256=bundle.digest(SOURCES), screen_sha256=bundle.digest(SCREEN), design_sha256=bundle.digest(DESIGN))


def certificate(data, sets):
    from .repair_sources import arguments_hash

    return dict(inputs_sha256=gates.fingerprint(data), arguments_sha256=arguments_hash(data),
                families_sha256=gates.fingerprint(sets),
                selections={f"{r['pool']}:{r['calls']}:{r['strategy']}": r['selection_sha256'] for r in sets})


def selected():
    data = inputs(*build_banks(), baseline(), HERE / 'development')
    return data, repair_check.select(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with bundle.stage(args.output) as out:
        data, sets = selected()
        bundle.write_json(out / SELECTION.name, certificate(data, sets))
        bundle.write_csv(out / 'repair-sets.csv', sets)
        bundle.write_json(out / 'repair-inputs.json', data)


if __name__ == '__main__':
    main()
