# SPDX-License-Identifier: MIT
"""Development contrasts only. Never infer latent scores from chart or form labels."""

from collections import defaultdict

from . import band_windows, bundle, gates, versions
from .band_stats import Pair, Tables, TENTH, display_side, number
from .comparisons import cuts_for
from .registry import HERE, PROTOCOL, SPECS, decode, read_csv, read_json

DESIGN = HERE / 'fixtures/band-transfer-design.json'
DESIGN_SHA256 = '6d1b07d4d884d2e2c00a5b7d74153e0646b02dfad227604c4f247c76530e2f38'
FOLLOWUP = HERE / 'fixtures/band-transfer-followup.json'
FOLLOWUP_SHA256 = '8264096feb5b30f1a0790ef02a5722ee3a007de9702817366a5a0276b98cd1db'


def check_design(out, path=DESIGN, expected=DESIGN_SHA256):
    if bundle.digest(path) != expected:
        raise ValueError('band and transfer design differs')
    design = read_json(path)
    gates.check_baseline(out, design['previous_sha256'], 'band and transfer', shared=True)
    return design


def pce(tables, cases, scores, accepted):
    groups = defaultdict(list)
    for (case, p, plus), printed, ok in zip(cases, scores, accepted, strict=True):
        row = (case, tuple(p.values()), printed, plus, versions.omnibus_precision(p, plus))
        groups['accepted' if ok else 'rejected stress'].append(row)
        if ok:
            groups[p['sex'], p['race']].append(row)
    for key, rows in groups.items():
        branch = isinstance(key, tuple)
        scope = 'accepted ' + ' '.join(key) if branch else key
        for name, first, others in (('printed to Plus', 0, (1,)), ('printed to Omnibus', 0, (2,)),
                                    ('Plus to Omnibus', 1, (2,)), ('printed versus both', 0, (1, 2))):
            if branch and name != 'printed to Plus':
                continue
            pairs = [Pair.make(i, x[first], *(x[k] for k in others), profile=profile) for i, profile, *x in rows]
            # This historical probe is deliberately not a study or treatment threshold.
            tables.compare('PCE-2013', scope, name, (7.5,), pairs)
        if branch:
            sex, race = key
            group = [Pair.make(i, x, plus, original) for i, _, x, plus, original in rows]
            tables.windows.extend(band_windows.windows('PCE-2013', scope, (7.5,), group,
                                                       band_windows.pce_shifts(sex, race)))


def who(tables, task, cases, scores):
    rows = [Pair.make(i, x, cell, profile=tuple(p.values())) for (i, p, cell), x in zip(cases, scores, strict=True)]
    cuts, = {tuple(cuts_for(task, p['age'])) for _, p, _ in cases}
    tables.compare(task, 'inferred grid', 'port to chart class', cuts, rows, kind='chart')


def esc(tables, task, grid, article):
    by_age = defaultdict(list)
    for i, p, label, values in grid:
        cuts = tuple(cuts_for(task, p['age']))
        by_age[cuts].append((i, tuple(p.values()), values, label))
    for cuts, rows in by_age.items():
        scope, = [name for name in SPECS[task]['bands'] if tuple(PROTOCOL['bands'][name]['cuts']) == cuts]
        tables.compare(task, scope, 'printed to source', cuts,
                       [Pair.make(i, v['printed'], v['source'], profile=p) for i, p, v, _ in rows])
        tables.compare(task, scope, 'article to guideline', cuts,
                       [Pair.make(i, article[i], label, profile=p) for i, p, _, label in rows], kind='labels')


def _reconcile(receipt, changes):
    events = defaultdict(set)
    for row in changes:
        if row['cut'] == 'any':
            continue
        for field in ('up', 'down', 'hidden', 'created'):
            ids = row[field + '_ids']
            if ids.startswith('sha256:'):
                raise ValueError('PREVENT crossing receipt requires explicit case identifiers')
            for case in filter(None, ids.split(';')):
                events[row['step_pp'], field].add(f"{case}@{row['cut']}")
    for name in ('up', 'down', 'hidden', 'created_up', 'created_down'):
        if name.startswith('created_'):
            actual = events[TENTH, 'created'] & events[TENTH, name[8:]]
        else:
            actual = events[TENTH if name == 'hidden' else 0, name]
        if actual != set(filter(None, receipt[name].split(';'))):
            raise ValueError(f"{receipt['task']}: {name} differs from paired preventr releases")


def _prevent(tables, history, receipt, displays):
    task = receipt['task']
    model = SPECS[task]['options']['model']
    groups, refusals = defaultdict(list), defaultdict(list)
    for key, row in history.requests[model].items():
        p = history.profiles[model][key]
        case = ':'.join(key)
        scopes = [None]
        if model in ('hba1c', 'full'):
            scopes.append((p['sex'], p['diabetes']))
        current = row['actual_pp']
        reason = history.observed[task][key]['reason']
        cuts = cuts_for(task, p['age'])
        if key[0] == 'AHA ZIP blank':
            for cut in cuts:
                shown = number(row['expected_pp'])
                side = display_side(shown, number(cut), TENTH/2)
                reference = 'indeterminate' if side is None else 'upper' if side else 'lower'
                port = 'upper' if current >= cut else 'lower'
                displays.append(dict(task=task, case=case, cut=cut, port=port,
                                     printed='upper' if shown >= cut else 'lower', interval=reference,
                                     verdict='indeterminate' if side is None else 'same' if reference == port else 'different',
                                     strict_R_refusal=reason))
        if reason:
            for scope in scopes:
                refusals[scope].append(case)
            continue
        norm, previous = history.previous[model][key]
        for scope in scopes:
            groups[scope].append(Pair.make(case, previous, current, profile=norm))
    if len(groups[None]) != int(receipt['paired']) or len(refusals[None]) != int(receipt['port_only']):
        raise ValueError(f'{task}: mismatched paired and refused PREVENT counts')
    for branch, rows in groups.items():
        scope = 'accepted' if branch is None else f'accepted {branch[0]} diabetes={branch[1]}'
        start = len(tables.changes)
        tables.compare(task, scope, 'old to corrected', PROTOCOL['bands']['prevent']['cuts'], rows, refused=refusals[branch])
        if branch is None:
            _reconcile(receipt, tables.changes[start:])
        else:
            limits = band_windows.prevent_shifts(task, *branch)
            tables.windows.extend(band_windows.windows(task, scope, PROTOCOL['bands']['prevent']['cuts'], rows, limits))


def write(out, tables, history, challenges):
    task = 'QRISK3'
    cases = challenges.rows[task]
    cuts, = {tuple(cuts_for(task, decode(r['inputs'])['age'])) for _, r in cases}
    tables.compare(task, 'accepted', 'port to ClinRisk C', cuts,
                   [Pair.make(case, r['actual_pp'], r['expected_pp'], profile=r['inputs']) for (_, case), r in cases])
    displays = []
    for receipt in read_csv(HERE / 'fixtures/preventr.csv'):
        if receipt['scope'] == 'accepted' and receipt['task'].startswith('PREVENT-ASCVD'):
            _prevent(tables, history, receipt, displays)
    bundle.write_csv(out / 'band-displays.csv', displays)
    bundle.write_csv(out / 'band-shifts.csv', tables.shifts)
    bundle.write_csv(out / 'band-changes.csv', tables.changes)
    bundle.write_csv(out / 'band-distances.csv', tables.distances)
    bundle.write_csv(out / 'band-windows.csv', tables.windows)
