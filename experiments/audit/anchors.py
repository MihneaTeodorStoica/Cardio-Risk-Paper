# SPDX-License-Identifier: MIT
"""Development only: absolute checks, geometric limits and omitted interactions on fixed calls."""

from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from itertools import combinations
import math

import numpy as np

from . import adapters, anchor_check, bundle, faults, gates, interaction_probes, interaction_witnesses, readiness, relations
from .anchor_bounds import Geometry
from .comparisons import TOL, compare
from .registry import HERE, decode, read_csv, read_json, unique

DESIGN = HERE / 'fixtures/anchor-design.json'
SENSITIVITY = HERE / 'fixtures/anchor-sensitivity.json'
BMI = 'Framingham-CVD-BMI'


def _display(value, step, capped):
    if capped and value > 30:
        return '>30'
    return Decimal(str(value)).quantize(Decimal(step), rounding=ROUND_HALF_UP)


def _detect(clean, changed, radius, step, capped):
    if not step:
        return faults.bounded_outcome(clean, changed, radius)
    lower, upper = (_display(clean + sign*radius, step, capped) for sign in (-1, 1))
    if lower != upper:
        return 'indeterminate'
    return 'agree' if lower == _display(changed, step, capped) else 'disagree'


def _detection(out, clean, radius):
    # The missed pair permutes the existing scores. The earlier single trial
    # recorded its unrounded shift. No new perturbed calculator calls are needed.
    singles = {r['case']: r for r in read_csv(out / 'fault-cases.csv')
               if r['fault'] == 'shared factor' and r['check'] == 'workbook bound'}
    pairs = {r['case']: r for r in read_csv(out / 'interaction-cases.csv')
             if r['fault_a'] == 'reverse sex' and r['fault_b'] == 'flag swap' and r['check'] == 'workbook bound'}
    switch = {'smoker:flip': 'diabetes:flip', 'diabetes:flip': 'smoker:flip'}
    for key, base in clean.items():
        if ':equivalent:' in key:
            continue
        sex, name = key.split(':', 1)
        single = base + float(singles[key]['change_pp'])
        pair = clean[f'{1-int(sex)}:{switch.get(name, name)}']
        for step, capped in (('', False), ('0.1', False), ('0.1', True), ('1', False), ('1', True)):
            a, b = (_detect(base, x, radius, step, capped) for x in (single, pair))
            if not step and ((a == 'disagree') != (singles[key]['result'] == 'detected') or
                             (b == 'disagree') != (pairs[key]['joint'] == 'detected')):
                raise ValueError(f'{key}: changed single or joint numerical verdict')
            yield dict(case=key, step_pp=step or 'unrounded', above_30_category=int(capped),
                       shared_factor=a, double_swap=b)


def _products(task, geometry, records, radius, ranks):
    """The rank concerns possible exact observations, not the information in a rounded display."""
    pairs = list(combinations(geometry.levels, 2))
    x, groups, sex = [], [], []
    for row in records:
        p = adapters.entered(task, decode(row['inputs']), decode(row['units']))
        logs = {k: math.log(p[k]/mid) for k, (_, mid, _) in geometry.levels.items()}
        x.append([logs[i]*logs[j] for i, j in pairs])
        sex.append(p['sex'])
        groups.append(row['source'])
    data = np.array(x)
    sex = np.array(sex)
    selected = np.zeros(len(x), dtype=bool)
    for source in ('boundary', 'FHS cached', 'paper'):
        if source not in groups:
            continue
        selected |= np.isin(groups, ['boundary', 'unit pair'] if source == 'boundary' else [source])
        for label in ('both', 0, 1):
            mask = selected if label == 'both' else selected & (sex == label)
            ranks.append(dict(task=task, through=source, sex=label, calls=int(mask.sum()), terms=len(pairs),
                              rank=int(np.linalg.matrix_rank(data[mask], tol=1e-10))))
    for (a, b), shifts in zip(pairs, data.T, strict=True):
        changed = {(r['source'], r['case']): relations._risk(relations._linear(float(r['actual_pp'])) + v)
                   for r, v in zip(records, shifts, strict=True)}
        totals = defaultdict(Counter)
        for r in records:
            source, key = r['source'], r['case']
            clean, value = float(r['actual_pp']), changed[source, key]
            if source == 'boundary':
                result = faults.bounded_outcome(clean, value, radius)
            elif source == 'unit pair':
                result = compare(value, changed['boundary', key[0]+':interior'], 'full')[0]
            else:
                if r['outcome'] not in ('agree', 'compatible'):
                    raise ValueError('baseline already disagrees')
                result = compare(value, float(r['expected_pp']), r['precision'])[0]
            count = totals[source]
            count['n'] += 1
            count['changed'] += abs(value-clean) > TOL
            count[result] += 1
        for source, count in totals.items():
            yield dict(task=task, first=a, second=b, source=source, n=count['n'], changed=count['changed'],
                       detected=count['disagree'], indeterminate=count['indeterminate'])


def _model(task, g, records, radius, screens, layouts, intervals, omissions):
    rows = list(g.layouts())
    gain = min(r['gain_z'] for r in rows if r['gain_z'] != '')
    best = [r for r in rows if r['gain_z'] == gain]
    if not any(set(r['anchors'].split(';')) == set(g.layout) for r in best):
        raise ValueError('fixed screening layout was not a minimum-gain basis')
    layouts.extend(dict(task=task, **r) for r in rows)
    standard = unique((r['case'], float(r['actual_pp'])) for r in records if r['source'] == 'boundary')
    pivot, upper = [], 0.
    for sex in (0, 1):
        scores = {k: standard[f'{sex}:{k}'] for k in g.names}
        shifted = anchor_check.pivot({f'{sex}:{k}': v for k, v in scores.items()})
        trial = {k: shifted[f'{sex}:{k}'] for k in g.names}
        if max(g.residual(sex, scores), g.residual(sex, trial)) > min(screens):
            raise ValueError('baseline or pivot failed a structural check')
        deltas = [abs(trial[k]-v) for k, v in scores.items()]
        pivot.append(dict(sex=sex, standard=len(scores), changed=sum(d > TOL for d in deltas),
                          max_abs_pp=round(max(deltas), 6), saturated=sum(v == 100 for v in trial.values())))
        for eps in screens:
            bounds = g.bounds(scores, radius, eps)
            intervals.extend(dict(task=task, sex=sex, screen_pp=eps, implied=k, upper_tau=v) for k, v in bounds.items())
            if eps == TOL:
                omissions.extend(dict(task=task, sex=sex, **r) for r in g.omissions(sex, scores, radius, bounds))
            if eps == min(screens):
                upper = max(upper, *bounds.values())
    return dict(workbook_bound_pp=radius, layout=g.layout, gain_z=gain, best_ties=len(best),
                screen_upper_tau=upper, pivot=pivot)


def write(out, rectangles):
    plan, sensitivity = read_json(DESIGN), read_json(SENSITIVITY)
    if bundle.digest(DESIGN) != sensitivity['design_sha256']:
        raise ValueError('anchor design changed after the sensitivity was specified')
    gates.check_baseline(out, plan['previous_sha256'], 'anchor')
    screens = sensitivity['screen_pp']
    if TOL not in screens or not 0 < min(screens) < TOL:
        raise ValueError('anchor sensitivity must include the audit tolerance and a tighter screen')
    panels = {faults.LAB: [], BMI: []}
    for r in read_csv(out / 'comparisons.csv'):
        if r['task'] in panels and r['wrapper'] == 'accepted':
            panels[r['task']].append(r)
    bounds = {r['task']: float(r['max_abs_pp']) for r in read_csv(readiness.RECEIPT) if r['task'] in panels}
    clean = read_json(out / 'relation-example.json')
    bundle.write_csv(out / 'anchor-detection.csv', _detection(out, clean, bounds[faults.LAB]))
    layouts, intervals, omissions, products, ranks, models = [], [], [], [], [], {}
    for task, records in panels.items():
        g = Geometry(bmi=task == BMI)
        models[task] = _model(task, g, records, bounds[task], screens, layouts, intervals, omissions)
        products.extend(_products(task, g, records, bounds[task], ranks))
    for name, rows in [('layouts', layouts), ('screen', intervals), ('omissions', omissions),
                       ('products', products), ('rank', ranks)]:
        bundle.write_csv(out / f'anchor-{name}.csv', rows)
    bundle.write_json(out / 'anchor-proof.json', dict(models=models, screen_pp=min(screens),
        scope='Fixed synthetic development calls only. The center is the recorded port output, not the workbook. '
              'Bounds use the verified maximum workbook discrepancy. Inferred scores are not new observations. '
              'No correctness claim outside these inputs or clinical assessment.'))
    clean = interaction_probes.write(out, panels, rectangles)
    interaction_witnesses.write(out, panels, rectangles, clean)
