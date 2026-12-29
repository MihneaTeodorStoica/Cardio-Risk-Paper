# SPDX-License-Identifier: MIT
"""Post hoc: can a completed exact interaction design hide an error at another joint corner?"""

from itertools import combinations, product
import math

import numpy as np
from scipy.optimize import linprog

from . import adapters, bundle, interaction_design, interaction_probes, readiness, relations
from .anchor_bounds import Geometry, PAD
from .comparisons import TOL, compare
from .registry import HERE, decode, read_csv, read_json

PLAN = HERE / 'fixtures/extension-sensitivity.json'
MENU = HERE / 'fixtures/finite-menu.json'


def _index(task, records, panel, clean, levels):
    controls = next(r for r in read_csv(readiness.RECEIPT) if r['task'] == task)
    books = next(r for r in read_csv(interaction_probes.BOOKS) if r['task'] == task)
    radii = {r['scope']: float(r['max_abs_current_pp']) for r in read_csv(HERE / 'fixtures/source-replay.csv')
             if r['task'] == task}
    radii['boundary'] = float(controls['max_abs_pp'])
    previous, joints = [], {}
    for r in records:
        p = adapters.entered(task, decode(r['inputs']), decode(r['units']))
        x = interaction_design.products(levels, p)
        if any(x):
            previous.append(dict(x=x, sex=str(p['sex']), source=r['source'], base=float(r['actual_pp']),
                                 display=float(r['expected_pp']) if r['source'] == 'paper' else None,
                                 uncertainty=radii[r['source']]))
    for key, rect in panel['rectangles'].items():
        if rect['task'] == task:
            x = interaction_design.products(levels, panel['requests'][key]['inputs'])
            joints[key] = dict(x=x, sex=rect['sex'], source='joint', base=clean[key], display=None,
                               uncertainty=float(books['max_abs_pp']))
    return previous, joints


def _interval(config, r, printed):
    if printed and r['source'] == 'paper':
        y, radius = r['display'], config['printed_radius_pp']
    else:
        y, radius = r['base'], config['tolerance_fraction']*TOL
    center = relations._linear(r['base'])
    return relations._linear(y-radius)-center, relations._linear(y+radius)-center


def _error(checks, changes, printed):
    error = 0.
    for r, dz in zip(checks, changes, strict=True):
        y = relations._risk(relations._linear(r['base']) + float(dz))
        if printed and r['source'] == 'paper':
            if compare(y, r['display'], '0.1')[0] != 'compatible':
                raise ValueError('witness violates a published interval')
        else:
            error = max(error, abs(y-r['base']) + r['uncertainty'] + PAD)
    if error > TOL:
        raise ValueError('witness exceeds a retained workbook comparison')
    return error


def _example(key, r, dz, error, names, beta):
    shift = relations._risk(relations._linear(r['base']) + float(dz))-r['base']
    lower = max(0., abs(shift)-r['uncertainty']-PAD)
    return dict(target=key, shift_pp=shift, target_lower_pp=lower,
                selected_numerical_upper_pp=error, result='counterexample' if lower > TOL else 'no witness',
                coefficients=';'.join(f'{name}={v:.16g}' for name, v in zip(names, beta, strict=True)))


def _witness(config, layout, previous, joints, printed, names):
    sex = layout['sex']
    sources = ['boundary', 'FHS cached', 'paper']
    used = sources[:sources.index(layout['through'])+1]
    checks = [r for r in previous if r['source'] in used and sex in ('both', r['sex'])]
    added = layout['first_best'].split(';')
    checks.extend(joints[k] for k in added)
    selected = {joints[k]['x'] for k in added}
    targets = {k: r for k, r in joints.items() if sex in ('both', r['sex']) and r['x'] not in selected}
    # The unknown is the change in log cumulative hazard. Every repeated row
    # imposes a constraint on the same change, even if its baseline is different.
    box = {}
    for r in checks:
        low, high = _interval(config, r, printed)
        lo, hi = box.get(r['x'], (-math.inf, math.inf))
        box[r['x']] = max(lo, low), min(hi, high)
    if len(box) != len(names) or any(not lo < 0 < hi for lo, hi in box.values()):
        raise ValueError('incomplete or infeasible direct comparison box')
    vertices = np.array(list(product(*box.values())))
    coefficients = np.linalg.solve(np.asarray(list(box), float), vertices.T).T
    design = np.array([r['x'] for r in [*checks, *targets.values()]], float)
    best = None
    for beta, changes in zip(coefficients, coefficients @ design.T, strict=True):
        error = _error(checks, changes[:len(checks)], printed)
        for (key, r), dz in zip(targets.items(), changes[len(checks):], strict=True):
            trial = _example(key, r, dz, error, names, beta)
            if best is None or abs(trial['shift_pp']) > abs(best['shift_pp']):
                best = trial
    return dict(task=layout['task'], through=layout['through'], sex=sex,
                source_precision='paper tenths' if printed else 'workbook', vertices=len(vertices), **best)


def _propagate(source, target, j):
    # A passed check bounds the underlying risk displacement at the source.
    # On an isolated product row the displacement in z scales by x_target/x_source.
    ratio = float(target['x'][j]/source['x'][j])
    center = relations._linear(source['base'])
    base = relations._linear(target['base'])
    radius = TOL + source['uncertainty'] + PAD
    ends = (base + ratio*(relations._linear(source['base'] + sign*radius)-center) for sign in (-1, 1))
    worst = max(abs(relations._risk(z)-target['base']) for z in ends)
    return math.ceil((worst + target['uncertainty'] + PAD)/TOL * 1e6)/1e6


def _sufficient(old, targets, j):
    # A high-display control has a stored unrounded fraction. No displayed
    # category, rounded answer or other non-isolating old row is used here.
    isolated = [r for r in old if r['source'] == 'boundary' and r['x'][j]
                and sum(map(bool, r['x'])) == 1]
    if isolated:
        bound = max(min(_propagate(s, t, j) for s in isolated) for t in targets.values())
        if bound <= 1:
            return [], bound
    if len(targets) == 2:
        bound, key = min((_propagate(s, t, j), k) for k, s in targets.items()
                         for other, t in targets.items() if k != other)
        if bound <= 1:
            return [key], bound
    return list(targets), ''


def _omit(config, checks, targets, printed, names, j):
    # Work in units of tolerance. The solver only proposes witnesses; it
    # cannot certify necessity without re-evaluating the nonlinear scores.
    matrix = np.array([r['x'] for r in checks], float)
    lo, hi = np.array([_interval(config, r, printed) for r in checks]).T / TOL
    best = None
    objective = np.zeros(len(names))
    for sign in (-1, 1):
        objective[j] = sign
        sol = linprog(objective, A_ub=np.vstack((matrix, -matrix)), b_ub=np.r_[hi, -lo],
                      bounds=(-1000, 1000), method='highs-ds')
        if not sol.success:
            raise ValueError(f'joint omission search: {sol.message}')
        beta = np.round(sol.x, 8)*TOL
        error = _error(checks, matrix @ beta, printed)
        for key, r in targets.items():
            trial = _example(key, r, beta[j]*float(r['x'][j]), error, names, beta)
            if best is None or trial['target_lower_pp'] > best['target_lower_pp']:
                best = trial
    return best


def _menu(config, task, previous, joints, names):
    for sex in ('both', '0', '1'):
        old = [r for r in previous if sex in ('both', r['sex'])]
        candidates = {k: r for k, r in joints.items() if sex in ('both', r['sex'])}
        for printed in ([False] if task.endswith('BMI') else [False, True]):
            for j, name in enumerate(names):
                targets = {k: r for k, r in candidates.items() if r['x'][j]}
                kept = old + [r for k, r in candidates.items() if k not in targets]
                selected, bound = _sufficient(old, targets, j)
                witness = _omit(config, kept, targets, printed, names, j)
                necessary = int(witness['result'] == 'counterexample')
                if necessary > len(selected):
                    raise ValueError('omission witness contradicts direct upper bound')
                yield dict(task=task, sex=sex, source_precision='paper tenths' if printed else 'workbook',
                           direction=name, lower_calls=necessary, upper_calls=len(selected),
                           selected=';'.join(selected), untested_upper_tau=bound, **witness)


def write(out, panels, panel, clean):
    config = read_json(PLAN)
    if (bundle.digest(PLAN) != read_json(MENU)['previous_sha256'] or
            bundle.digest(interaction_probes.DESIGN) != config['design_sha256'] or
            any(bundle.digest(out / k) != v for k, v in config['inputs_sha256'].items())):
        raise ValueError('layout or corner evidence differs from the sensitivity design')
    rows, menu = [], []
    for task, records in panels.items():
        levels = Geometry(bmi=task.endswith('BMI')).levels
        names = ['+'.join(pair) for pair in combinations(levels, 2)]
        previous, joints = _index(task, records, panel, clean, levels)
        menu.extend(_menu(config, task, previous, joints, names))
        for layout in read_csv(out / 'interaction-minima.csv'):
            if layout['task'] == task:
                for printed in ([False, True] if layout['through'] == 'paper' else [False]):
                    rows.append(_witness(config, layout, previous, joints, printed, names))
    bundle.write_csv(out / 'interaction-witnesses.csv', rows)
    bundle.write_csv(out / 'interaction-menu.csv', menu)
