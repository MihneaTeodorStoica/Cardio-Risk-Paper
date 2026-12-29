# SPDX-License-Identifier: MIT
"""Development-only Framingham rectangles, separate from the historical and locked comparisons."""

from decimal import Decimal, ROUND_CEILING, localcontext
from itertools import combinations

from . import adapters, bundle, controls, engines, gates, interaction_design, readiness, rectangles, relations
from .anchor_bounds import Geometry
from .comparisons import TOL
from .registry import HERE, SPECS, read_csv, read_json, unique

DESIGN = HERE / 'fixtures/extension-design.json'
BOOKS = HERE / 'fixtures/rectangle-replay.csv'


def _panel():
    requests, tests = {}, {}
    for task in engines.FHS:
        model = SPECS[task]['options']['model']
        levels = Geometry(bmi=model == 'bmi').levels
        fields = list(levels)
        for sex in ('0', '1'):
            prefix = f'{model}:{sex}:'
            for names in [(), *((k,) for k in fields), *combinations(fields, 2)]:
                p = controls.control(task, int(sex))
                p.update({k: levels[k][0] for k in names})
                key = prefix + ('+'.join(names) or 'center')
                row = adapters.normalize(task, p)
                if row is None:
                    raise ValueError(f'{key}: invalid rectangle input')
                requests[key] = dict(task=task, inputs=adapters.labelled(task, row), units=controls.units(task))
                if len(names) == 2:
                    a, b = names
                    product, = (v for v in interaction_design.products(levels, p) if v)
                    tests[key] = dict(task=task, sex=sex, product=str(product),
                                      corners=[prefix+'center', prefix+a, prefix+b, key])
    return dict(requests=requests, rectangles=tests, source=relations.SOURCE, tolerance_pp=TOL,
                scope='Framingham Heart Study 2008 general CVD. Development software checks only. '
                      'A compatible interval does not establish correct scores. Null bounds are open-ended '
                      'unless the contrast was blocked by a refusal. No clinical use.')


def _cases(panel, task):
    return [(key, adapters.normalize(task, adapters.entered(task, r['inputs'], r['units'])))
            for key, r in panel['requests'].items() if r['task'] == task]


def reserve(seen):
    panel = _panel()
    for task in engines.FHS:
        for _, row in _cases(panel, task):
            seen.reserve(task, row)
    return panel


def _scores(panel, task):
    cases = _cases(panel, task)
    scores = adapters.exact(task, [row for _, row in cases])
    keys = dict(task=task, n=len(cases), source_sha256=engines.source_hash(task),
                inputs_sha256=readiness.control_fingerprint(task, cases, scores))
    return keys, cases, dict(zip((k for k, _ in cases), map(float, scores), strict=True))


def replay(session):
    panel = _panel()
    for task in engines.FHS:
        keys, cases, clean = _scores(panel, task)
        answers = session.scores(task, [row for _, row in cases])
        differences = {k: abs(clean[k]-v) for (k, _), v in zip(cases, answers, strict=True)}
        yield keys | dict(new_pairs=sum(k in panel['rectangles'] for k in clean),
                          max_abs_pp=max(differences.values()),
                          over_tolerance=';'.join(k for k, d in differences.items() if d > TOL),
                          observed_sha256=gates.fingerprint(answers))


def _example(panel, receipts):
    clean = {}
    for task in engines.FHS:
        keys, _, scores = _scores(panel, task)
        r = receipts[task]
        if (any(r[k] != str(v) for k, v in keys.items()) or int(r['new_pairs']) != sum(
                k in panel['rectangles'] for k in scores) or not 0 <= float(r['max_abs_pp']) <= TOL
                or r['over_tolerance'] or len(bytes.fromhex(r['observed_sha256'])) != 32):
            raise ValueError(f'{task}: check the rectangle replay against the original workbook')
        clean.update(scores)
    return clean


def _ceiling(x):
    return float(x.quantize(Decimal('1e-10'), rounding=ROUND_CEILING))


def _envelope(panel, bounds):
    # The low endpoint is farthest from the center in log units on every axis.
    # Thus each product is bounded in absolute value by the one in its rectangle.
    for task in engines.FHS:
        levels = Geometry(bmi=task.endswith('BMI')).levels
        if not all(lo*hi <= mid**2 for lo, mid, hi in levels.values()):
            raise ValueError('low corners no longer dominate the product bounds')
        for sex in ('0', '1'):
            selected = {k: r for k, r in panel['rectangles'].items() if r['task'] == task and r['sex'] == sex}
            unbounded = sum(bounds[k]['status'] == 'unbounded' for k in selected)
            if any(bounds[k]['status'] not in ('compatible', 'unbounded') for k in selected):
                raise ValueError('unchanged controls do not support the stated additive null')
            z = pp = ''
            if not unbounded:
                total = sum(Decimal(str(max(-bounds[k]['lower'], bounds[k]['upper'])))*Decimal(r['product'])
                            for k, r in selected.items())
                # The derivative of percentage risk with respect to z is at most 100/e < 37.
                z, pp = _ceiling(total), min(100, _ceiling(37*total))
            yield dict(task=task, sex=sex, terms=len(selected), unbounded=unbounded, max_log_shift_bound=z,
                       max_pp_bound=pp)


def _sensitivity(panel, clean, magnitudes, out):
    intervals, envelopes, tests, witness = [], [], [], []
    hidden = rectangles.add_hidden_pair(panel, clean)
    for step, cap in [('', False), ('0.1', False), ('0.1', True), ('1', False), ('1', True)]:
        form = dict(step_pp=step or 'unrounded', cap_30=int(cap))
        values = {k: rectangles.display(x, step, cap) for k, x in clean.items()}
        bounds = rectangles.evaluate(panel, values, step, cap)
        intervals.extend(form | dict(pair=k) | v for k, v in bounds.items())
        envelopes.extend(form | r for r in _envelope(panel, bounds))
        prior = rectangles.evaluate(panel, {k: rectangles.display(x, step, cap) for k, x in hidden.items()}, step, cap)
        boxes = {k: rectangles._interval(v, TOL, step, cap) for k, v in values.items()}
        for key, rect in panel['rectangles'].items():
            base, product = clean[key], float(rect['product'])
            label = form | dict(pair=key)
            tests.append(label | dict(perturbation='prior BMI combination', coefficient='',
                                      changed=int(abs(hidden[key]-base) > TOL), status=prior[key]['status']))
            original = boxes[key]
            for size in magnitudes:
                for coefficient in (-size, size):
                    # No other corner has both of these inputs away from center.
                    trial = relations._risk(relations._linear(base) + coefficient*product)
                    shown = rectangles.display(trial, step, cap)
                    boxes[key] = rectangles._interval(shown, TOL, step, cap)
                    result = rectangles.contrast(rect, boxes)
                    tests.append(label | dict(perturbation='single', coefficient=coefficient,
                                              changed=int(abs(trial-base) > TOL), status=result['status']))
            boxes[key] = original
            if step and not cap:
                # All these terms can coexist. Each affects just its own joint corner.
                upper = float(values[key]) + float(step)/2
                target = (base+upper)/2
                beta = (relations._linear(target)-relations._linear(base))/product
                trial = relations._risk(relations._linear(base)+beta*product)
                if not beta > 0 or rectangles.display(trial, step, False) != values[key]:
                    raise ValueError('failed to construct a hidden positive interaction')
                witness.append(label | dict(coefficient=beta, shift_pp=trial-base))
    for suffix, rows in (('bounds', intervals), ('envelopes', envelopes), ('trials', tests), ('hidden', witness)):
        bundle.write_csv(out / f'rectangle-{suffix}.csv', rows)


def write(out, records, panel):
    plan = read_json(DESIGN)
    gates.check_baseline(out, plan['previous_sha256'], 'extension')
    receipts = unique((r['task'], r) for r in read_csv(BOOKS))
    clean = _example(panel, receipts)
    interaction_design.write(out, records, panel)
    with localcontext() as ctx:
        ctx.prec = 48
        _sensitivity(panel, clean, plan['magnitudes'], out)
    bundle.write_json(out / rectangles.PANEL, panel)
    bundle.write_json(out / rectangles.EXAMPLE, clean)
    return clean
