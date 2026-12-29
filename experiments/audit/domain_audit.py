# SPDX-License-Identifier: MIT
"""Project named equations onto real one-dimensional slices. No study draws or fits."""

import ast
from decimal import Decimal as D
from importlib.metadata import distribution
from itertools import product

from . import adapters, band_audit, bundle, controls, domain_bounds, sources
from .enclosure import DOWN, UP, Interval, enclose
from .registry import FIELDS, HERE, PROTOCOL, SPECS, read_json

DESIGN = HERE / PROTOCOL['secondary']['domain_design']
DESIGN_SHA256 = 'da7165595f63a99a3d2b98f2c41ae308faf6fa25ba8b2d60182a949a37f846fb'


def _models(name, pins):
    """Read decimal tokens, not the nearest binary64 constants. Do not execute source."""
    key = f'cvd_risk/{name}/coefficients.py'
    path = distribution('cvd-risk').locate_file(key)
    pins[key] = sources.PINS['wheel_files'][key]
    if bundle.digest(path) != pins[key]:
        raise ValueError(f'{key}: coefficient digest differs')
    source = path.read_bytes()
    lines = source.splitlines()
    assignment, = [v for v in ast.parse(source).body if isinstance(v, ast.Assign)
                   and isinstance(v.targets[0], ast.Name) and v.targets[0].id == 'MODELS']

    def literal(node):
        if isinstance(node, ast.Dict):
            return {literal(k): literal(v) for k, v in zip(node.keys, node.values, strict=True)}
        if isinstance(node, ast.Tuple):
            return tuple(map(literal, node.elts))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return literal(node.operand).copy_negate()
        if isinstance(node, ast.Constant):
            if isinstance(node.value, str):
                return node.value
            return D(lines[node.lineno-1][node.col_offset:node.end_col_offset].decode('ascii'))
        raise ValueError('unsupported coefficient literal')

    return literal(assignment.value)


def _limits(v):
    unit = D('1e-24')
    return [str(DOWN.quantize(v.lo, unit)), str(UP.quantize(v.hi, unit))]


def _family(task, axis, name, sex, flags, ages, z, b):
    lo, hi = ages
    treated, smoker, diabetes = flags
    key = f'{task}:{axis}:{name}:{sex}:{lo}:{treated}{smoker}{diabetes}'
    return dict(curve=key, task=task, axis=axis, scope=name, sex=sex, age_min=lo, age_max=hi,
                bp_treated=treated, smoker=smoker, diabetes=diabetes,
                pivot=int(controls.control(task)[axis]), z=_limits(z), b=_limits(b))


def _fhs(task, axis, sex, model):
    f = FIELDS[task]
    center = controls.control(task)
    names = {'sbp': 'ln_sbp', 'bmi': 'ln_bmi', 'total_chol': 'ln_tc', 'hdl_chol': 'ln_hdl'}
    # The BMI endpoint is used only as a limit. The wrapper still excludes 40.
    low, high = f['age']['low'], f['age']['high']
    constant = (-enclose(model['s0']).ln()).ln() - model['mean']
    for scope in ('interior', 'box'):
        width = 1 if scope == 'interior' else 5
        flags = [(0, 0, 0)] if scope == 'interior' else product((0, 1), repeat=3)
        logs = {}
        for k in names.keys() & f.keys():
            v = enclose(str(center[k])) if scope == 'interior' or k == axis else Interval(
                D(str(f[k]['low'])), D(str(f[k]['high'])))
            logs[k] = v.ln()
        for tr, sm, dm in flags:
            terms = names | {'sbp': 'ln_sbp_treated' if tr else 'ln_sbp_untreated'}
            z = constant + enclose(model['smoker'])*sm + enclose(model['diabetes'])*dm
            for k in names:
                if k in logs:
                    z += logs[k] * model[terms[k]]
            for age in range(low, high+1, width):
                last = min(high, age+width-1)
                base = z + Interval(D(age), D(last)).ln()*model['ln_age']
                yield _family(task, axis, scope, sex, (tr, sm, dm), (age, last), base, enclose(model[terms[axis]]))


def _power(base, exponent):
    value = enclose(1)
    for _ in range(abs(int(exponent))):
        value *= base
    return enclose(1)/value if exponent < 0 else value


def _qrisk(sex, model):
    task = 'QRISK3'
    p = controls.control(task)
    age_range = FIELDS[task]['age']
    # All flags and smoking indicators are off. Both initial categories
    # contribute zero. Only age modifies the pressure coefficient.
    coefficients = model['terms']
    if (model['ethnicity'][1] or model['smoking'][0] or
            {k for k in coefficients if 'sbp' in k} != {('sbp',), ('age_1', 'sbp'), ('age_2', 'sbp')}):
        raise ValueError('QRISK3 pressure or reference-category structure differs')
    base = (-enclose(model['survivor']).ln()).ln()
    bmi = enclose(str(p['bmi'])) / 10
    inverse = _power(bmi, -2)
    for age in range(age_range['low'], age_range['high']+1):
        a = enclose(age)/10
        powers = [_power(a, n) for n in model['age_powers']]
        x = dict(age_1=powers[0], age_2=powers[1], bmi_1=inverse, bmi_2=inverse*bmi.ln(),
                 rati=enclose(str(p['chol_hdl_ratio'])), sbp=enclose(str(p['sbp'])),
                 sbps5=enclose(str(p['sbp_sd'])), town=enclose(str(p['townsend'])))
        x = {k: v-model['means'][k] for k, v in x.items()}
        b = enclose(coefficients['sbp',])
        z = base
        for factors, beta in coefficients.items():
            if not all(name in x for name in factors):
                continue
            term = enclose(beta)
            for name in factors:
                term *= x[name]
            z += term
            if len(factors) == 2 and factors[1] == 'sbp':
                b += x[factors[0]] * beta
        yield _family(task, 'sbp', 'interior', sex, (0, 0, 0), (age, age), z, b)


def _anchors(curves, old):
    lines = {t['task']: t['lines'] for t in old['tasks']}
    seen = set()
    rows = []
    for r in curves:
        if r['scope'] != 'interior':
            continue
        task = r['task']
        sex = FIELDS[task]['sex']['labels'].index(r['sex'])
        line = lines[task][sex]
        for key, age, stored in line['points']:
            if age != r['age_min']:
                continue
            p = adapters.entered(task, line['fixed'] | dict(age=age), line['units'])
            if p != controls.control(task, sex) | dict(age=age):
                raise ValueError(f'{task}: interior coordinates changed')
            z = Interval(*map(D, r['z']))
            y = 100 * (1-(-z.exp()).exp())
            if (y-D(stored)).abs_max() > D(old['tolerance_pp']):
                raise ValueError(f'{task}/{key}: equation and old control differ')
            seen.add((task, key))
            rows.append(dict(curve=r['curve'], case=key, stored_pp=stored,
                             difference_upper_pp=UP.quantize((y-D(stored)).abs_max(), D('1e-18'))))
    if len(seen) != 30 or len(rows) != 40:
        raise ValueError('incomplete equation anchor checks')
    return rows


def write(out):
    plan = band_audit.check_design(out, DESIGN, DESIGN_SHA256)['domain']
    pins = {}
    fhs, qr = (_models(name, pins) for name in ('framingham', 'qrisk3'))
    curves = []
    for task in plan['candidates']:
        for axis in ('sbp', 'hdl_chol'):
            if axis not in FIELDS[task]:
                continue
            field = FIELDS[task][axis]
            if plan[axis][:2] != [field['low'], field['high']] or field['upper_open']:
                raise ValueError('certificate domain differs from study envelope')
            for sex in FIELDS[task]['sex']['labels']:
                if task == 'QRISK3':
                    curves.extend(_qrisk(sex, qr[sex]))
                else:
                    curves.extend(_fhs(task, axis, sex, fhs[SPECS[task]['options']['model']][sex]))
    bands = {k: dict(ages=v['ages'], cuts=list(map(str, v['cuts']))) for k, v in PROTOCOL['bands'].items()}
    data = dict(plan=plan, design_sha256=DESIGN_SHA256, sources=pins, bands=bands, curves=curves)
    bundle.write_json(out / 'domain-inputs.json', data)
    bundle.write_csv(out / 'domain-anchors.csv', _anchors(curves, read_json(out / 'age-controls.json')))
    for name, rows in domain_bounds.evaluate(data).items():
        bundle.write_csv(out / (name+'.csv'), rows)
