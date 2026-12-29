# SPDX-License-Identifier: MIT
"""Deterministic development inputs. No sampling seeds, patches or target software."""

from itertools import combinations, product
import math

from . import adapters, controls, gates, port_cases, population_check, sampling
from .registry import FIELDS, SPECS

# Breaks in the documented parameterizations, not new clinical thresholds.
KNOTS = {'sbp': (110,), 'egfr': (60,), 'bmi': (25, 30), 'sdi': (4, 7), 'hba1c': (5.3,)}
PCE = 'PCE-2013'


def neighbors(value, integer):
    if integer:
        return value-1, value, value+1
    return math.nextafter(value, -math.inf), value, math.nextafter(value, math.inf)


def intake(spec, task):
    """Include both sides of *population* predicates independently of score acceptance."""
    entry = spec['tasks'][task]
    center = controls.control(task, SPECS[task]['fixed'].get('sex', 0))
    base = adapters.labelled(task, adapters.normalize(task, center))
    items = dict(port_cases._intake(entry, base))
    for rule in entry['rules'].values():
        for name, op, cut in rule['any_of']:
            if op not in ('<', '<=', '>', '>='):
                continue
            for x in neighbors(cut, entry['fields'][name]['kind'] == 'integer'):
                items[f'{name}:{x}'] = items['complete'] | {name: x}
    # The eGFR and albuminuria rule is disjunctive. One-axis probes can leave
    # the other arm true on every call, masking a strict/inclusive error.
    if task == 'SCORE2-Diabetes':
        for g, u in product((*neighbors(45, False), *neighbors(60, False)),
                            (*neighbors(30, False), *neighbors(300, False))):
            items[f'egfr:{g}:uacr:{u}'] = items['complete'] | dict(egfr=g, uacr=u)
    used = set()
    for key, facts in items.items():
        signature = tuple(sorted(facts.items()))
        if signature not in used:
            used.add(signature)
            yield dict(case=key, inputs=facts, expected=population_check.evaluate(spec, task, facts)['status'])


def _levels(meta):
    if meta['kind'] == 'flag':
        return (0, 1)
    if 'labels' in meta:
        return (0, len(meta['labels'])-1)
    top = meta['high']
    if meta['upper_open']:
        top = math.nextafter(top, -math.inf)
    return meta['low'], top


def _conditional(task, p):
    if task == 'Reynolds-Women':
        p['hba1c'] = (p['hba1c'] or 7.) if p['diabetes'] else None
    if task == 'QRISK3' and not p['sex']:
        p['erectile_dysfunction'] = 0
    if 'age_at_diabetes_diagnosis' in p:
        p['age_at_diabetes_diagnosis'] = min(p['age_at_diabetes_diagnosis'], p['age'])
    if 'years_since_diagnosis' in p:
        p['years_since_diagnosis'] = min(p['years_since_diagnosis'], p['age']-30)
        if not any(p[k] for k in adapters.DISEASE):
            p['cad'] = 1
    return p


def _cases(task, sex):
    fs, spec = FIELDS[task], SPECS[task]
    base = controls.control(task, sex)
    yield 'center', 'valid', base
    axes = {k: _levels(meta) for k, meta in fs.items() if k != 'sex' and k not in spec['fixed']}
    # Complementary patterns change many predictors, including flags. Then
    # vary every pair alone. Retain the single changes for interaction tests.
    for period, bit in product((0, 1, 2, 4, 8, 16), (1, 0)):
        changes = {k: levels[bit ^ bool(i & period)] for i, (k, levels) in enumerate(axes.items())}
        yield f'joint:{period}:{bit}', 'valid', _conditional(task, base | changes)
    for (a, aa), (b, bb) in combinations(axes.items(), 2):
        for i, j in product((0, 1), repeat=2):
            yield f'pair:{a}:{b}:{i}{j}', 'valid', _conditional(task, base | {a: aa[i], b: bb[j]})
    for k, meta in fs.items():
        yield f'omit:{k}', 'omit', {n: v for n, v in base.items() if n != k}
        yield f'null:{k}', 'null', base | {k: None}
        if 'labels' not in meta:
            yield f'zero:{k}', 'zero', base | {k: 0}
        if k not in axes:
            continue
        if 'labels' in meta or meta['kind'] == 'flag':
            for i in range(len(meta.get('labels', (0, 1)))):
                yield f'level:{k}:{i}', 'valid', _conditional(task, base | {k: i})
            if k == 'diabetes' and task == 'Reynolds-Women':
                yield 'diabetic:null', 'null', base | {'diabetes': 1}
                yield 'diabetic:omit', 'omit', {n: v for n, v in (base | {'diabetes': 1}).items() if n != 'hba1c'}
                yield 'diabetic:zero', 'zero', base | {'diabetes': 1, 'hba1c': 0}
            continue
        low, high = meta['low'], meta['high']
        seams = [low, high]
        if task.startswith('PREVENT-'):
            seams.extend(KNOTS.get(k, ()))
            seams.extend({'hdl_chol': (20, 100), 'total_chol': (130, 320)}.get(k, ()))
        if k == 'age':
            for _, band in sampling.bands(task):
                seams.extend(band['ages'])
            yield 'fraction:age', 'fraction', base | {k: high+.5}
        for cut in dict.fromkeys(seams):
            for side, v in enumerate(neighbors(cut, meta['kind'] == 'integer'), -1):
                q = base | {k: v}
                if k == 'hba1c' and task == 'Reynolds-Women':
                    q['diabetes'] = 1
                if k == 'age_at_diabetes_diagnosis':
                    q['age'] = fs['age']['high']
                yield f'edge:{k}:{cut}:{side}', 'edge', q
        if low >= 0:
            yield f'negative:{k}', 'negative', base | {k: -max(1, low)}
            yield f'large:{k}', 'large', base | {k: 2*high}
    if 'hdl_chol' in fs:
        for side in (0, 1):
            yield f'order:{side}', 'order', base | {'hdl_chol': base['total_chol'] + side}
    if task == 'QRISK3':
        yield 'conflict:diabetes', 'conflict', base | {'diabetes': 'both'}
    if 'age_at_diabetes_diagnosis' in base:
        for side in (-1, 0, 1):
            yield f'diagnosis:{side}', 'edge', base | {'age_at_diabetes_diagnosis': base['age']+side}
    if 'years_since_diagnosis' in base:
        for side in (-1, 0, 1):
            yield f'duration:{side}', 'edge', base | {'age': 40, 'years_since_diagnosis': 10+side}
    # A finite, nonrandom development grid for contrasting local equations and
    # finding scores close to cuts. No threshold-enriched study sample is read.
    if spec['bands'] or task == PCE:
        ages = fs['age']
        for i in range(5):
            age = ages['low'] + (ages['high']-ages['low'])*i//4
            for sbp in range(int(fs['sbp']['low']), int(fs['sbp']['high'])+1, 2):
                yield f'grid:{age}:{sbp}', 'valid', base | dict(age=age, sbp=sbp)


def catalog(task, seen=None):
    """Deduplicate wire forms, preserving omission, null and measured zero."""
    if not FIELDS[task]:
        raise ValueError(f'{task}: no executable input specification')
    cases, used = {}, set()
    for sex in ([SPECS[task]['fixed']['sex']] if 'sex' in SPECS[task]['fixed'] else (0, 1)):
        for name, kind, codes in _cases(task, sex):
            row = adapters.normalize(task, codes)
            if kind == 'valid' and row is None:
                continue
            key = tuple(sorted(codes.items()))
            if key in used:
                continue
            used.add(key)
            p = {k: FIELDS[task][k]['labels'][v] if 'labels' in FIELDS[task][k] and type(v) is int else v
                 for k, v in codes.items()}
            if row is not None and seen is not None:
                seen.reserve(task, row)
            # Missing optional fields may be valid. Their wire representations
            # still require an explicit declaration of support by a native API.
            if row is not None and kind not in ('omit', 'null'):
                kind = 'valid'
            cases[f'{sex}:{name}'] = dict(kind=kind, accepted=row is not None, inputs=p)
    return cases


def digest(cases):
    # Generation order is a final tie-break and therefore part of the receipt.
    return gates.fingerprint(list(cases.items()))
