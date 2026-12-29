# SPDX-License-Identifier: MIT
"""Synthetic engineering probes. Wrapper rejection is never credited to ClinRisk."""

import math
from pathlib import Path
import subprocess

from .adapters import DISEASE, FACTOR, SLOPE, OFFSET, labelled, normalize, request
from .registry import FIELDS, SPECS
from .smart import RATIOS


def compile_qrisk(root):
    folder = Path(root) / 'reference/qrisk3'
    subprocess.run(['cc', '-O0', '-std=c99', 'harness.c', '-lm', '-o', 'qrisk3'], cwd=folder, check=True)
    return folder / 'qrisk3'


def _c_line(row):
    p = request('QRISK3', row)
    if normalize('QRISK3', p) != row:
        raise ValueError('unsafe QRISK3 input: wrapper rejection')
    leading = ('sex', 'age', 'af', 'atypical_antipsychotics', 'corticosteroids', 'erectile_dysfunction',
               'migraine', 'rheumatoid_arthritis', 'ckd', 'severe_mental_illness', 'sle', 'bp_treated')
    fields = [p[k] for k in leading] + [int(p['diabetes'] == 1), int(p['diabetes'] == 2), p['bmi'],
              p['ethnicity'] + 1, p['family_history'], p['chol_hdl_ratio'], p['sbp'], p['sbp_sd'],
              p['smoking'], p['townsend']]
    return ','.join(map(str, fields)) + '\n'


def c_scores(binary, rows):
    lines = ''.join(_c_line(row) for row in rows)
    proc = subprocess.run([binary], input=lines, text=True, capture_output=True, check=True)
    values = [float(s) for s in proc.stdout.splitlines()]
    if len(values) != len(rows) or not all(0 <= v <= 100 for v in values):
        raise ValueError('malformed ClinRisk C results (expected one finite percent per row)')
    return values


def units(task, mmol=False):
    result = {k: 'label' if 'labels' in f else f['unit'] for k, f in FIELDS[task].items()}
    if mmol:
        for k in ('total_chol', 'hdl_chol'):
            if k in result:
                result[k] = 'mmol/L'
    return result


def control(task, sex=0):
    p = {}
    for k, f in FIELDS[task].items():
        if 'labels' in f:
            p[k] = 0
        elif f['kind'] == 'flag':
            p[k] = int(k == 'cad')
        else:
            x = (f['low'] + f['high']) / 2
            p[k] = int(x) if f['kind'] == 'integer' else x
    p.update(sex=sex)
    p.update(SPECS[task]['fixed'])
    if 'age_at_diabetes_diagnosis' in p:
        p['age_at_diabetes_diagnosis'] = 35
    if task == 'Reynolds-Women':
        p['hba1c'] = None
    if 'years_since_diagnosis' in p:
        p['years_since_diagnosis'] = 5.
    return p


def _variants(t, p):
    yield 'interior', p
    for k, f in FIELDS[t].items():
        if k == 'sex':
            continue
        if f['kind'] == 'flag':
            base = p | ({'pad': 1} if k == 'cad' else {})
            if k == 'diabetes' and t == 'Reynolds-Women':
                base['hba1c'] = 7.
            yield k + ':flip', base | {k: 1-p[k]}
        elif f['kind'] == 'category':
            for i in range(1, len(f['labels'])):
                yield k + ':' + f['labels'][i], p | {k: i}
        else:
            base = p
            if k == 'hba1c' and t == 'Reynolds-Women':
                base = p | {'diabetes': 1}
            if k == 'age_at_diabetes_diagnosis':
                base = p | {'age': 69}
            edges = [f['low'], f['high']]
            if t.startswith('PREVENT-'):
                edges += {'hdl_chol': [20, 100], 'total_chol': [130, 320]}.get(k, [])
            for edge in edges:
                for side in (-1, 0, 1):
                    value = edge + side if f['kind'] == 'integer' else (
                        math.nextafter(edge, math.copysign(math.inf, side)) if side else edge)
                    yield f'{k}:{edge}:{side:+d}', base | {k: value}
        if k in SPECS[t]['optional']:
            yield k + ':missing', p | {k: None}
        else:
            yield k + ':required', p | {k: None}
    if 'hdl_chol' in p:
        yield 'hdl_not_below_total', p | {'hdl_chol': p['total_chol']}
    if t == 'QRISK3':
        for age in (25, 84):
            for dm in (1, 2):
                yield f'interaction:{age}:{dm}', p | dict(age=age, diabetes=dm, ethnicity=8, smoking=4,
                        bp_treated=1, af=1, ckd=1, migraine=1, erectile_dysfunction=p['sex'], townsend=8, sbp_sd=25)
    if t.startswith('Globorisk-'):
        country = FIELDS[t]['country']
        for code in country['missing_hazards'] + country['missing_means']:
            yield 'country:' + code, p | {'country': code}
    if t.startswith('Framingham-'):
        yield 'high_display', p | dict(age=74, smoker=1, bp_treated=1, diabetes=1, sbp=190.)
    if t == 'SMART2':
        yield 'no_disease', p | dict.fromkeys(DISEASE, 0)
        yield 'duration_exceeds_age', p | {'age': 40, 'years_since_diagnosis': 11}
        for reg in list(RATIOS)[4:]:
            yield 'calibration:' + reg, p | {'region': reg}
    if t == 'Reynolds-Women':
        yield 'diabetic_missing', p | {'diabetes': 1, 'hba1c': None}
    if t == 'SCORE2-Diabetes':
        yield 'future_diagnosis', p | {'age_at_diabetes_diagnosis': p['age'] + 1}
    if t.startswith('PREVENT-'):
        for dm in (0, 1):
            for sdi in range(1, 11) if 'sdi' in p else (None,):
                row = p | {'diabetes': dm}
                if sdi:
                    row['sdi'] = sdi
                yield f'addon:{dm}:{sdi}', row
            yield f'absent:{dm}', p | {'diabetes': dm} | dict.fromkeys(SPECS[t]['optional'])


def probes(t):
    """Yield source measurements, units and normalized wrapper result separately."""
    for sex in ([SPECS[t]['fixed']['sex']] if 'sex' in SPECS[t]['fixed'] else [0, 1]):
        base = control(t, sex)
        for name, p in _variants(t, base):
            row = normalize(t, p)
            if name == 'interior' and row is None:
                raise ValueError(f'{t}: invalid interior control')
            record = {}
            for k, f in FIELDS[t].items():
                v = p[k]
                if 'labels' in f and not isinstance(v, str):
                    v = f['labels'][v] if v is not None else 'missing'
                record[k] = v
            yield f'{sex}:{name}', record, units(t), row
        row = normalize(t, base)
        original = labelled(t, row)
        for k in ('total_chol', 'hdl_chol', 'hba1c'):
            if original.get(k) is None:
                continue
            if k == 'hba1c':
                if FIELDS[t][k]['unit'] == '%':
                    unit, value = 'mmol/mol', (original[k] - OFFSET) / SLOPE
                else:
                    unit, value = '%', original[k]*SLOPE + OFFSET
            else:
                unit, value = 'mmol/L', original[k]*FACTOR
            yield f'{sex}:equivalent:{k}', original | {k: value}, units(t) | {k: unit}, row
