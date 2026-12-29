# SPDX-License-Identifier: MIT
"""One public request contract. Only the exact scorer loads the implementation."""

from collections.abc import Mapping
from functools import lru_cache
from math import isfinite

import numpy as np

from experiments.public_synthetic.adapters import _validated_vector
from .registry import FIELDS, PROTOCOL, SPECS, TASKS

LIPIDS = ('total_chol', 'hdl_chol')
FACTOR = PROTOCOL['units']['cholesterol_mg_dl_to_mmol_l']
SLOPE, OFFSET = PROTOCOL['units']['ifcc_to_ngsp']
UNITS = {t: {k: f['unit'] for k, f in FIELDS[t].items()} for t in TASKS}
DISEASE = PROTOCOL['rules']['nonempty_disease']


def convert(name, value, source, target):
    if not source or not target:
        raise ValueError(f'{name}: units required')
    if source == target:
        return value
    if name in LIPIDS and {source, target} == {'mg/dL', 'mmol/L'}:
        return value * FACTOR if source == 'mg/dL' else value / FACTOR
    if name == 'hba1c' and {source, target} == {'%', 'mmol/mol'}:
        return value * SLOPE + OFFSET if target == '%' else (value - OFFSET) / SLOPE
    raise ValueError(f'{name}: invalid unit {source!r}')


def normalize(task, record):
    """Strict engineering envelope, distinct from raw package acceptance."""
    fs, spec = FIELDS[task], SPECS[task]
    if not fs or set(record) - fs.keys() - {'task', 'units'}:
        return None
    if 'units' in record and record['units'] != UNITS[task]:
        return None
    result = []
    for key, f in fs.items():
        x = record.get(key)
        if x is None and key in spec['optional']:
            result.append(None)
            continue
        if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, float, np.integer, np.floating)):
            return None
        if f['kind'] in ('category', 'flag'):
            end = len(f['labels']) if f['kind'] == 'category' else 2
            if not isinstance(x, (int, np.integer)) or not 0 <= x < end:
                return None
            x = int(x)
        else:
            if not f['low'] <= x <= f['high'] or (f['upper_open'] and x == f['high']):
                return None
            if f['kind'] == 'integer' and int(x) != x:
                return None
            x = int(x) if f['kind'] == 'integer' else float(x)
        if key in spec['fixed'] and x != spec['fixed'][key]:
            return None
        result.append(x)
    if 'hdl_chol' in fs and record['hdl_chol'] >= record['total_chol']:
        return None
    rules = spec['rules']
    if 'female_ed_zero' in rules and not record['sex'] and record['erectile_dysfunction']:
        return None
    if 'diagnosis_by_age' in rules and record['age_at_diabetes_diagnosis'] > record['age']:
        return None
    if 'hba1c_iff_diabetes' in rules and (record.get('hba1c') is not None) != bool(record['diabetes']):
        return None
    if 'nonempty_disease' in rules and not any(record[k] for k in DISEASE):
        return None
    if 'duration_by_age' in rules and record['years_since_diagnosis'] > record['age'] - 30:
        return None
    return tuple(result)


def request(task, row):
    return {'task': task, **dict(zip(FIELDS[task], row, strict=True))}


def entered(task, record, units):
    """Convert a typed source record (category labels) to canonical study codes."""
    if units.keys() != FIELDS[task].keys() or record.keys() != units.keys():
        raise ValueError(f'{task}: missing source fields or units')
    values = {}
    for k, f in FIELDS[task].items():
        v = record[k]
        if f['kind'] == 'category':
            if units[k] != 'label' or not isinstance(v, str):
                raise ValueError(f'{task}: invalid category or unit for {k}')
            values[k] = f['labels'].index(v)
        elif v is None:
            convert(k, 1, units[k], f['unit'])
            values[k] = None
        else:
            if type(v) not in (int, float) or not isfinite(v):
                raise ValueError(f'{task}: invalid {k}')
            values[k] = convert(k, v, units[k], f['unit'])
    return values


def labelled(task, row):
    return {k: f['labels'][v] if 'labels' in f else v
            for (k, f), v in zip(FIELDS[task].items(), row, strict=True)}


@lru_cache(maxsize=None)
def implementation(task):
    import cvd_risk
    return getattr(cvd_risk, SPECS[task]['implementation'])


def _call(task, columns, options):
    for k in LIPIDS:
        if k in columns:
            columns[k] = columns[k] * FACTOR
    return np.asarray(implementation(task)(**columns, **options), dtype=np.float64)


def exact(task, rows):
    if not len(rows):
        return np.empty(0, dtype=np.float64)
    matrix = np.asarray(rows, dtype=np.float64)
    columns = {}
    for i, (k, f) in enumerate(FIELDS[task].items()):
        col = matrix[:, i]
        columns[k] = np.take(f['labels'], col.astype(np.intp)) if 'labels' in f else col
    return _validated_vector(task, _call(task, columns, SPECS[task]['options']), len(rows), 1.) * 100


def probe(task, records, units, **options):
    """Source probes retain fractional ages, unsupported labels and explicit NaN rejections."""
    fs = FIELDS[task]
    if units.keys() != fs.keys() or any(r.keys() != fs.keys() for r in records):
        raise ValueError(f'{task}: incomplete probe schema')
    columns = {}
    for k, f in fs.items():
        if 'labels' in f:
            if units[k] != 'label' or any(not isinstance(r[k], str) for r in records):
                raise ValueError(f'{task}: invalid source labels')
            columns[k] = [r[k] for r in records]
        else:
            if any(r[k] is not None and (type(r[k]) not in (int, float) or not isfinite(r[k])) for r in records):
                raise ValueError(f'{task}: nonnumeric source field {k}')
            col = np.array([r[k] for r in records], dtype=float)
            columns[k] = convert(k, col, units[k], f['unit'])
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        scores = _call(task, columns, SPECS[task]['options'] | options)
    if scores.shape != (len(records),) or np.any((scores < 0) | (scores > 1)):
        raise ValueError(f'{task}: malformed probe result')
    return [None if np.isnan(v) else float(100*v) for v in scores]


def route(records, scorer=exact):
    batches, results = {}, []
    for rec in records:
        task = rec.get('task') if isinstance(rec, Mapping) else None
        task = task if isinstance(task, str) else None
        spec = SPECS.get(task)
        item = dict(task=task, status='unsupported_task', endpoint=spec and spec['endpoint'],
                    horizon_years=spec and spec['horizon_years'], risk_percent=None)
        results.append(item)
        if spec is None:
            continue
        if not spec['implementation']:
            item['status'] = 'unavailable'
            continue
        item['status'] = 'invalid_input'
        row = normalize(task, rec)
        if row is not None:
            rows, outputs = batches.setdefault(task, ([], []))
            rows.append(row)
            outputs.append(item)
    for task, (rows, outputs) in batches.items():
        scores = _validated_vector(task, scorer(task, rows), len(rows), 100.)
        for item, value in zip(outputs, scores, strict=True):
            item.update(status='ok', risk_percent=float(value))
    return results
