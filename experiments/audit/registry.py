# SPDX-License-Identifier: MIT
"""Join the public inventory, limits and draft specifications before any work."""

import csv
from datetime import date
import json
from math import isfinite
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FAMILIES = ('Framingham', 'Globorisk', 'MESA', 'PCE', 'PREVENT', 'QRISK3', 'Reynolds', 'SCORE2', 'SMART', 'WHO')
COUNTS = (2, 2, 2, 1, 15, 1, 2, 3, 2, 2)
RATES = ('max_exceedance_rate', 'max_up_rate', 'max_down_rate')
LIMITS = ('task', 'status', 'population', 'absolute_error_pp', *RATES, 'rationale', 'source', 'reviewer', 'date')
REFERENCE_USES = ('reference_execution', 'reference_pairs', 'score_generation')
FIT_USES = ('score_generation', 'synthetic_scores', 'training', 'trained_weights')
USES = (*REFERENCE_USES[:2], *FIT_USES)
REVIEW = ('domain', *FIT_USES, 'release_terms', 'joint_terms', 'reviewer', 'date')
COLUMNS = tuple('task family version correction primary_key doi population exclusions outcome horizon_years region_year units missingness published_domain software_domain implementation comparator source_url precision authority lineage rights limitations'.split())


def unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f'duplicate key: {key}')
        result[key] = value
    return result


def _constant(value):
    raise ValueError(f'not a finite number: {value}')


def decode(data):
    return json.loads(data, object_pairs_hook=unique, parse_constant=_constant)


def read_json(path):
    return decode(path.read_bytes())


def read_csv(path):
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, strict=True)
        names = reader.fieldnames or []
        if not names or len(set(names)) != len(names):
            raise ValueError(f'invalid CSV header: {path.name}')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'invalid CSV row: {path.name}:{reader.line_num}')
            yield row


def fields(protocol, task):
    spec = protocol['tasks'][task]
    return {k: protocol['fields'][k] | spec['overrides'].get(k, {}) for k in spec['fields']}


def check_limit(row, has_bands):
    if row['status'] == 'not established':
        if any(row[k] for k in ('absolute_error_pp', *RATES, 'reviewer', 'date')):
            raise ValueError('unsupported limits must be blank')
        return
    if row['status'] != 'established' or not all(row[k].strip() for k in LIMITS if k not in RATES[1:]):
        raise ValueError('incomplete reviewed margin')
    date.fromisoformat(row['date'])
    error = float(row['absolute_error_pp'])
    if not isfinite(error) or not 0 <= error <= 100:
        raise ValueError('invalid absolute margin')
    for k in RATES:
        if k != RATES[0] and not has_bands:
            if row[k]:
                raise ValueError('directional margin without cut')
        elif not 0 <= float(row[k]) <= 1:
            raise ValueError('invalid rate margin')


def cleared(task, cfg):
    """The evidence inventory is not an approval. A partial clearance cannot admit a task."""
    decisions = cfg['reference']['cleared_outputs']
    if task not in decisions:
        return False
    if task in cfg['reference']['panel_exclusions']:
        raise ValueError(f'{task}: excluded from new panels')
    entry = decisions[task]
    if (not cfg['tasks'][task]['implementation'] or not isinstance(entry, dict)
            or entry.get('approved') is not True or set(entry) != {'approved', *REVIEW}
            or not all(isinstance(entry[k], str) and entry[k].strip() for k in REVIEW)):
        raise ValueError(f'{task}: incomplete distribution approval')
    date.fromisoformat(entry['date'])
    return True


def executable_tasks(cfg):
    """Select reviewed sources, never all available engines by default."""
    plan = cfg['reference']
    engines, approved = plan['executable'], plan['executable_authorizations']
    supported = [t for t, spec in cfg['tasks'].items()
                 if spec['implementation'] in ('qrisk3', 'framingham', 'globorisk', 'score2_diabetes')]
    if (not isinstance(engines, dict) or list(engines) != supported or not isinstance(approved, dict)
            or approved.keys() - engines.keys() or not all(isinstance(s, str) and s.strip() for s in engines.values())):
        raise ValueError('invalid executable sources or authorization tasks')
    required = ('source', 'permission', 'score_generation', 'reference_pairs', 'release_terms', 'reviewer', 'date')
    for t, entry in approved.items():
        if t in plan['panel_exclusions']:
            raise ValueError(f'{t}: excluded from new panels')
        if (not isinstance(entry, dict) or set(entry) != {'approved', *required} or entry['approved'] is not True
                or not all(isinstance(entry[k], str) and entry[k].strip() for k in required)
                or entry['source'] != engines[t]):
            raise ValueError(f'{t}: incomplete executable authorization or wrong source')
        date.fromisoformat(entry['date'])
    return [t for t in engines if t in approved]


def manual_tasks(cfg):
    plan = cfg['reference']
    entries = plan['manual_authorizations']
    if not isinstance(entries, dict):
        raise ValueError('invalid manual authorizations')
    for t, entry in entries.items():
        if (t in plan['executable'] or t not in cfg['tasks'] or not cfg['tasks'][t]['implementation']
                or not isinstance(entry, dict) or not all(isinstance(entry.get(k), str) and entry[k].strip()
                    for k in ('permission', 'version', 'precision', 'authority'))
                or not 0 < float(entry['precision']) <= 100):
            raise ValueError(f'{t}: invalid manual task, permission or display increment')
    return [t for t in cfg['tasks'] if t in entries]


def _use_status(row, key):
    if tuple(row) != ('task', 'primary_key', *USES) or row['primary_key'] != key:
        raise ValueError(f"{row['task']}: incomplete distribution inventory")
    status = {}
    for use in USES:
        level, _, evidence = row[use].partition(': ')
        if level not in ('supported', 'conditional', 'hold', 'unavailable') or not evidence.strip():
            raise ValueError(f"{row['task']}: missing status or basis for {use}")
        status[use] = level
    return status


def check_decisions(cfg, limits, status):
    """Evidence can block a use. It never grants permission or makes a clinical decision."""
    if cfg['scope'] != 'independent software study' or any(r['status'] != 'not established' for r in limits.values()):
        raise ValueError('clinical decisions are outside the independent software study')
    if manual_tasks(cfg):
        raise ValueError('manual collection is outside the independent software study')
    excluded = cfg['reference']['panel_exclusions']
    if (not isinstance(excluded, dict) or excluded.keys() - cfg['tasks'].keys()
            or any(not isinstance(reason, str) or not reason.strip() for reason in excluded.values())):
        raise ValueError('invalid panel exclusions')
    decisions = cfg['reference']['cleared_outputs']
    for task in decisions:
        cleared(task, cfg)
    for tasks, uses in ((executable_tasks(cfg), REFERENCE_USES), (decisions, FIT_USES)):
        for task in tasks:
            for use in uses:
                if status[task][use] not in ('supported', 'conditional'):
                    raise ValueError(f'{task}: unresolved rights for {use}')
    if len({r['joint_terms'] for r in decisions.values()}) > 1:
        raise ValueError('inconsistent joint release terms')


def load(root=ROOT):
    base, paper = root / 'experiments/audit', root / 'paper'
    tasks = unique((r['task'], r) for r in read_csv(base / 'tasks.csv'))
    limits = unique((r['task'], r) for r in read_csv(base / 'limits.csv'))
    rights = unique((r['task'], r) for r in read_csv(base / 'distribution.csv'))
    cfg = read_json(base / 'protocol.json')
    ledger = list(read_csv(paper / 'tables/historical-ledger.csv'))
    catalogue = (paper / 'tables/clinical-v2/calculator-catalogue.md').read_text(encoding='utf-8')
    ids = list(tasks)
    status = {}
    if cfg['fit']['arms'] != ['independent', 'shared_update', 'shared_batch'] or cfg['run']['fit_seeds'] != list(range(5)):
        raise ValueError('invalid distinct arm or paired seed grid')
    secondary = cfg['secondary']
    baseline = secondary['baselines']
    if (baseline['arms'] != ['linear_ridge', 'quadratic_ridge', 'sex_curvature_ridge', 'equation_ridge', 'spline_ridge']
            or not 0 < baseline['stationarity'] < baseline['ridge'] < 1):
        raise ValueError('invalid regression arm, regularization or normal equation tolerance')
    batch = cfg['fit']['batch']
    reserved = set(cfg['smoke']['seeds'].values()) | set(cfg['run']['seeds'].values())
    for phase in ('smoke', 'run'):
        streams = secondary['samples'][phase]
        if (len(streams) != (2 if phase == 'smoke' else 4) or len(set(streams)) != len(streams)
                or any(type(s) is not int or s < 0 for s in streams) or not reserved.isdisjoint(streams)):
            raise ValueError(f'{phase}: invalid training streams')
        reserved.update(streams)
        full = cfg[phase]['n']['train']
        sizes = secondary['curves'][phase]
        if (len(sizes) < 2 or batch <= 0 or full % batch or sizes[-1] != full or sizes != sorted(set(sizes))
                or any(type(n) is not int or n <= 0 or full % n or max(n, batch) % min(n, batch)
                       or (phase == 'run' and n < batch) for n in sizes)):
            raise ValueError(f'{phase}: invalid nested training prefixes')
    decisions = cfg['reference']['cleared_outputs']
    if list(rights) != ids or not isinstance(decisions, dict) or decisions.keys() - tasks.keys():
        raise ValueError('distribution inventory or approval tasks differ')
    if len(ids) != 32 or len(ledger) != 64 or any(
            [r['task'] for r in ledger if r['panel'] == panel] != ids for panel in ('clinical-v2', 'clinical-v3')):
        raise ValueError('inventory differs from historical ledger')
    if re.findall(r'^\| ([^|]+?) \|', catalogue, re.M)[1:] != ids or list(cfg['tasks']) != ids or list(limits) != ids:
        raise ValueError('catalogue, task, limit or protocol order differs')
    if tuple(cfg['families']) != FAMILIES or cfg['status'] not in ('draft', 'frozen'):
        raise ValueError('invalid families or protocol status')
    bib = (paper / 'references.bib').read_text(encoding='utf-8')
    entries = unique(re.findall(r'@\w+\{([^,]+),(.*?)^\}', bib, re.M | re.S))
    indices = [i for i, n in enumerate(COUNTS) for _ in range(n)]
    for t, idx in zip(ids, indices, strict=True):
        row, spec = tasks[t], cfg['tasks'][t]
        if tuple(row) != COLUMNS or not all(x.strip() for x in row.values()) or tuple(limits[t]) != LIMITS:
            raise ValueError(f'{t}: incomplete inventory or limits')
        if row['family'] != FAMILIES[idx] or spec['family_index'] != idx:
            raise ValueError(f'{t}: wrong family')
        if row['horizon_years'] != '10' or spec['horizon_years'] != 10:
            raise ValueError(f'{t}: wrong horizon')
        key = row['primary_key']
        status[t] = _use_status(rights[t], key)
        if re.findall(r'\bdoi\s*=\s*\{([^}]+)\}', entries.get(key, '')) != [row['doi']] or key.endswith(('fix', 'correction')):
            raise ValueError(f'{t}: primary DOI mismatch')
        if not spec['implementation']:
            if spec['fields'] or not row['implementation'].startswith('unavailable: '):
                raise ValueError(f'{t}: missing unavailability reason')
        elif row['implementation'] != 'cvd-risk 2.1.2:' + spec['implementation']:
            raise ValueError(f'{t}: implementation mismatch')
        fs = fields(cfg, t)
        if len(fs) != len(spec['fields']) or (set(spec['fixed']) | set(spec['overrides']) | set(spec['optional'])) - fs.keys():
            raise ValueError(f'{t}: unknown or duplicate field')
        for name, f in fs.items():
            if f['kind'] == 'category':
                if not f['labels'] or len(set(f['labels'])) != len(f['labels']):
                    raise ValueError(f'{t}/{name}: invalid codebook')
            elif f['kind'] in ('integer', 'continuous'):
                if not isfinite(f['low']) or not isfinite(f['high']) or not f['low'] < f['high']:
                    raise ValueError(f'{t}/{name}: invalid range')
            elif f['kind'] != 'flag':
                raise ValueError(f'{t}/{name}: invalid field type')
        ages = set()
        for group in spec['bands']:
            rule = cfg['bands'][group]
            lo, hi = rule['ages']
            if ages.intersection(range(lo, hi+1)) or sorted(set(rule['cuts'])) != rule['cuts'] or not rule['cuts']:
                raise ValueError(f'{t}: invalid score-band strata')
            ages.update(range(lo, hi+1))
        if ages and ages != set(range(fs['age']['low'], fs['age']['high']+1)):
            raise ValueError(f'{t}: incomplete band assignment')
        check_limit(limits[t], bool(ages))
    check_decisions(cfg, limits, status)
    return tasks, limits, cfg, status


INVENTORY, MARGINS, PROTOCOL, USE_STATUS = load()
TASKS = tuple(INVENTORY)
SPECS = PROTOCOL['tasks']
FIELDS = {t: fields(PROTOCOL, t) for t in TASKS}
