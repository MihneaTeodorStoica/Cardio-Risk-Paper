# SPDX-License-Identifier: MIT
"""Collect only authorized sources; recheck every saved pair offline without sampling."""

import hashlib
import shutil

import numpy as np

from . import adapters, bundle, controls, engines, gates, panels, readiness, sampling, sources
from .comparisons import ARCHIVED, BULK, compare, cuts_for, record
from .registry import (HERE, PROTOCOL, SPECS, TASKS, decode, executable_tasks, manual_tasks,
                       read_csv, unique)


def plan():
    cfg = PROTOCOL['reference']
    return (('reference', executable_tasks(PROTOCOL), cfg['n']), ('manual', manual_tasks(PROTOCOL), cfg['manual_n']))


def pins():
    hashes = {k: v['sha256'] for k, v in sources.PINS['fixtures'].items()}
    for t in executable_tasks(PROTOCOL):
        hashes['executable/'+t] = engines.source_hash(t)
    return hashes


def _profile(task, row):
    return dict(profile=gates.fingerprint(row), **adapters.labelled(task, row))


def _manual(panel, out):
    task = panel.task
    form = out / 'manual'
    form.mkdir(exist_ok=True)
    entries = [dict(id=str(i), **_profile(task, row)) for i, row in zip(panel.ids, panel.rows, strict=True)]
    bundle.write_csv(form / (task + '.csv'), entries)
    paths = [HERE / 'manual' / task / f'operator-{j}.csv' for j in (1, 2)]
    if not all(p.is_file() for p in paths):
        for _ in entries:
            yield None, 'manual pending'
        return
    transcriptions = [unique((p['id'], p) for p in read_csv(bundle.checked(path))) for path in paths]
    if any(set(data) != {p['id'] for p in entries} for data in transcriptions):
        raise ValueError('incomplete manual transcriptions')
    operators = [{r['operator'].strip() for r in data.values()} for data in transcriptions]
    if any(len(x) != 1 or '' in x for x in operators) or not operators[0].isdisjoint(operators[1]):
        raise ValueError('require two distinct manual operators')
    for item in entries:
        a, b = [data[item['id']] for data in transcriptions]
        if a['profile'] != item['profile'] or b['profile'] != item['profile'] or a['percent'] != b['percent']:
            yield None, 'indeterminate'
        else:
            yield None if a['percent'] == 'rejected' else float(a['percent']), ''


def observation(panel, index, expected, missing=''):
    t, row = panel.task, panel.rows[index]
    if panel.partition == 'reference':
        if missing or (expected is None and t not in engines.GLOBO):
            raise ValueError('missing executable observation')
        src = engines.NAMES[t]
        authority = 'workbook' if t in engines.FHS or t == engines.DIABETES else 'developer code'
        precision = 'full'
        values, units = engines.entered(t, row)
    else:
        cfg = PROTOCOL['reference']['manual_authorizations'][t]
        src, authority, precision = 'manual '+cfg['authority'], 'display', cfg['precision']
        values, units = adapters.labelled(t, row), controls.units(t)
        if missing and (expected is not None or missing not in ('manual pending', 'indeterminate')):
            raise ValueError('invalid transcription outcome')
    return record(t, src, panel.ids[index], authority, precision, True, values, units, float(panel.labels[index]),
                  expected, wrapper='accepted', origin='prospective', unavailable=missing,
                  reason={'manual pending': 'two transcriptions required', 'indeterminate': 'transcriptions disagree'}.get(missing, ''))


def collect(root, binary, seen, out, audit, *, framingham=None, score2_diabetes=None):
    # The caller has verified the public lock. Source checks precede the first draw.
    session = engines.Engines(
        root, executable_tasks(PROTOCOL), binary=binary, framingham=framingham,
        score2_diabetes=score2_diabetes,
    )
    if session.tasks.intersection(engines.GLOBO):
        for name in ('LICENSE', 'LICENSE.md'):
            shutil.copyfile(root / 'authors' / name, out / ('Globorisk-'+name))
    for part, roster, n in plan():
        settings = {'seeds': {part: PROTOCOL['reference']['seed']}, 'n': {part: n}}
        for panel in sampling.draw_partition(roster, part, settings, seen):
            bundle.save(out / panels.path(panel.task, part), **panel.arrays())
            if part == 'manual':
                results = _manual(panel, out)
            else:
                results = ((v, '') for v in session.scores(panel.task, panel.rows))
            def records():
                for i, (value, missing) in zip(range(n), results, strict=True):
                    row = observation(panel, i, value, missing)
                    audit.add(row)
                    yield row

            folder = out / 'observations'
            folder.mkdir(exist_ok=True)
            bundle.write_csv(folder / (panel.task+'.csv'), records())


def reservations(seen):
    for t in TASKS:
        if SPECS[t]['implementation']:
            yield t, b''.join(sorted(seen.shared[sampling.stratum(t)]))


def _check_exclusions(saved, seen, known):
    if set(saved) != set(known):
        raise ValueError('incomplete reserved profiles')
    for t, values in saved.items():
        if values.ndim != 2 or values.shape[1] != 16 or values.dtype != np.uint8:
            raise ValueError('invalid reserved fingerprints')
        keys = {x.tobytes() for x in values}
        fresh = seen.shared[sampling.stratum(t)]
        if (len(keys) != len(values) or not fresh <= keys
                or hashlib.sha256(b''.join(sorted(keys-fresh))).hexdigest() != known[t]):
            raise ValueError(f'{t}: reused or unreserved reference profile')


def _csv(row):
    return {k: '' if v is None else str(v) for k, v in row.items()}


def _verify_panel(root, p, audit):
    if p.partition == 'manual':
        forms = read_csv(root / 'manual' / (p.task+'.csv'))
        for i, form in zip(range(len(p.ids)), forms, strict=True):
            if form != _csv(dict(id=p.ids[i], **_profile(p.task, p.rows[i]))):
                raise ValueError('manual form differs from its profile')
    rows = read_csv(root / 'observations' / (p.task+'.csv'))
    for i, row in zip(range(len(p.ids)), rows, strict=True):
        y = float(row['expected_pp']) if row['expected_pp'] else None
        missing = row['outcome'] if row['reference'] == 'not observed' else ''
        if row != _csv(observation(p, i, y, missing)):
            raise ValueError(f'{p.task}: inconsistent reference case, source or score')
        audit.add(row)


def verify(root, audit):
    """Known observations are immutable; new answers must match their saved panel."""
    manifest = readiness.development()
    if manifest['files']['comparisons.csv'] != PROTOCOL['archived_answers']['ledger_sha256']:
        raise ValueError('shared comparison ledger differs')
    for name in sources.NOTICES:
        if bundle.digest(root / name) != manifest['files'][name]:
            raise ValueError(f"{name.removesuffix('.md')} score disclaimer differs")
    known = ('versions.csv', 'reconciliation.csv', 'smart2.csv', 'comparisons.csv')
    for name in known:
        if bundle.digest(root / name) != manifest['files'][name]:
            raise ValueError(f'known reference evidence differs: {name}')
    expected = {*known, *sources.NOTICES, 'eligible.json', 'coverage.csv', 'reserved.npz'}
    for name, key in zip(('LGPL.txt', 'MIT.txt'), sources.C_FILES[2:], strict=True):
        if bundle.digest(root / name) != sources.PINS['fixtures'][key]['sha256']:
            raise ValueError(f'reference license differs: {name}')
        expected.add(name)
    for part, roster, _ in plan():
        for t in roster:
            expected.update((panels.path(t, part), 'observations/'+t+'.csv'))
    expected.update('manual/'+t+'.csv' for t in manual_tasks(PROTOCOL))
    if set(executable_tasks(PROTOCOL)).intersection(engines.GLOBO):
        for name in ('LICENSE', 'LICENSE.md'):
            if bundle.digest(root / ('Globorisk-'+name)) != sources.PINS['globorisk']['files'][name]['sha256']:
                raise ValueError('Globorisk license differs')
            expected.add('Globorisk-'+name)
    # A study embeds both public locks; the standalone reference directory has neither.
    actual = set(bundle.members(root))
    if actual != expected and actual != expected | {'protocol-lock.json', 'reference-lock.json'}:
        raise ValueError('unexpected or missing reference files')
    for row in read_csv(root / 'comparisons.csv'):
        # Only locally available answers can be re-compared here. All known rows are hash-bound above.
        if row['source'] not in BULK and row['source'] not in ARCHIVED and row['reference'] != 'not observed':
            p = decode(row['inputs'])
            actual, expected = [float(row[k]) if row[k] else None for k in ('actual_pp', 'expected_pp')]
            status, _ = compare(actual, expected, row['precision'], cuts_for(row['task'], p['age']))
            if status != row['outcome']:
                raise ValueError('reference outcome differs')
        audit.add(row)
    seen = sampling.Seen()
    for part, roster, n in plan():
        for p in panels.verify_partition(root, roster, part, {'n': {part: n}}, seen):
            _verify_panel(root, p, audit)
    _check_exclusions(bundle.read_arrays(root / 'reserved.npz'), seen, manifest['known_profiles_sha256'])


