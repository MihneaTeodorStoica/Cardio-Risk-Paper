# SPDX-License-Identifier: MIT
"""A clean local checkout is not proof of public protocol or roster publication."""

from datetime import date, datetime, timedelta
import hashlib
import json
from pathlib import Path
import re
import subprocess

from experiments.public_synthetic.run import digest
from .registry import HERE, ROOT, TASKS, MARGINS, PROTOCOL, RATES, decode, read_json

REPOSITORY = 'https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper.git'
TAG = 'audit-protocol-v1'
PROTOCOL_LOCK = 'experiments/audit/protocol-lock.json'
REFERENCE_LOCK = 'experiments/audit/reference-lock.json'


def encoded(data):
    return (json.dumps(data, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(',', ':')) + '\n').encode()


def fingerprint(data):
    return hashlib.sha256(encoded(data)).hexdigest()


def design_identity(name, actual):
    """Check amended bytes and return the identity used in a historical design only."""
    change = PROTOCOL['distribution_amendment']['replacements'].get(name)
    if change is None:
        return actual
    if actual != change['current']:
        raise ValueError(f'amended baseline differs: {name}')
    return change['previous']


def check_baseline(out, pins, label, *, shared=False):
    """Keep earlier design receipts immutable. Only offline consumers may use the projection."""
    for name, expected in pins.items():
        path = out / name.removeprefix('development/') if name.startswith('development/') else HERE / name
        actual = digest(path)
        if (shared and name == 'development/comparisons.csv'
                and actual == PROTOCOL['archived_answers']['ledger_sha256']):
            actual = PROTOCOL['secondary']['age_controls']['comparisons_sha256']
        if design_identity(name, actual) != expected:
            raise ValueError(f'{label} baseline differs: {name}')


def files(root=ROOT, *, include_manifest=True):
    """Scientific code, inputs and the development receipt, never the locks or study results."""
    paths = ['experiments/audit/' + x for x in ('protocol.json', 'tasks.csv', 'limits.csv', 'distribution.csv', 'sources.json')]
    if include_manifest:
        paths.append('experiments/audit/development/manifest.json')
    paths += ['experiments/public_synthetic/' + x for x in ('protocol.json', 'requirements.lock')]
    paths += ['paper/' + x for x in ('references.bib', 'requirements.lock', 'audit_figure.py', 'threshold_figure.py', 'bind_tables.py',
              'build_displays.py', 'tables/historical-ledger.csv', 'tables/clinical-v2/calculator-catalogue.md',
              'tables/public-synthetic/thresholds.csv')]
    paths += ['LICENSE', 'docs/third-party.md', 'docs/rights.tsv']
    for pattern in ('experiments/audit/*.py', 'experiments/public_synthetic/*.py', 'experiments/audit/fixtures/**/*'):
        paths.extend(p.relative_to(root).as_posix() for p in root.glob(pattern) if p.is_file())
    for rel in paths:
        path = root / rel
        if path.resolve() != path or not path.is_file():
            raise ValueError(f'not a regular study file: {rel}')
    return {rel: digest(root / rel) for rel in sorted(paths)}


def check_development(manifest):
    if manifest['phase'] != 'develop' or manifest['inputs_sha256'] != fingerprint(files(include_manifest=False)):
        raise ValueError('stale development inputs; regenerate the development evidence')


def multiplicity(roster, limits=MARGINS, protocol=PROTOCOL):
    supported = sum(bool(limits[t][k]) for t in roster if limits[t]['status'] == 'established' for k in RATES)
    return supported * len(protocol['run']['fit_seeds']) * len(protocol['fit']['arms']) if len(roster) >= 2 else 0


def resolution(roster, limits=MARGINS, protocol=PROTOCOL):
    m = multiplicity(roster, limits, protocol)
    if not m:
        return []
    n = protocol['run']['n']['broad']
    from .design import capacity
    alpha = protocol['clinical']['alpha'] / m
    return [dict(task=t, limit=k, **capacity(n, float(limits[t][k]), alpha))
            for t in roster if limits[t]['status'] == 'established' for k in RATES if limits[t][k]]


def _git(*args):
    return subprocess.check_output(['git', '--no-replace-objects', '-C', str(ROOT), *args], timeout=45)


def advertised(refs):
    patterns = [name for ref in refs for name in (ref, ref + '^{}')]
    output = _git('ls-remote', '--exit-code', REPOSITORY, *patterns).decode()
    hashes = dict(line.split('\t')[::-1] for line in output.splitlines())
    commits = {hashes.get(ref + '^{}', hashes[ref]) for ref in refs if ref in hashes}
    if not commits or not all(re.fullmatch('[a-f0-9]{40}', ref) for ref in commits):
        raise ValueError('published commit unavailable')
    return commits


def _published(commit, rel, data):
    if _git('show', f'{commit}:{rel}') != data:
        raise ValueError(f'published bytes differ: {rel}')


def check_protocol(root=ROOT, *, embedded=None):
    cfg = read_json(root / 'experiments/audit/protocol.json')
    if cfg['status'] != 'frozen' or not cfg['freeze_utc']:
        raise ValueError('draft protocol: prospective collection and fitting are closed')
    frozen = datetime.fromisoformat(cfg['freeze_utc'])
    if frozen.utcoffset() != timedelta(0) or frozen > datetime.now(frozen.tzinfo):
        raise ValueError('invalid UTC freeze date')
    data = (root / PROTOCOL_LOCK).read_bytes()
    lock = decode(data)
    if lock != {'tag': TAG, 'freeze_utc': cfg['freeze_utc'], 'sha256': files(root)}:
        raise ValueError('stale or incomplete protocol lock')
    plan = cfg['reference']
    for entries in (cfg['amendments'], plan['executable_authorizations'].values(), plan['cleared_outputs'].values()):
        if any(date.fromisoformat(r['date']) > frozen.date() for r in entries):
            raise ValueError('protocol freeze predates an amendment or author decision')
    if embedded is not None:
        if embedded != data:
            raise ValueError('embedded protocol lock differs')
    else:
        ref = 'refs/tags/' + TAG
        commit = _git('rev-parse', '--verify', ref + '^{commit}').decode().strip()
        if advertised([ref]) != {commit}:
            raise ValueError('local protocol tag is not the published commit')
        _published(commit, PROTOCOL_LOCK, data)
        for path in lock['sha256']:
            _published(commit, path, (root / path).read_bytes())
    return hashlib.sha256(data).hexdigest()


def roster_record(protocol_hash, eligible):
    roster = eligible['roster']
    if roster != [t for t in TASKS if t in roster] or set(eligible['exclusions']) != set(TASKS) - set(roster):
        raise ValueError('invalid eligible task order or exclusions')
    if not all(eligible['exclusions'].values()) or eligible['roster_sha256'] != fingerprint(roster):
        raise ValueError('missing exclusion reason or stale roster')
    return dict(protocol_lock_sha256=protocol_hash, eligible_sha256=fingerprint(eligible), roster=roster,
                exclusions=eligible['exclusions'], evidence=eligible['evidence'], sources=eligible['sources'],
                multiplicity=multiplicity(roster), resolution=resolution(roster))


def check_reference(protocol_hash, eligible, *, embedded=None, root=ROOT):
    data = (root / REFERENCE_LOCK).read_bytes()
    lock = decode(data)
    if not lock.get('reviewer') or not lock['reviewer'].strip() or not lock.get('reviewed_utc'):
        raise ValueError('reference review missing')
    stamp = datetime.fromisoformat(lock['reviewed_utc'])
    if stamp.utcoffset() != timedelta(0) or not datetime.fromisoformat(PROTOCOL['freeze_utc']) <= stamp <= datetime.now(stamp.tzinfo):
        raise ValueError('invalid review time')
    record = roster_record(protocol_hash, eligible)
    if lock != dict(record, reviewer=lock['reviewer'], reviewed_utc=lock['reviewed_utc']):
        raise ValueError('reference evidence or roster differs from review')
    if embedded is not None:
        if embedded != data:
            raise ValueError('embedded reference lock differs')
    else:
        for commit in sorted(advertised(['refs/heads/audit-v1', 'refs/tags/audit-v1.0'])):
            try:
                _published(commit, REFERENCE_LOCK, data)
                _published(commit, PROTOCOL_LOCK, (root / PROTOCOL_LOCK).read_bytes())
            except (subprocess.CalledProcessError, ValueError):
                continue
            break
        else:
            raise ValueError('reviewed lock not found at a published audit commit')
    return record
