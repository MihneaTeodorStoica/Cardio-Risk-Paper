# SPDX-License-Identifier: MIT
"""Strict data-only shards, receipts, publication gates and atomic output."""

from contextlib import contextmanager
import csv
import hashlib
import os
from pathlib import Path, PurePosixPath
import tempfile
import zipfile

import numpy as np

from experiments.public_synthetic.run import _output_ready, _sha_rows, digest
from . import gates
from .registry import HERE, FIELDS, PROTOCOL, decode, read_json, unique

CAP = 50 * 1024**2


def checked(path):
    path = Path(path).absolute()
    if '..' in path.parts or any(p.is_symlink() for p in (path, *path.parents)):
        raise ValueError(f'unsafe path component: {path}')
    return path


def member(root, key):
    p = PurePosixPath(key)
    if not key or p.is_absolute() or key != str(p) or '..' in p.parts or '\\' in key or not p.name:
        raise ValueError(f'unsafe member: {key}')
    return checked(root / p)


@contextmanager
def stage(output, source=None):
    dest = checked(output)
    if source is not None:
        src = checked(source)
        if src == dest or src in dest.parents or dest in src.parents:
            raise ValueError('input/output overlap')
    _output_ready(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        out = Path(tmp) / 'complete'
        out.mkdir()
        yield out
        if not any(out.iterdir()):
            raise ValueError('empty staged output')
        _output_ready(checked(dest))
        os.replace(out, dest)


def write_json(path, data):
    path.write_bytes(gates.encoded(data))


def write_csv(path, rows, columns=None):
    it = iter(rows)
    first = next(it, None)
    if columns is None and not first:
        raise ValueError(f'missing columns: {path.name}')
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns or tuple(first), lineterminator='\n')
        writer.writeheader()
        if first:
            writer.writerow(first)
        writer.writerows(it)


def members(root):
    paths = {}
    for p in checked(root).rglob('*'):
        if p.is_symlink() or not (p.is_file() or p.is_dir()):
            raise ValueError(f'non-regular bundle member: {p.name}')
        if p.is_file():
            paths[p.relative_to(root).as_posix()] = p
    return paths


def hashes(root, exclude=()):
    return {k: digest(v) for k, v in sorted(members(root).items()) if k not in exclude}


def numeric(a):
    a = np.asarray(a)
    if a.dtype.kind not in 'iufb' or not np.isfinite(a).all():
        raise ValueError('nonfinite or nonnumeric array')
    return np.ascontiguousarray(a, dtype=a.dtype.newbyteorder('<'))


def save(path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    values = {k: numeric(v) for k, v in arrays.items()}
    if not values or sum(a.nbytes for a in values.values()) >= CAP:
        raise ValueError(f'empty or oversized shard: {path.name}')
    np.savez_compressed(path, **values)
    if path.stat().st_size >= CAP:
        raise ValueError(f'oversized file: {path.name}')


def read_arrays(path):
    if path.stat().st_size >= CAP:
        raise ValueError('oversized shard')
    with zipfile.ZipFile(path) as archive:
        if sum(z.file_size for z in archive.infolist()) > CAP + 65536:
            raise ValueError('oversized array payload')
        for name in archive.namelist():
            if '/' in name or not name.endswith('.npy'):
                raise ValueError('unsafe array name')
    with np.load(path, allow_pickle=False) as arrays:
        result = unique((name, arrays[name]) for name in arrays.files)
    for a in result.values():
        if a.dtype.str.startswith('>') or not a.flags.c_contiguous or a.dtype.kind not in 'iufb' or not np.isfinite(a).all():
            raise ValueError(f'invalid numeric state: {path.name}')
    return result


def array_receipt(path):
    return {k: dict(shape=list(a.shape), dtype=a.dtype.str, sha256=hashlib.sha256(memoryview(a).cast('B') if a.size else b'').hexdigest())
            for k, a in read_arrays(path).items()}


def features(roster):
    return {t: list(FIELDS[t]) for t in roster}


def receipt(root, phase, roster, environment, replay_of=None):
    from .learners import layout

    keys = hashes(root, ('manifest.json',))
    return dict(phase=phase, replay_of=replay_of, environment=environment, roster=roster,
                roster_sha256=gates.fingerprint(roster), features=features(roster), schedule=PROTOCOL[phase],
                design_columns=decode(gates.encoded(layout(tuple(roster))[0])) if len(roster) >= 2 else [],
                development_sha256=digest(HERE / 'development/manifest.json') if phase == 'smoke' else None,
                protocol_sha256=digest(HERE / 'protocol.json'), sources_sha256=digest(HERE / 'sources.json'),
                code_sha256=gates.fingerprint(gates.files()), files=keys,
                arrays={k: array_receipt(root / k) for k in keys if k.endswith('.npz')})


def row_digest(ids, rows):
    return _sha_rows([int(i), *row] for i, row in zip(ids, rows, strict=True))


def integrity(root):
    root = checked(root)
    manifest = read_json(member(root, 'manifest.json'))
    phase = manifest['phase']
    if phase not in ('smoke', 'run'):
        raise ValueError('not a study or smoke bundle')
    for rel in manifest['files']:
        member(root, rel)
    if manifest['files'] != hashes(root, ('manifest.json',)):
        raise ValueError('missing, unexpected or modified bundle file')
    if phase == 'smoke':
        roster = PROTOCOL['smoke']['roster']
    else:
        refs = root / 'references'
        protocol = gates.check_protocol(embedded=(refs / 'protocol-lock.json').read_bytes())
        lock = gates.check_reference(protocol, read_json(refs / 'eligible.json'),
                                     embedded=(refs / 'reference-lock.json').read_bytes())
        roster = lock['roster']
    if manifest != receipt(root, phase, roster, manifest['environment'], manifest['replay_of']):
        raise ValueError('bundle metadata or array receipt differs')
    return manifest


def verify(root):
    """File receipts alone never suffice. Recompute the scientific record."""
    from .study import reconstruct
    manifest = integrity(root)
    with tempfile.TemporaryDirectory() as tmp:
        reconstruct(root, Path(tmp), manifest)
    return manifest


def replay(root, out):
    from .study import reconstruct
    manifest = integrity(root)
    reconstruct(root, out, manifest)
    write_json(out / 'manifest.json', receipt(out, manifest['phase'], manifest['roster'],
                                              manifest['environment'], digest(root / 'manifest.json')))
    integrity(out)
