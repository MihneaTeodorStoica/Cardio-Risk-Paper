# SPDX-License-Identifier: MIT
"""Bind the reviewed, aggregate-only manuscript resources after export."""

import argparse
import hashlib
import json
from pathlib import Path

NAMESPACES = ('clinical-v2', 'clinical-v3', 'public-synthetic')


def digest(path):
    with path.open('rb') as file:
        return hashlib.file_digest(file, 'sha256').hexdigest()


def bind_namespace(root: Path, name: str) -> None:
    if name not in (*NAMESPACES, 'audit-v1', 'audit-development'):
        raise ValueError(f'Unexpected namespace {name}')
    tables = root / 'paper' / 'tables'
    folder = tables / name
    if not folder.is_dir():
        return
    result = dict(fragments={}, figures={}, aggregate_files_sha256={}, source_files_sha256={})
    for path in sorted(folder.iterdir()):
        if path.name == 'table_manifest.json':
            continue
        if path.is_symlink() or not path.is_file():
            raise ValueError(f'Unexpected resource {path.name} in {name}')
        if path.suffix == '.md':
            result['fragments'][path.name] = digest(path)
        elif path.suffix in ('.pdf', '.svg', '.png'):
            result['figures'][path.relative_to(root / 'paper').as_posix()] = digest(path)
        elif path.suffix in ('.csv', '.json'):
            result['aggregate_files_sha256'][path.name] = digest(path)
        else:
            raise ValueError(f'Unexpected resource {path.name} in {name}')
    if name == 'clinical-v3':
        for source in ('historical-ledger.csv', 'cohort-ledger.csv'):
            path = tables / source
            result['source_files_sha256'][path.relative_to(root).as_posix()] = digest(path)
    elif name == 'audit-development':
        for source in ('paper/threshold_figure.py', 'paper/build_displays.py', 'paper/requirements.lock',
                       'experiments/audit/development/esc-color-cases.csv',
                       'experiments/audit/development/esc-cell-bands.csv',
                       'experiments/audit/development/esc-pressure-steps.csv'):
            result['source_files_sha256'][source] = digest(root / source)
    (folder / 'table_manifest.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')


def bind(root):
    for name in NAMESPACES:
        bind_namespace(root, name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    bind(parser.parse_args().root)
