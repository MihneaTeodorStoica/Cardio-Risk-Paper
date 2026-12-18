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


def bind(root):
    tables = root / 'paper' / 'tables'
    for name in NAMESPACES:
        folder = tables / name
        if not folder.is_dir():
            continue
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
        (folder / 'table_manifest.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    bind(parser.parse_args().root)
