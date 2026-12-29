# SPDX-License-Identifier: MIT
"""Small standard-library reader for the development checkers, including zip execution."""

import csv
import hashlib
from importlib.resources import files
import io
import json
import math


def _unique(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f'duplicate key: {key}')
        obj[key] = value
    return obj


def _number(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError('numbers must be finite')
    return value


def decode(raw, *, parse_float=_number):
    obj = json.loads(raw, object_pairs_hook=_unique, parse_constant=_number, parse_float=parse_float)
    if not isinstance(obj, dict):
        raise ValueError('expected one JSON object')
    return obj


def manifest():
    return decode((files(__package__) / 'development' / 'manifest.json').read_bytes())


def checked_bytes(name):
    folder = files(__package__) / 'development'
    receipt = manifest()
    raw = (folder / name).read_bytes()
    if receipt['phase'] != 'develop' or hashlib.sha256(raw).hexdigest() != receipt['files'].get(name):
        raise ValueError(f'{name}: development receipt mismatch')
    return raw


def load(name):
    return decode(checked_bytes(name))


def verify_table(name, rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    if stream.getvalue().encode() != checked_bytes(name+'.csv'):
        raise ValueError(f'{name}: recomputed table differs from development')
