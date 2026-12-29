# SPDX-License-Identifier: MIT
"""Read explicit synthetic profiles. Verification does not draw replacement inputs."""

import numpy as np

from . import adapters, bundle, sampling
from .registry import FIELDS, PROTOCOL

PARTS = ('train', 'broad', 'near', 'parity')


def path(task, part):
    if part in ('reference', 'manual'):
        return f'panels/{task}.npz'
    return f'inputs/{task}/{part}.npz'


def rows(task, arrays):
    x, mask = arrays['x'], arrays['missing']
    fs = FIELDS[task]
    if (x.ndim != 2 or x.shape[1] != len(fs) or mask.shape != x.shape or mask.dtype != bool
            or x.dtype != np.dtype('<f8') or (x[mask] != 0.).any()):
        raise ValueError(f'{task}: invalid input shape, mask or precision')
    integers = [f['kind'] != 'continuous' for f in fs.values()]
    if (x[:, integers] % 1).any():
        raise ValueError(f'{task}: non-integral category or integer')
    columns = [col.astype(np.int64).tolist() if is_int else col.tolist()
               for col, is_int in zip(x.T, integers, strict=True)]
    for i, j in zip(*np.nonzero(mask), strict=True):
        columns[j][i] = None
    result = []
    for values in zip(*columns, strict=True):
        row = adapters.normalize(task, dict(zip(fs, values, strict=True)))
        if row is None:
            raise ValueError(f'{task}: invalid normalized record')
        result.append(row)
    return result


def check_draws(part, log, n, small):
    if log.dtype != np.uint8 or log.ndim != 1 or (log > 3).any():
        raise ValueError('invalid draw log')
    one = small or part in ('near', 'manual')
    cfg = PROTOCOL['sampling']
    count = int((log == 0).sum())
    if count > n or (part != 'near' and count != n):
        raise ValueError('unplanned shortfall or excess')
    if one:
        if len(log) != n or (log == 3).any():
            raise ValueError('invalid single draw')
    else:
        cap = cfg['attempt_factor'] * n
        if len(log) > cap or (len(log) != cap and len(log) % cfg['batch']):
            raise ValueError('invalid draw batch boundary')
        end = np.flatnonzero(log == 0)[-1]+1
        if (log[:end] == 3).any() or (log[end:] != 3).any() or len(log) != min(cap, ((end-1)//cfg['batch']+1)*cfg['batch']):
            raise ValueError('invalid unused draw suffix')


def restore(task, part, arrays, n, small):
    data = rows(task, arrays)
    if part == 'manual':
        planned = {name: None for name in ('region', 'country') if name in FIELDS[task]}
        sampling.balance_manual(task, planned, n)
        for key, expected in planned.items():
            pos = list(FIELDS[task]).index(key)
            if [r[pos] for r in data] != expected:
                raise ValueError(f'{task}: manual balance or rotation differs')
    log = arrays['draws']
    check_draws(part, log, n, small)
    if len(data) != int((log == 0).sum()):
        raise ValueError('accepted rows differ from draws')
    pan = sampling.make_panel(task, part, log, data)
    derived = pan.arrays()
    if arrays.keys() != derived.keys() or any(arrays[k].dtype != v.dtype or not np.array_equal(arrays[k], v)
                                             for k, v in derived.items()):
        raise ValueError(f'{task}/{part}: IDs, fingerprints, labels or selection differ')
    return pan


def inventory(roster, part):
    return [t for t in roster if part != 'near' or sampling.bands(t)]


def verify_partition(root, roster, part, settings, seen, *, small=False):
    for cohort in sampling.groups(inventory(roster, part)).values():
        first = None
        projected = set()
        for task in cohort:
            arrays = bundle.read_arrays(root / path(task, part))
            panel = restore(task, part, arrays, settings['n'][part], small)
            if first is None:
                first = arrays['draws'], arrays['fingerprint']
                keys = [x.tobytes() for x in first[1]]
                used = seen.shared[sampling.stratum(task)]
                if len(set(keys)) != len(keys) or not used.isdisjoint(keys):
                    raise ValueError('family profile reused across partitions')
                used.update(keys)
            elif not np.array_equal(panel.draws, first[0]) or not np.array_equal(arrays['fingerprint'], first[1]):
                raise ValueError('related variants are not paired by underlying draw')
            projected.clear()
            for row in panel.rows:
                key = sampling.fingerprint(row)
                if key in projected or key in seen.projected[task]:
                    raise ValueError('duplicate task projection')
                projected.add(key)
            seen.projected[task].update(projected)
            yield panel


def selected(panel):
    if panel.partition != 'near':
        return panel
    use = panel.selected
    return sampling.Panel(panel.task, 'near', panel.ids[use], [panel.rows[i] for i in np.flatnonzero(use)],
                          panel.labels[use], panel.cut[use], np.ones(int(use.sum()), bool), panel.draws)


def summary(panel):
    return panel.coverage() | {'row_sha256': bundle.row_digest(panel.ids, panel.rows)}
