# SPDX-License-Identifier: MIT
"""Draw an underlying profile once, split it, then project its related variants."""

from collections import defaultdict
from dataclasses import dataclass
import hashlib
import struct

import numpy as np

from .adapters import DISEASE, exact, normalize, request
from .registry import FIELDS, PROTOCOL, SPECS, TASKS

EXTRA_TRAIN = tuple(f'train-{i+2}' for i in range(len(PROTOCOL['secondary']['samples']['run'])))
PARTITIONS = ('reference', 'train', 'broad', 'near', 'parity', 'manual', *EXTRA_TRAIN)


def training_streams(phase, settings):
    streams = PROTOCOL['secondary']['samples'][phase]
    return {'train': settings['seeds']['train'], **dict(zip(EXTRA_TRAIN[:len(streams)], streams, strict=True))}


def stratum(task):
    s = SPECS[task]
    return s['family_index'], s['stratum']


def groups(roster):
    result = defaultdict(list)
    for t in TASKS:
        if t in roster:
            result[stratum(t)].append(t)
    return result


def relatives(task):
    return [t for t in TASKS if stratum(t) == stratum(task)]


BASE = {t: tuple(k for k in FIELDS[t] if all(k in FIELDS[r] for r in relatives(t))) for t in TASKS}


def profile_key(task, row):
    """Independent of partition, threshold, task head and optional add-ons."""
    data = dict(zip(FIELDS[task], row, strict=True))
    return fingerprint([data[k] for k in BASE[task]])


def fingerprint(row):
    values = [-1e300 if x is None else float(x) for x in row]
    return hashlib.sha256(struct.pack(f'<{len(values)}d', *values)).digest()[:16]


class Seen:
    def __init__(self):
        self.shared = defaultdict(set)
        self.projected = defaultdict(set)

    def reserve(self, task, row):
        self.shared[stratum(task)].add(profile_key(task, row))
        self.projected[task].add(fingerprint(row))

    def claim(self, projections):
        task = next(iter(projections))
        keys = {profile_key(t, row) for t, row in projections.items()}
        if len(keys) != 1 or any(stratum(t) != stratum(task) for t in projections):
            raise ValueError('inconsistent underlying family profile')
        key = keys.pop()
        shared = self.shared[stratum(task)]
        if key in shared:
            return False
        projected = {t: fingerprint(r) for t, r in projections.items()}
        if any(v in self.projected[t] for t, v in projected.items()):
            return False
        shared.add(key)
        for t, v in projected.items():
            self.projected[t].add(v)
        return True


def _draw(rng, cohort, n):
    fs = {}
    for t in relatives(cohort[0]):
        fs.update(FIELDS[t])
    columns = {}
    spec = SPECS[cohort[0]]
    mask = None
    for k, f in fs.items():
        if k in spec['fixed']:
            v = np.full(n, spec['fixed'][k], dtype=int)
        elif k in DISEASE:
            if mask is None:
                mask = rng.integers(1, 16, n)
            v = (mask >> DISEASE.index(k)) & 1
        elif f['kind'] == 'category':
            v = rng.integers(len(f['labels']), size=n)
        elif f['kind'] == 'flag':
            v = rng.integers(2, size=n)
            if k == 'erectile_dysfunction':
                v[columns['sex'] == 0] = 0
        elif f['kind'] == 'integer':
            high = columns['age'] if k == 'age_at_diabetes_diagnosis' else f['high']
            v = rng.integers(f['low'], high+1, size=n)
        elif f.get('distribution') == 'log-uniform':
            v = np.exp(rng.uniform(np.log(f['low']), np.log(f['high']), n))
        else:
            high = np.minimum(f['high'], columns['age'] - 30) if k == 'years_since_diagnosis' else f['high']
            v = rng.uniform(f['low'], high, n)
        if spec['implementation'] == 'prevent' and k in ('hba1c', 'uacr', 'sdi'):
            v = v.astype(object)
            v[rng.random(n) < PROTOCOL['sampling']['missing_probability']] = None
        if spec['implementation'] == 'reynolds' and k == 'hba1c':
            v = v.astype(object)
            v[columns['diabetes'] == 0] = None
        columns[k] = v
    return {k: v.tolist() for k, v in columns.items()}


def bands(task):
    return [(g, PROTOCOL['bands'][g]) for g in SPECS[task]['bands']]


def assignments(task, age, scores):
    cut = np.zeros(len(scores))
    for _, rule in bands(task):
        lo, hi = rule['ages']
        use = (age >= lo) & (age <= hi)
        cuts = np.asarray(rule['cuts'], float)
        cut[use] = cuts[np.argmin(abs(scores[use, None] - cuts), axis=1)]
    return cut


def selected(task, age, scores, cut):
    keep = np.zeros(len(scores), dtype=bool)
    settings = PROTOCOL['sampling']
    close = abs(scores-cut) <= settings['near_width_pp']
    for _, rule in bands(task):
        lo, hi = rule['ages']
        for c in rule['cuts']:
            use = close & (cut == c) & (age >= lo) & (age <= hi)
            for side in (scores < c, scores >= c):
                keep[np.flatnonzero(use & side)[:settings['per_side']]] = True
    return keep


@dataclass
class Panel:
    task: str
    partition: str
    ids: np.ndarray
    rows: list
    labels: np.ndarray
    cut: np.ndarray
    selected: np.ndarray
    draws: np.ndarray

    def arrays(self):
        x = np.asarray(self.rows, dtype='<f8').reshape(-1, len(FIELDS[self.task]))
        missing = np.isnan(x)
        x[missing] = 0
        shared = b''.join(profile_key(self.task, r) for r in self.rows)
        return dict(x=x, missing=missing, row_id=self.ids, cluster_id=self.ids,
                    fingerprint=np.frombuffer(shared, dtype='<u8').reshape(-1, 2),
                    label=self.labels, cut=self.cut, selected=self.selected, draws=self.draws)

    def coverage(self):
        return dict(task=self.task, partition=self.partition, candidates=len(self.draws),
                    invalid=int((self.draws == 1).sum()), duplicate=int((self.draws == 2).sum()),
                    unused=int((self.draws == 3).sum()), accepted=len(self.rows), selected=int(self.selected.sum()))


def row_ids(task, part, draws):
    # Fixed registry stratum; ID never depends on which variants qualify.
    return (TASKS.index(relatives(task)[0])+1)*10**9 + PARTITIONS.index(part)*10**7 + np.flatnonzero(draws == 0)


def make_panel(t, part, draws, rows):
    scores = exact(t, rows)
    age = np.fromiter((r[0] for r in rows), dtype=float, count=len(rows))
    cut = assignments(t, age, scores)
    use = selected(t, age, scores, cut) if part == 'near' else np.ones(len(rows), dtype=bool)
    return Panel(t, part, row_ids(t, part, draws), rows, scores, cut, use, draws)


def balance_manual(task, columns, n):
    """Alternate sexes within each even region cycle and swap on the next visit."""
    cycle = 0
    for name in ('region', 'country'):
        if name in columns:
            labels = FIELDS[task][name]['labels']
            order = sorted(range(len(labels)), key=labels.__getitem__)
            cycle = len(order)
            columns[name] = [order[i % cycle] for i in range(n)]
    if 'sex' not in SPECS[task]['fixed']:
        if cycle and cycle % 2 == 0:
            columns['sex'] = [(i + i // cycle) % 2 for i in range(n)]
        else:
            columns['sex'] = [i % 2 for i in range(n)]


def draw_partition(roster, part, settings, seen, *, small=False):
    n = settings['n'][part]
    seed = settings['seeds'][part]
    streams = {}
    design = PROTOCOL['sampling']
    for (family, _), cohort in groups(roster).items():
        if part == 'near':
            cohort = [t for t in cohort if bands(t)]
            if not cohort:
                continue
        if family not in streams:
            streams[family] = np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, family])))
        rng = streams[family]
        one_draw = small or part in ('near', 'manual')
        cap = n if one_draw else design['attempt_factor'] * n
        accepted = {t: [] for t in cohort}
        made, draws = 0, bytearray()
        while made < n and len(draws) < cap:
            size = n if one_draw else min(design['batch'], cap - len(draws))
            cols = _draw(rng, cohort, size)
            if part == 'manual':
                balance_manual(cohort[0], cols, size)
            for i in range(size):
                if made == n:
                    draws.extend([3] * (size-i))
                    break
                projected = {t: normalize(t, {k: cols[k][i] for k in FIELDS[t]}) for t in cohort}
                if None in projected.values():
                    draws.append(1)
                elif not seen.claim(projected):
                    draws.append(2)
                else:
                    for t, row in projected.items():
                        accepted[t].append(row)
                    draws.append(0)
                    made += 1
        if made < n and part != 'near':
            raise ValueError(f'{cohort[0]}/{part}: only {made} of {n} valid unique profiles')
        log = np.frombuffer(draws, dtype=np.uint8)
        for task in cohort:
            yield make_panel(task, part, log, accepted.pop(task))
