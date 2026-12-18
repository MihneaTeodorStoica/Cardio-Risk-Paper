# SPDX-License-Identifier: MIT
"""Controlled-domain synthetic route timing and deployment footprint."""

import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from .adapters import CONFIG, TASKS, exact, generate, request, route
from .learners import load

HERE = Path(__file__).resolve().parent
CONFIG_TIMING = CONFIG['timing']
ROUTES = CONFIG_TIMING['route_order']


def workloads(phase):
    pairs = CONFIG_TIMING['workloads']
    return [tuple(pair) for pair in pairs if phase == 'run' or pair[1] <= 32]


def requests(test, kind, batch):
    if kind == 'named':
        task = TASKS[0]
        return [request(task, row) for row in test[task][:batch]]
    return [request(TASKS[i % len(TASKS)], test[TASKS[i % len(TASKS)]][i // len(TASKS)])
            for i in range(batch)]


def _samples(phase, index, scratch):
    sampling = CONFIG['sampling']
    counts = sampling['full' if phase == 'run' else 'smoke']
    test = {}
    for task in TASKS:
        excluded = generate(task, sampling['train_seed'], counts['train'])
        test[task] = generate(task, sampling['test_seed'], counts['test'], exclude=excluded)
    scorers = [exact, load(scratch / 'shared.npz'), load(scratch / 'independent.npz')]
    settings = CONFIG_TIMING['full' if phase == 'run' else 'smoke']
    out = []
    for kind, batch in workloads(phase):
        records = requests(test, kind, batch)
        assert len(records) == batch
        samples = [[] for _ in ROUTES]
        # Check the result contract separately, then prewarm and measure identical calls.
        for scorer in scorers:
            got = route(records, scorer)
            if len(got) != batch or any(
                row['task'] != req['task'] or row['status'] != 'ok' or
                row['endpoint'] != CONFIG['features'][row['task']]['endpoint'] or
                row['horizon_years'] != 10 or not 0 <= row['risk_percent'] <= 100
                for row, req in zip(got, records, strict=True)
            ):
                raise ValueError('Timing request failed the route contract')
        for i in range(-settings['warmups'], settings['rounds']):
            for j in range(len(ROUTES)):
                k = (index + i + j) % len(ROUTES)
                if i < 0:
                    route(records, scorers[k])
                else:
                    start = time.perf_counter_ns()
                    route(records, scorers[k])
                    stop = time.perf_counter_ns()
                    samples[k].append((stop - start) / 1e6)
        out.append(samples)
    return out


def benchmark(phase, scratch):
    settings = CONFIG_TIMING['full' if phase == 'run' else 'smoke']
    samples = np.asarray([
        json.loads(subprocess.check_output([
            sys.executable, '-m', __spec__.name, phase, str(i), str(scratch)
        ])) for i in range(settings['processes'])
    ])  # process x workload x route x round
    rng = np.random.default_rng(CONFIG_TIMING['bootstrap_seed'])
    selections = rng.integers(settings['processes'], size=(CONFIG_TIMING['bootstrap_draws'], settings['processes']))
    medians = np.median(samples, axis=-1)
    rows = []
    for w, (kind, batch) in enumerate(workloads(phase)):
        for r, role in enumerate(ROUTES):
            p50, p95 = np.quantile(samples[:, w, r].reshape(-1), [0.50, 0.95])
            diff = medians[:, w, r] - medians[:, w, 0]
            lo, hi = np.quantile(np.median(diff[selections], axis=1), [.025, .975])
            rows.append(dict(workload=kind, batch=batch, route=role, processes=settings['processes'],
                             rounds=settings['rounds'], warmups=settings['warmups'], p50_ms=float(p50), p95_ms=float(p95),
                             paired_median_minus_exact_ms=float(np.median(diff)),
                             ci95_low_ms=float(lo) if r and phase == 'run' else '',
                             ci95_high_ms=float(hi) if r and phase == 'run' else ''))
    return rows


def _selected_lock(names, target):
    text = (HERE / 'requirements.lock').read_text(encoding='utf-8')
    lines = text.splitlines(keepends=True)
    selected = []
    for i, line in enumerate(lines):
        if line.partition('==')[0] not in names:
            continue
        j = i
        while lines[j].rstrip().endswith('\\'):
            j += 1
        selected.extend(lines[i:j + 1])
    if sum('==' in line for line in selected) != len(names):
        raise ValueError('Deployment dependencies are not all locked')
    target.write_text(''.join(selected), encoding='utf-8')


def _footprint(scratch, label, packages):
    env = scratch / label
    lock = scratch / f'{label}.lock'
    _selected_lock(packages, lock)
    subprocess.run(['uv', 'venv', '--quiet', '--python', sys.executable, str(env)], check=True)
    python = env / 'bin' / 'python'
    subprocess.run(['uv', 'pip', 'sync', '--quiet', '--require-hashes', '--only-binary', ':all:',
                    '--python', str(python), str(lock)], check=True)
    site = Path(subprocess.check_output([str(python), '-c', 'import sysconfig; print(sysconfig.get_path("purelib"))'],
                                       text=True).strip())
    # uv contributes a bootstrap finder, not a deployment dependency.
    return sum(file.stat().st_size for file in site.rglob('*')
               if file.is_file() and not file.is_symlink() and '__pycache__' not in file.parts
               and not file.name.endswith(('.pyc', '.pyo')) and not file.name.startswith('_virtualenv'))


def sizes(scratch):
    dependency_sizes = {'exact': _footprint(scratch, 'deploy-exact', ('cvd-risk', 'numpy')),
                        'shared': _footprint(scratch, 'deploy-learned', ('numpy',))}
    dependency_sizes['independent'] = dependency_sizes['shared']
    common = sum((HERE / name).stat().st_size for name in ('adapters.py', 'protocol.json'))
    learned = (HERE / 'learners.py').stat().st_size
    rows = []
    for role in ROUTES:
        code = common + (learned if role != 'exact' else 0)
        dep = dependency_sizes[role]
        model = (scratch / f'{role}.npz').stat().st_size if role != 'exact' else 0
        rows.append(dict(route=role, code_bytes=code, dependency_bytes=dep, model_bytes=model, total_bytes=code + dep + model))
    return rows


if __name__ == '__main__':
    phase, index, scratch = sys.argv[1:]
    print(json.dumps(_samples(phase, int(index), Path(scratch))))
