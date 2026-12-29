# SPDX-License-Identifier: MIT
"""Ordered, validated request to ordered result. No transport or model loading."""

from importlib.metadata import distribution
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter_ns

import numpy as np

from . import adapters, bundle, learners, panels
from .registry import HERE, PROTOCOL, ROOT, SPECS, read_csv

ROUTES = ('exact', 'shared_update', 'independent')
PRIMARY = PROTOCOL['primary_band']


def workloads(settings, roster):
    return [(kind, n) for kind, n in settings['benchmark']['workloads'] if kind != 'named' or PRIMARY in roster]


def requests(broad, roster, kind, n):
    tasks = [PRIMARY] if kind == 'named' else roster
    return [adapters.request(tasks[i % len(tasks)], broad[tasks[i % len(tasks)]][i // len(tasks)]) for i in range(n)]


def _samples(index, root, roster, settings):
    broad = {t: panels.rows(t, bundle.read_arrays(root / panels.path(t, 'broad'))) for t in roster}
    directory = root / 'fits' / str(settings['fit_seeds'][0])
    scorers = [adapters.exact] + [learners.load(directory / (arm + '.npz'), protocol=PROTOCOL['fit'], roster=roster)
                                  for arm in ROUTES[1:]]
    bench = settings['benchmark']
    samples = []
    for kind, n in workloads(settings, roster):
        records = requests(broad, roster, kind, n)
        for scorer in scorers:
            results = adapters.route(records, scorer)
            if len(results) != n or any(r['task'] != q['task'] or r['status'] != 'ok' or
                    r['endpoint'] != SPECS[q['task']]['endpoint'] or r['horizon_years'] != 10 or
                    not 0 <= r['risk_percent'] <= 100 for q, r in zip(records, results, strict=True)):
                raise ValueError('timing route contract failed')
        for i in range(-bench['warmups'], bench['rounds']):
            for j in range(len(ROUTES)):
                k = (index+i+j) % len(ROUTES)
                scorer = scorers[k]
                start = perf_counter_ns()
                adapters.route(records, scorer)
                elapsed = perf_counter_ns()-start
                if i >= 0:
                    samples.append(dict(process=index, workload=kind, batch=n, round=i,
                                        route=ROUTES[k], order=j, elapsed_ns=elapsed))
    return samples


def measure(root, roster, settings):
    def observations():
        for i in range(settings['benchmark']['processes']):
            payload = json.dumps([i, str(root), roster, settings])
            data = subprocess.check_output([sys.executable, '-m', __spec__.name], text=True, input=payload)
            yield from json.loads(data)
    bundle.write_csv(root / 'timing.csv', observations())
    bundle.write_csv(root / 'installation.csv', installed())


def summarize(root, roster, settings, *, infer):
    cfg = settings['benchmark']
    processes, rounds = cfg['processes'], cfg['rounds']
    jobs = workloads(settings, roster)
    times = np.empty((processes, len(jobs), len(ROUTES), rounds), dtype=np.float64)
    obs = iter(read_csv(root / 'timing.csv'))
    for p in range(processes):
        for w, (kind, n) in enumerate(jobs):
            for r in range(rounds):
                for order in range(len(ROUTES)):
                    k = (p+r+order) % len(ROUTES)
                    row = next(obs, None)
                    if row is None:
                        raise ValueError('missing timing observation')
                    value = int(row.pop('elapsed_ns'))
                    if value <= 0 or row != dict(process=str(p), workload=kind, batch=str(n), round=str(r),
                                                  route=ROUTES[k], order=str(order)):
                        raise ValueError('invalid timing measurement or rotation')
                    times[p, w, k, r] = value / 1e6
    if next(obs, None) is not None:
        raise ValueError('excess timing observations')
    rng = np.random.default_rng(settings['seeds']['timing'])
    draws = rng.integers(processes, size=(settings['draws'], processes))
    centers = np.median(times, axis=-1)
    for w, (kind, n) in enumerate(jobs):
        for k, route in enumerate(ROUTES):
            p50, p95 = np.quantile(times[:, w, k, :], [.5, .95])
            row = dict(workload=kind, batch=n, route=route, processes=processes,
                       rounds=rounds, warmups=cfg['warmups'], p50_ms=p50, p95_ms=p95)
            for other in ('exact', 'independent'):
                differences = centers[:, w, k] - centers[:, w, ROUTES.index(other)]
                low, high = np.quantile(np.median(differences[draws], axis=1), [.025, .975])
                prefix = 'minus_' + other
                row[prefix+'_ms'] = np.median(differences) if other != route else ''
                row[prefix+'_low_ms'] = low if infer and other != route else ''
                row[prefix+'_high_ms'] = high if infer and other != route else ''
            yield row


def installed():
    seen = set()
    for package in ('numpy', 'cvd-risk'):
        dist = distribution(package)
        for key in sorted(dist.files):
            path = Path(dist.locate_file(key))
            if (not path.is_file() or path.is_symlink() or '__pycache__' in key.parts or
                    path.suffix in ('.pyc', '.pyo') or path.resolve() in seen):
                continue
            seen.add(path.resolve())
            yield dict(package=package, file=str(key), bytes=path.stat().st_size)


def _code(learned):
    legacy = HERE.parent / 'public_synthetic'
    common = [HERE / k for k in ('registry.py', 'protocol.json', 'tasks.csv', 'limits.csv', 'distribution.csv', 'adapters.py')]
    common += [legacy / 'adapters.py', legacy / 'protocol.json', ROOT / 'paper/references.bib',
               ROOT / 'paper/tables/historical-ledger.csv', ROOT / 'paper/tables/clinical-v2/calculator-catalogue.md']
    if learned:
        common += [HERE / 'learners.py', HERE / 'bundle.py', HERE / 'gates.py', legacy / 'run.py']
    return sum(f.stat().st_size for f in common)


def sizes(root, seeds):
    files = set()
    deps = {'numpy': 0, 'cvd-risk': 0}
    for row in read_csv(root / 'installation.csv'):
        key = row['file']
        if not key or Path(key).is_absolute() or key in files or int(row['bytes']) < 0:
            raise ValueError('invalid installed file record')
        files.add(key)
        deps[row['package']] += int(row['bytes'])
    if not all(deps.values()):
        raise ValueError('incomplete installed distributions')
    for route in ('exact', *learners.ARMS):
        trained = route != 'exact'
        packages = deps['numpy'] if trained else sum(deps.values())
        code = _code(trained)
        for seed in seeds if trained else ['']:
            model = (root / 'fits' / str(seed) / (route+'.npz')).stat().st_size if trained else 0
            yield dict(route=route, seed=seed, installed_dependency_bytes=packages, route_bytes=code,
                       model_bytes=model, total_bytes=packages+code+model,
                       inactive_inputs_retained=int(route == 'independent'))


if __name__ == '__main__':
    index, directory, tasks, config = json.load(sys.stdin)
    print(json.dumps(_samples(index, Path(directory), tasks, config), allow_nan=False))
