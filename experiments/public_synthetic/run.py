# SPDX-License-Identifier: MIT
"""Run the frozen independent synthetic experiment; publish only aggregates."""

import argparse
import csv
import hashlib
from importlib.metadata import distribution
import json
import os
from pathlib import Path
import platform
import shutil
from subprocess import SubprocessError
import sys
import tempfile
import time
import traceback

HERE = Path(__file__).resolve().parent
THREAD_VARS = ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'BLIS_NUM_THREADS')


def digest(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def _reference(config):
    reference = distribution('cvd-risk')
    required = config['reference']
    if reference.version != required['version']:
        raise ValueError('Unpinned reference version')
    if digest(HERE / 'requirements.lock') != config['requirements_lock_sha256']:
        raise ValueError('Research wheel lock digest mismatch')
    for module, expected in required['modules_sha256'].items():
        if digest(Path(reference.locate_file(module))) != expected:
            raise ValueError(f'Unpinned reference file: {module}')
    for name in ('cvd_risk/qrisk3/LICENSE', 'cvd_risk/qrisk2/LICENSE'):
        if not Path(reference.locate_file(name)).is_file():
            raise ValueError('Reference component license is missing')


def _sha_rows(rows):
    h = hashlib.sha256()
    for row in rows:
        h.update(json.dumps(row, separators=(',', ':'), allow_nan=False).encode())
        h.update(b'\n')
    return h.hexdigest()


def _environment(cpu):
    info = Path('/proc/cpuinfo').read_text(encoding='utf-8')
    model = next((line.split(':', 1)[1].strip() for line in info.splitlines() if line.startswith('model name')), 'unavailable')
    packages = {}
    for line in (HERE / 'requirements.lock').read_text().splitlines():
        if line.startswith((' ', '#')) or '==' not in line:
            continue
        name, _, pinned = line.partition('==')
        installed = distribution(name).version
        if installed != pinned.split()[0]:
            raise ValueError(f'Unpinned package version: {name}')
        packages[name] = installed
    return {'system': platform.system(), 'kernel': platform.release(), 'machine': platform.machine(),
            'cpu_model': model, 'logical_cpu_pinned': cpu, 'python': platform.python_version(),
            'threads': {name: os.environ[name] for name in THREAD_VARS},
            'packages': packages,
            'route_imports': {'exact': ['numpy', 'cvd_risk'], 'shared': ['numpy'], 'independent': ['numpy']},
            'qrisk3_notice': 'https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/src/cvd_risk/qrisk3/qrisk3.py#L3-L15',
            'timing_start': 'deserialized ordered request records', 'timing_end': 'ordered result records',
            'sizes_exclude': ['Python interpreter', 'bootstrap', 'bytecode', 'caches', 'fit and benchmark tooling']}


def _csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def _output_ready(path):
    if path.is_symlink() or (path.exists() and (not path.is_dir() or any(path.iterdir()))):
        raise ValueError('Output directory must be absent or empty and not a symlink')


def run(phase, output, scratch, cpu):
    import numpy as np
    from .adapters import CONFIG, TASKS, exact, generate
    from .benchmark import benchmark, sizes
    from .learners import fit, load
    from .report import crossing, metrics, primary

    _reference(CONFIG)
    environment = _environment(cpu)
    sampling = CONFIG['sampling']
    counts = sampling['full' if phase == 'run' else 'smoke']
    training, test, ytrain, ytest, identities, coverage = {}, {}, {}, {}, {}, []

    def record(task, partition, requested, rows, train=(), test=()):
        unique = set(rows)
        n = len(rows)
        train_overlap, test_overlap = len(unique.intersection(train)), len(unique.intersection(test))
        if n != requested or len(unique) != n or train_overlap or test_overlap:
            raise ValueError(f'Incomplete or overlapping partition: {task}/{partition}')
        identities[f'{task}/{partition}'] = _sha_rows(rows)
        coverage.append(dict(task=task, partition=partition, requested=requested, accepted=n,
                             overlap_with_train=train_overlap, overlap_with_test=test_overlap))

    for task in TASKS:
        a = generate(task, sampling['train_seed'], counts['train'])
        b = generate(task, sampling['test_seed'], counts['test'], exclude=a)
        record(task, 'train', counts['train'], a)
        record(task, 'test', counts['test'], b, train=a)
        training[task], test[task] = a, b
        ytrain[task], ytest[task] = exact(task, a), exact(task, b)

    prevent = TASKS[0]
    near = generate(prevent, sampling['near_seed'], counts['near_candidates'], exclude=training[prevent] + test[prevent])
    record(prevent, 'near_candidates', counts['near_candidates'], near, train=training[prevent], test=test[prevent])
    near_risk = exact(prevent, near)
    cuts = sampling['near']['cuts_percent']
    distances = np.abs(near_risk[:, None] - np.asarray(cuts))
    nearest = np.argmin(distances, axis=1)
    selected = [np.flatnonzero((nearest == i) & (distances[:, i] <= sampling['near']['distance_pp']))[
                :sampling['near']['first_per_cut_cap']] for i in range(len(cuts))]

    fidelity, thresholds, fits = [], [], []
    seeds = CONFIG['fits']['full_seeds' if phase == 'run' else 'smoke_seeds']
    for seed in seeds:
        weights = scratch / f'fit-{seed}'
        weights.mkdir()
        start = time.perf_counter()
        identity = fit(training, ytrain, seed, weights)
        fits.append({'seed': seed, 'fit_seconds': time.perf_counter() - start, 'identity': identity})
        paired = {}
        for arm in ('shared', 'independent'):
            predict = load(weights / f'{arm}.npz')
            error = {}
            for task in TASKS:
                observed = ytest[task]
                predicted = predict(task, test[task])
                fidelity.append(metrics(task, arm, seed, observed, predicted))
                error[task] = np.abs(predicted - observed)
                if task == prevent:
                    thresholds.append(crossing(arm, seed, 'broad', '', observed, predicted))
                    for cut, index in zip(cuts, selected, strict=True):
                        selected_rows = [near[i] for i in index]
                        est = predict(task, selected_rows) if selected_rows else np.empty(0)
                        thresholds.append(crossing(arm, seed, 'near', cut, near_risk[index], est))
            paired[arm] = error
        if seed == CONFIG['fits']['representative_seed']:
            comparison = primary({task: paired['shared'][task] - paired['independent'][task] for task in TASKS})

    representative = scratch / f"fit-{CONFIG['fits']['representative_seed']}"
    timing = benchmark(phase, representative)
    footprint = sizes(representative)
    assembled = scratch / 'aggregates'
    assembled.mkdir()
    for name, rows in (('fidelity', fidelity), ('thresholds', thresholds), ('timing', timing),
                       ('sizes', footprint), ('coverage', coverage)):
        _csv(assembled / f'{name}.csv', rows)
    files = {path.name: digest(path) for path in sorted(assembled.iterdir())}
    manifest = dict(phase=phase, protocol_sha256=digest(HERE / 'protocol.json'),
                    requirements_lock_sha256=digest(HERE / 'requirements.lock'),
                    code_sha256={file.name: digest(file) for file in sorted(HERE.glob('*.py'))},
                    input_sha256=identities, environment=environment, fits=fits, primary=comparison,
                    files=files)
    (assembled / 'run_manifest.json').write_text(json.dumps(manifest, indent=2, allow_nan=False) + '\n')
    if sorted(path.name for path in assembled.iterdir()) != sorted(CONFIG['outputs']):
        raise ValueError('Unexpected aggregate output set')
    _output_ready(output)
    shutil.copytree(assembled, output, dirs_exist_ok=output.is_dir())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('smoke', 'run'))
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    for name in THREAD_VARS:
        os.environ[name] = '1'
    try:
        if sys.version_info[:2] != (3, 13) or platform.system() != 'Linux' or platform.machine() != 'x86_64':
            raise ValueError('The verified environment requires CPython 3.13 on Linux x86-64')
        _output_ready(args.output)
        cpu = min(os.sched_getaffinity(0))
        os.sched_setaffinity(0, {cpu})
        with tempfile.TemporaryDirectory(prefix='cardio-synthetic-') as scratch:
            run(args.phase, args.output, Path(scratch), cpu)
    except (OSError, ValueError, RuntimeError, ImportError, SubprocessError) as error:
        with tempfile.NamedTemporaryFile(prefix='cardio-synthetic-failed-', suffix='.log', mode='w', delete=False) as report:
            traceback.print_exc(file=report)
        parser.exit(1, f'{error}\nDiagnostics: {report.name}\n')


if __name__ == '__main__':
    main()
