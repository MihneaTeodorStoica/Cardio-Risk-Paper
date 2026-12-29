# SPDX-License-Identifier: MIT
"""Task-specific ridge regressions. Only fitting imports scikit-learn."""

from functools import lru_cache
import shutil
from time import perf_counter_ns

import numpy as np

from . import bundle, learners, structural
from .registry import FIELDS, PROTOCOL, SPECS, read_csv

PLAN = PROTOCOL['secondary']['baselines']
DEGREES = {'linear_ridge': 1, 'quadratic_ridge': 2, 'sex_curvature_ridge': 3}


def arms(task):
    return [arm for arm in PLAN['arms'] if arm != 'sex_curvature_ridge' or 'sex' not in SPECS[task]['fixed']]


@lru_cache(maxsize=32)
def _curvature_columns(task):
    names = learners.layout((task,))[0][1:]
    age = next(i for i, col in enumerate(names) if col[0] == 'age')
    sex = {col[-1]: i for i, col in enumerate(names) if col[0] == 'sex'}
    return len(names)+products(task).index((age, age)), sex['male'], sex['female']


@lru_cache(maxsize=32)
def products(task):
    """Upper triangle in task-local design order, excluding redundant indicators."""
    names = learners.layout((task,))[0][1:]
    return tuple((i, j) for i, a in enumerate(names) for j in range(i, len(names))
                 if a[0] != names[j][0] or (i == j and a[2] in ('integer', 'continuous') and a[-1] != 'missing'))


def matrix(task, rows, scaler, degree):
    # The task indicator is constant; the unpenalized intercept replaces it.
    x = learners.design(task, rows, (task,), scaler)[:, 1:]
    if degree == 1:
        return x
    pairs = products(task)
    width = x.shape[1]
    expanded = np.empty((len(x), width + len(pairs) + (degree == 3)), dtype='<f8', order='F')
    expanded[:, :width] = x
    for k, (i, j) in enumerate(pairs, width):
        np.multiply(x[:, i], x[:, j], out=expanded[:, k])
    if degree == 3:
        # The only cubic term frees the age curvature without favoring a reference sex.
        square, male, female = _curvature_columns(task)
        np.subtract(x[:, male], x[:, female], out=expanded[:, -1])
        expanded[:, -1] *= expanded[:, square]
    return expanded


def _design(task, rows, arm, scale):
    if arm in DEGREES:
        return matrix(task, rows, scale, DEGREES[arm])
    x = structural.features(task, rows, arm)
    structural.standardize(x, scale)
    return x


class Regression:
    def __init__(self, path, task, terms):
        self.task, self.arm = task, path.stem
        state = bundle.read_arrays(path)
        size = len(FIELDS[task]) if self.arm in DEGREES else terms
        shapes = dict(mean=(size,), sd=(size,), coef=(terms,), intercept=(1,))
        if (state.keys() != shapes.keys() or (state['sd'] <= 0).any() or any(
                v.shape != shapes[k] or v.dtype != np.dtype('<f8') for k, v in state.items())):
            raise ValueError(f'{task}: invalid regression state')
        self.scaler = state['mean'], state['sd']
        self.coef, self.intercept = state['coef'], state['intercept'][0]

    def predict(self, task, rows):
        if task != self.task:
            raise ValueError(f'{task} not fitted')
        x = _design(task, rows, self.arm, self.scaler)
        return learners._percent(structural.inverse(task, self.arm, x @ self.coef + self.intercept))


def _fit(task, path, check, x, y, scale, parity):
    from sklearn.linear_model import Ridge

    model = Ridge(alpha=len(y)*PLAN['ridge'], fit_intercept=True, solver='cholesky')
    start = perf_counter_ns()
    model.fit(x, y)
    elapsed = perf_counter_ns() - start
    bundle.save(path, mean=scale[0], sd=scale[1], coef=model.coef_, intercept=[model.intercept_])
    fraction = structural.inverse(task, path.stem, model.predict(parity))
    bundle.save(check, raw=learners._percent(fraction)[0])
    return elapsed


def _verify(model, x, y, scale, check, rows):
    if any(not np.array_equal(a, b) for a, b in zip(model.scaler, scale, strict=True)):
        raise ValueError('baseline scaler differs from its training prefix')
    residual = x @ model.coef + model.intercept - y
    gradient = x.T @ residual / len(y) + PLAN['ridge']*model.coef
    if not (abs(residual.mean()) <= PLAN['stationarity'] and np.max(abs(gradient)) <= PLAN['stationarity']):
        raise ValueError('baseline normal equations differ from the training records')
    observed = bundle.read_arrays(check)
    raw, _ = model.predict(model.task, rows)
    if (observed.keys() != {'raw'} or observed['raw'].shape != raw.shape or observed['raw'].dtype != raw.dtype
            or not np.allclose(raw, observed['raw'], atol=PROTOCOL['fit']['parity_pp'], rtol=0)):
        raise ValueError('regression export parity differs')


def directory(n):
    return f'secondary/ridge-{n}'


def prepare(out, original, train, parity, sizes):
    """Fit once per prefix, or check existing coefficients and replay their measurements."""
    from experiments.public_synthetic.learners import _array_digest

    name = 'baseline-training.csv'
    records, loaded = [], {}
    measured = list(read_csv(original / name)) if original is not None else None
    for task, panel in train.items():
        for n in sizes:
            rows = panel.rows if n == len(panel.rows) else panel.rows[:n]
            polynomial_scale = learners.scalers(task, rows)
            fraction = panel.labels[:n] / 100.
            checks = parity[task].rows
            fitted = loaded[task, n] = {}
            for arm in arms(task):
                y, response, clipped = structural.response(task, arm, fraction)
                if arm in DEGREES:
                    scale = polynomial_scale
                    x = matrix(task, rows, scale, DEGREES[arm])
                else:
                    x = structural.features(task, rows, arm)
                    scale = structural.standardize(x)
                folder = out / directory(n) / 'fits' / task
                path = folder / (arm+'.npz')
                check = folder / 'parity' / path.name
                if original is None:
                    elapsed = _fit(task, path, check, x, y, scale, _design(task, checks, arm, scale))
                else:
                    if len(records) >= len(measured):
                        raise ValueError('incomplete baseline training grid')
                    elapsed = int(measured[len(records)]['training_ns'])
                    for p in (path, check):
                        p.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copyfile(original / p.relative_to(out), p)
                if elapsed <= 0:
                    raise ValueError('invalid baseline training duration')
                model = fitted[arm] = Regression(path, task, x.shape[1])
                _verify(model, x, y, scale, check, checks)
                records.append(dict(task=task, distinct_train=n, arm=arm, degree=DEGREES.get(arm, ''),
                    response=response, link_clipped=clipped, ridge=PLAN['ridge'],
                    parameters=len(model.coef)+1, model_bytes=path.stat().st_size, training_ns=elapsed,
                    design_sha256=_array_digest(dict(features=x, target=y)), weight_sha256=bundle.digest(path)))
                del x
    if measured is not None and len(records) != len(measured):
        raise ValueError('extra baseline training records')
    bundle.write_csv(out / name, records)
    return loaded
