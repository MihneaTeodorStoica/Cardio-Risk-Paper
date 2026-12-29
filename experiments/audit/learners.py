# SPDX-License-Identifier: MIT
"""One design per roster. Sharing and the update schedule are the interventions."""

from functools import lru_cache
from time import perf_counter_ns

import numpy as np

from . import bundle, gates
from .registry import FIELDS, PROTOCOL, SPECS, TASKS

ARMS = tuple(PROTOCOL['fit']['arms'])


def parameters(schedule):
    return PROTOCOL['fit'] | schedule


def _index(task):
    return 't' + str(TASKS.index(task))


@lru_cache(maxsize=32)
def layout(roster):
    if not roster or roster != tuple(t for t in TASKS if t in roster and FIELDS[t]):
        raise ValueError('invalid model roster')
    names = [('task', t) for t in roster]
    position = {name: i for i, name in enumerate(names)}
    columns = {}

    def allocate(name):
        if name not in position:
            position[name] = len(names)
            names.append(name)
        return position[name]

    for t in roster:
        terms = []
        for k, f in FIELDS[t].items():
            labels = tuple(f.get('labels', ()))
            key = (k, f.get('definition', k), f['kind'], f['unit'], labels)
            if labels:
                start = allocate((*key, labels[0]))
                for name in labels[1:]:
                    allocate((*key, name))
            else:
                start = allocate(key)
            mask = allocate((*key, 'missing')) if k in SPECS[t]['optional'] else None
            terms.append((start, len(labels), mask, f['kind'] in ('integer', 'continuous')))
        columns[t] = tuple(terms)
    return names, columns


def scalers(task, rows):
    values = np.asarray(rows, dtype='<f8')
    mu = np.zeros(len(FIELDS[task]))
    sd = np.ones_like(mu)
    for i, f in enumerate(FIELDS[task].values()):
        if f['kind'] not in ('integer', 'continuous'):
            continue
        x = values[:, i]
        if np.isnan(x).any():
            x = x[~np.isnan(x)]
        if len(x):
            mu[i] = x.mean()
            sd[i] = x.std() if x.min() != x.max() else 1.
    return mu, sd


def design(task, rows, roster, scaler):
    names, maps = layout(tuple(roster))
    mu, sd = scaler
    values = np.asarray(rows, dtype='<f8').reshape(-1, len(FIELDS[task]))
    matrix = np.zeros((len(values), len(names)), dtype='<f8')
    matrix[:, roster.index(task)] = 1.
    indices = np.arange(len(values))
    for i, (start, levels, mask, scale) in enumerate(maps[task]):
        x = values[:, i]
        if levels:
            matrix[indices, start+x.astype(np.intp)] = 1.
        elif scale:
            matrix[:, start] = (x - mu[i]) / sd[i]
        else:
            matrix[:, start] = x
        if mask is not None:
            missing = np.isnan(x)
            matrix[missing, start] = 0.
            matrix[missing, mask] = 1.
    if not np.isfinite(matrix).all():
        raise ValueError('nonfinite design')
    return matrix


def _groups(arm, roster):
    if arm not in ARMS:
        raise ValueError('unknown fit arm')
    return ({t: [t] for t in roster} if arm == 'independent' else {'shared': roster})


def _layer_shapes(protocol, roster):
    dims = [len(layout(tuple(protocol.get('layout_roster', roster)))[0]), *protocol['hidden'], 1]
    shapes = {}
    for i, (left, right) in enumerate(zip(dims, dims[1:])):
        shapes[f'w{i}'] = (left, right)
        shapes[f'b{i}'] = (right,)
    return shapes


def _state(model):
    return {f'{kind}{i}': np.ascontiguousarray(array, dtype='<f8')
            for kind, values in [('w', model.coefs_), ('b', model.intercepts_)] for i, array in enumerate(values)}


def _prefix(network):
    return 'shared_' if network == 'shared' else _index(network) + '_'


def _check_shapes(arm, arrays, protocol, roster):
    shapes = {_prefix(net) + k: v for net in _groups(arm, roster) for k, v in _layer_shapes(protocol, roster).items()}
    for t in roster:
        for suffix in ('_mean', '_sd'):
            shapes[_index(t) + suffix] = (len(FIELDS[t]),)
    if arrays.keys() != shapes.keys():
        raise ValueError(f'{arm}: missing or extra fit keys')
    for k, x in arrays.items():
        if x.dtype != np.dtype('<f8') or x.shape != shapes[k] or (k.endswith('_sd') and (x <= 0).any()):
            raise ValueError(f'{arm}: invalid float64 state {k}')


def _percent(fraction):
    raw = np.asarray(fraction, float).reshape(-1) * 100.
    if not np.isfinite(raw).all():
        raise ValueError('nonfinite raw prediction')
    return raw, np.clip(raw, 0., 100.)


class Predictor:
    def __init__(self, path, protocol, roster):
        self.arrays = bundle.read_arrays(path)
        self.roster = tuple(protocol.get('layout_roster', roster))
        self.layers = {}
        _check_shapes(path.stem, self.arrays, protocol, roster)
        for net, tasks in _groups(path.stem, roster).items():
            prefix = _prefix(net)
            layers = tuple((self.arrays[f'{prefix}w{i}'], self.arrays[f'{prefix}b{i}'])
                           for i in range(len(protocol['hidden']) + 1))
            self.layers.update(dict.fromkeys(tasks, layers))

    def scaler(self, task):
        return self.arrays[_index(task)+'_mean'], self.arrays[_index(task)+'_sd']

    def predict(self, task, rows):
        if task not in self.layers:
            raise ValueError(f'{task} not fitted')
        x = design(task, rows, self.roster, self.scaler(task))
        layers = self.layers[task]
        for i, (w, b) in enumerate(layers):
            x = x @ w
            x += b
            if i < len(layers)-1:
                np.maximum(x, 0., out=x)
        return _percent(x)

    def __call__(self, task, rows):
        return self.predict(task, rows)[1]


def load(path, *, protocol, roster):
    """No pickle, training library or exact calculator on this path."""
    return Predictor(path, protocol, roster)


def _model(protocol, seed, batch_size):
    from sklearn.neural_network import MLPRegressor
    from experiments.public_synthetic.learners import _array_digest

    class TracedRegressor(MLPRegressor):
        def _initialize(self, *args, **kwargs):
            super()._initialize(*args, **kwargs)
            # This hook runs before the first gradient in the pinned implementation.
            self.initial_sha256 = _array_digest(_state(self))

    return TracedRegressor(hidden_layer_sizes=tuple(protocol['hidden']), activation=protocol['activation'],
        solver=protocol['solver'], loss=protocol['loss'], random_state=seed, batch_size=batch_size,
        alpha=protocol['alpha'], learning_rate_init=protocol['learning_rate'], max_iter=1,
        shuffle=False, early_stopping=False, tol=0.)


def _steps(protocol, tasks, arm):
    n, b = protocol['n']['train'], protocol['batch']
    if n <= 0 or n % b:
        raise ValueError('training rows must fill whole batches')
    steps = protocol['epochs'] * (n // b)
    return (steps * (len(tasks) if arm == 'shared_batch' else 1),
            b * (len(tasks) if arm == 'shared_update' else 1), protocol['epochs'] * n)


def _blocks(seed, epoch, task, n, batch):
    order = np.random.default_rng([seed, epoch, TASKS.index(task)]).permutation(n)
    if n < batch:  # Smoke prefixes only. Each distinct example has equal weight.
        order = np.tile(order, batch // n)
    return order.reshape(-1, batch)


def _training(task, rows, labels, protocol, roster):
    """Only participants and their prefix enter scaling, design and target hashes."""
    from experiments.public_synthetic.learners import _array_digest

    full = protocol['n']['train']
    n = protocol.get('prefix', full)
    batch = protocol['batch']
    if (len(rows) != full or np.shape(labels) != (full,) or n <= 0 or batch <= 0 or full % n or
            max(n, batch) % min(n, batch)):
        raise ValueError(f'{task}: training size or prefix does not fill the scheduled batches')
    if n != full:
        rows, labels = rows[:n], labels[:n]
    values = np.asarray(labels, dtype='<f8')
    if not ((values >= 0) & (values <= 100)).all():
        raise ValueError(f'{task}: invalid training labels')
    scale = scalers(task, rows)
    x = design(task, rows, protocol.get('layout_roster', roster), scale)
    y = values / 100.
    return scale, x, y, _array_digest({'features': x, 'target_fraction': y})


def _parity(task, rows, model, exported, protocol):
    x = design(task, rows, exported.roster, exported.scaler(task))
    raw, clipped = _percent(model.predict(x))
    a, b = exported.predict(task, rows)
    difference = max(np.max(abs(a-raw)), np.max(abs(b-clipped)))
    if not np.isfinite(difference) or difference > protocol['parity_pp']:
        raise ValueError(f'{task}: NumPy/sklearn parity failed: {difference} pp')
    return raw


def fit(train, target, seed, output, *, protocol, roster, parity):
    from experiments.public_synthetic.learners import _array_digest

    full, batch = protocol['n']['train'], protocol['batch']
    n = protocol.get('prefix', full)
    if set(roster) != train.keys() or train.keys() != target.keys() or train.keys() != parity.keys():
        raise ValueError('incomplete training grid')
    states, x, y, training_hash = {}, {}, {}, {}
    for t in roster:
        if len(parity[t]) != protocol['n']['parity']:
            raise ValueError(f'{t}: invalid parity rows')
        s, x[t], y[t], training_hash[t] = _training(t, train[t], target[t], protocol, roster)
        states[_index(t)+'_mean'], states[_index(t)+'_sd'] = s
    models, elapsed, counts = {}, {}, {}
    for arm in protocol['arms']:
        for net, tasks in _groups(arm, roster).items():
            size = _steps(protocol, tasks, arm)[1]
            models[arm, net] = _model(protocol, seed, size)
            elapsed[arm, net] = 0
        counts[arm] = dict.fromkeys(roster, 0)

    def step(arm, net, data, labels):
        start = perf_counter_ns()
        models[arm, net].partial_fit(data, labels)
        elapsed[arm, net] += perf_counter_ns()-start

    xb = np.empty((len(roster)*batch, x[roster[0]].shape[1]))
    yb = np.empty(len(xb))
    passes = protocol['epochs'] * (full // max(n, batch))
    for epoch in range(passes):
        blocks = {t: _blocks(seed, epoch, t, n, batch) for t in roster}
        for i in range(len(blocks[roster[0]])):
            for j, t in enumerate(roster):
                sl = slice(j*batch, (j+1)*batch)
                np.take(x[t], blocks[t][i], axis=0, out=xb[sl])
                np.take(y[t], blocks[t][i], axis=0, out=yb[sl])
                if 'independent' in protocol['arms']:
                    step('independent', t, xb[sl], yb[sl])
                    counts['independent'][t] += batch
                counts['shared_update'][t] += batch
            step('shared_update', 'shared', xb, yb)
            if 'shared_batch' in protocol['arms']:
                order = np.random.default_rng([seed, epoch, i, 32]).permutation(len(roster))
                for j in order:
                    t = roster[j]
                    sl = slice(j*batch, (j+1)*batch)
                    step('shared_batch', 'shared', xb[sl], yb[sl])
                    counts['shared_batch'][t] += batch

    if len({m.initial_sha256 for m in models.values()}) != 1:
        raise ValueError('unpaired initial weights')
    records = []
    for arm in protocol['arms']:
        arrays = states.copy()
        for net, tasks in _groups(arm, roster).items():
            model = models[arm, net]
            steps, size, exposures = _steps(protocol, tasks, arm)
            actual = int(model._optimizer.t)
            if (actual != steps or any(counts[arm][t] != exposures for t in tasks)
                    or model.t_ != len(tasks)*exposures or model.out_activation_ != 'identity'):
                raise ValueError(f'{arm}/{net}: unpaired updates or exposure')
            weights = _state(model)
            arrays.update({_prefix(net)+k: v for k, v in weights.items()})
            records.append(dict(seed=seed, arm=arm, network=net, steps=actual, batch=size,
                per_task=exposures, examples=int(model.t_), parameters=sum(a.size for a in weights.values()),
                training_ns=elapsed[arm, net], initial_sha256=model.initial_sha256, weight_sha256=_array_digest(weights),
                design_sha256=gates.fingerprint({t: training_hash[t] for t in tasks})))
        path = output / f'{arm}.npz'
        bundle.save(path, **arrays)
        exported = load(path, protocol=protocol, roster=roster)
        checks = {_index(t): _parity(t, parity[t], models[arm, t if arm == 'independent' else 'shared'],
                                     exported, protocol) for t in roster}
        bundle.save(output / 'parity' / path.name, **checks)
    return records


def verify_fits(directory, seed, records, train, parity, *, protocol, roster):
    """Check state and observed counters against the design, without refitting."""
    from experiments.public_synthetic.learners import _array_digest

    grids, initials, design_hash = [], set(), {}
    expected = {}
    for t in roster:
        expected[t], _, _, design_hash[t] = _training(t, train[t].rows, train[t].labels, protocol, roster)
    scores = {}
    for arm in protocol['arms']:
        path = directory / (arm + '.npz')
        model = scores[arm] = load(path, protocol=protocol, roster=roster)
        targets = bundle.read_arrays(directory / 'parity' / path.name)
        if targets.keys() != {_index(t) for t in roster}:
            raise ValueError('incomplete parity coverage')
        for t in roster:
            if not all(np.array_equal(a, b) for a, b in zip(expected[t], model.scaler(t), strict=True)):
                raise ValueError('scaler differs from observed training values')
            observed = targets[_index(t)]
            raw, _ = model.predict(t, parity[t].rows)
            if (observed.shape != raw.shape or observed.dtype != raw.dtype
                    or not np.allclose(raw, observed, atol=protocol['parity_pp'], rtol=0)):
                raise ValueError(f'{arm}/{t}: export parity differs')
        for net, tasks in _groups(arm, roster).items():
            prefix = _prefix(net)
            weights = {k: model.arrays[prefix+k] for k in _layer_shapes(protocol, roster)}
            steps, size, exposures = _steps(protocol, tasks, arm)
            if len(grids) >= len(records):
                raise ValueError('missing fit record')
            r = records[len(grids)]
            if int(r['training_ns']) <= 0 or len(r['initial_sha256']) != 64:
                raise ValueError('invalid fit measurement')
            initials.add(r['initial_sha256'])
            grids.append(dict(seed=seed, arm=arm, network=net, steps=steps, batch=size, per_task=exposures,
                examples=exposures*len(tasks), parameters=sum(a.size for a in weights.values()),
                training_ns=r['training_ns'], initial_sha256=r['initial_sha256'], weight_sha256=_array_digest(weights),
                design_sha256=gates.fingerprint({t: design_hash[t] for t in tasks})))
    if len(initials) != 1 or records != [{k: str(v) for k, v in r.items()} for r in grids]:
        raise ValueError('fit counts, initial states, weights or exposures differ')
    return scores
