# SPDX-License-Identifier: MIT
"""Frozen synthetic MLP fits and NumPy-only inference from scratch artifacts."""

import hashlib
import json
from operator import itemgetter
from pathlib import Path

import numpy as np

from .adapters import CATEGORIES, CONFIG, CONTINUOUS, FIELDS, TASKS, generate


_FIT = CONFIG["fits"]
_HIDDEN = tuple(_FIT["parameters"]["hidden_layer_sizes"])
_LAYER_COUNT = len(_HIDDEN) + 1
_FLOAT = np.dtype("<f8")
_FIXTURE_ROWS = 32
_TASK_INDEX = {task: i for i, task in enumerate(TASKS)}


def _layout(task):
    columns = []
    width = 0
    for i, field in enumerate(FIELDS[task]):
        levels = len(CATEGORIES[task].get(field, ()))
        columns.append((itemgetter(i), width, levels))
        width += levels or 1
    return width, columns


_LAYOUTS = {task: _layout(task) for task in TASKS}
_WIDTHS = {task: layout[0] for task, layout in _LAYOUTS.items()}
_BLOCKS = {}
_start = len(TASKS)
for _task in TASKS:
    _BLOCKS[_task] = slice(_start, _start + _WIDTHS[_task])
    _start += _WIDTHS[_task]
_SHARED_WIDTH = _start


def _encode(task, rows, encoded=None):
    width, columns = _LAYOUTS[task]
    n = len(rows)
    if encoded is None:
        encoded = np.zeros((n, width), dtype=_FLOAT)
    indices = np.arange(n)
    for field, start, levels in columns:
        values = map(field, rows)
        if levels:
            # The parser normalizes categories to indices in vocabulary order.
            offsets = np.fromiter(values, dtype=np.intp, count=n)
            offsets += start
            encoded[indices, offsets] = 1.0
        else:
            encoded[:, start] = np.fromiter(values, dtype=_FLOAT, count=n)
    return encoded


def _scale(task, encoded, mean, divisor):
    continuous = encoded[:, :len(CONTINUOUS[task])]
    continuous -= mean
    continuous /= divisor


def _standardizer(task, encoded):
    continuous = encoded[:, :len(CONTINUOUS[task])]
    mean = continuous.mean(axis=0)
    divisor = continuous.std(axis=0, mean=mean[None, :])
    # Repeated floats can have a rounded mean and a nonzero computed SD.
    constant = np.ptp(continuous, axis=0) == 0.0
    mean[constant] = continuous[0, constant]
    divisor[constant] = 1.0
    return mean, divisor


def _active_block(task, shared):
    shared[:, _TASK_INDEX[task]] = 1.0
    return shared[:, _BLOCKS[task]]


def _design(task, rows, scaler, shared):
    if shared:
        design = np.zeros((len(rows), _SHARED_WIDTH), dtype=_FLOAT)
        encoded = _encode(task, rows, _active_block(task, design))
    else:
        design = encoded = _encode(task, rows)
    _scale(task, encoded, *scaler)
    return design


def _scaler_keys(task):
    index = _TASK_INDEX[task]
    return f"task{index}_mean", f"task{index}_divisor"


def _layer_keys(prefix):
    return tuple((f"{prefix}_w{i}", f"{prefix}_b{i}") for i in range(_LAYER_COUNT))


def _array_shapes(shared):
    shapes = {
        key: (len(CONTINUOUS[task]),)
        for task in TASKS
        for key in _scaler_keys(task)
    }
    networks = {"shared": _SHARED_WIDTH} if shared else {
        f"task{_TASK_INDEX[task]}": _WIDTHS[task] for task in TASKS
    }
    for prefix, input_width in networks.items():
        widths = (input_width, *_HIDDEN, 1)
        for (weight, bias), fan_in, fan_out in zip(_layer_keys(prefix), widths[:-1], widths[1:]):
            shapes[weight] = (fan_in, fan_out)
            shapes[bias] = (fan_out,)
    return shapes


def _array_digest(arrays):
    """Hash names, shapes and contiguous little-endian float64 bytes, not ZIP metadata."""
    digest = hashlib.sha256()
    for name in sorted(arrays):
        array = np.ascontiguousarray(arrays[name], dtype=_FLOAT)
        digest.update(json.dumps([name, array.shape], separators=(",", ":")).encode("ascii"))
        digest.update(b"\0")
        digest.update(memoryview(array).cast("B"))
    return digest.hexdigest()


def _percent(fraction):
    np.clip(fraction, 0.0, 1.0, out=fraction)
    fraction *= 100.0
    return fraction


def _predict(encoded, layers):
    for i, (weight, bias) in enumerate(layers):
        encoded = encoded @ weight
        encoded += bias
        if i < len(layers) - 1:
            np.maximum(encoded, 0.0, out=encoded)
    return _percent(encoded[:, 0])


def load(path: Path):
    """Read a shared or independent NPZ and return a scorer for accepted task rows."""
    archive = np.load(path, allow_pickle=False)
    if not isinstance(archive, np.lib.npyio.NpzFile):
        raise ValueError("expected a numeric learner NPZ")
    with archive:
        shared = _layer_keys("shared")[0][0] in archive.files
        shapes = _array_shapes(shared)
        if len(archive.files) != len(shapes) or set(archive.files) != shapes.keys():
            raise ValueError("unexpected learner arrays")
        arrays = {}
        for name, shape in shapes.items():
            array = archive[name]
            if array.dtype != _FLOAT or array.shape != shape or not np.isfinite(array).all():
                raise ValueError(f"invalid learner array: {name}")
            arrays[name] = array

    scalers = {task: tuple(arrays[key] for key in _scaler_keys(task)) for task in TASKS}
    if any((divisor <= 0.0).any() for _, divisor in scalers.values()):
        raise ValueError("invalid learner scaler divisor")

    def layers(prefix):
        return tuple((arrays[weight], arrays[bias]) for weight, bias in _layer_keys(prefix))

    if shared:
        shared_layers = layers("shared")
        layers_by_task = dict.fromkeys(TASKS, shared_layers)
    else:
        layers_by_task = {task: layers(f"task{_TASK_INDEX[task]}") for task in TASKS}

    def score(task, rows):
        return _predict(_design(task, rows, scalers[task], shared), layers_by_task[task])

    return score


def _fit_network(make_model, prefix, x, y):
    training_digest = _array_digest({"features": x, "target_fraction": y})
    model = make_model().fit(x, y)
    if model.out_activation_ != "identity" or len(model.coefs_) != _LAYER_COUNT:
        raise ValueError("unexpected sklearn network architecture")
    arrays = {}
    for (weight, bias), weights, biases in zip(_layer_keys(prefix), model.coefs_, model.intercepts_):
        arrays[weight] = np.ascontiguousarray(weights, dtype=_FLOAT)
        arrays[bias] = np.ascontiguousarray(biases, dtype=_FLOAT)
    metadata = {
        "training_rows": len(y),
        "training_design_sha256": training_digest,
        "layer_widths": [x.shape[1], *_HIDDEN, 1],
        "parameters": sum(array.size for array in arrays.values()),
        "epochs": int(model.n_iter_),
        # Adam's counter is minibatch updates; MLPRegressor.t_ counts examples.
        "optimizer_updates": int(model._optimizer.t),
        "weight_sha256": _array_digest(arrays),
    }
    return model, arrays, metadata


def _save(path, scalers, weights):
    arrays = scalers | weights
    np.savez(path, allow_pickle=False, **arrays)
    with path.open("rb") as file:
        artifact_sha256 = hashlib.file_digest(file, "sha256").hexdigest()
    return {
        "bytes": path.stat().st_size,
        "artifact_sha256": artifact_sha256,
        "numeric_state_sha256": _array_digest(arrays),
    }


def _parity(task, rows, model, exported_score, scalers, shared):
    design = _design(task, rows, tuple(scalers[key] for key in _scaler_keys(task)), shared)
    difference = np.max(np.abs(exported_score(task, rows) - _percent(model.predict(design))))
    if not np.isfinite(difference) or difference > _FIT["parity_tolerance_pp"]:
        arm = "shared" if shared else "independent"
        raise ValueError(f"{arm} {task} NumPy/sklearn parity failed: {difference:.12g} pp")
    return float(difference)


def fit(train: dict[str, list[tuple]], target: dict[str, np.ndarray], seed: int, output: Path) -> dict:
    """Fit percent labels on fraction scale; write and verify both numeric artifacts."""
    from sklearn.neural_network import MLPRegressor

    parameters = _FIT["parameters"] | {"hidden_layer_sizes": _HIDDEN}

    def make_model():
        return MLPRegressor(random_state=seed, **parameters)

    fixture_seed = CONFIG["sampling"]["fixture_seed"]
    n_total = sum(len(train[task]) for task in TASKS)
    shared_x = np.zeros((n_total, _SHARED_WIDTH), dtype=_FLOAT)
    shared_y = np.empty(n_total, dtype=_FLOAT)
    scalers = {}
    independent_weights = {}
    independent = {}
    independent_records = {}
    start = 0
    for task in TASKS:
        rows = train[task]
        scores = np.asarray(target[task], dtype=_FLOAT)
        if not rows or scores.shape != (len(rows),) or not (0 <= scores.min() <= scores.max() <= 100):
            raise ValueError(f"invalid training labels for {task}")
        stop = start + len(rows)
        fraction = shared_y[start:stop]
        np.divide(scores, 100.0, out=fraction)
        encoded = _encode(task, rows)
        scaler = _standardizer(task, encoded)
        scalers.update(zip(_scaler_keys(task), scaler))
        _scale(task, encoded, *scaler)
        _active_block(task, shared_x[start:stop])[:] = encoded
        model, weights, record = _fit_network(make_model, f"task{_TASK_INDEX[task]}", encoded, fraction)
        independent[task] = model
        independent_weights.update(weights)
        independent_records[task] = record
        start = stop
    shared, shared_weights, shared_record = _fit_network(make_model, "shared", shared_x, shared_y)

    output.mkdir(parents=True, exist_ok=True)
    shared_path, independent_path = output / "shared.npz", output / "independent.npz"
    artifacts = {
        "shared": _save(shared_path, scalers, shared_weights),
        "independent": _save(independent_path, scalers, independent_weights),
    }
    shared_score, independent_score = load(shared_path), load(independent_path)
    parity = {"shared": {}, "independent": {}}
    for task in TASKS:
        rows = generate(task, fixture_seed, _FIXTURE_ROWS)
        if len(rows) != _FIXTURE_ROWS or not set(rows).isdisjoint(train[task]):
            raise ValueError(f"invalid parity fixture for {task}")
        parity["shared"][task] = _parity(task, rows, shared, shared_score, scalers, shared=True)
        parity["independent"][task] = _parity(
            task, rows, independent[task], independent_score, scalers, shared=False
        )
    return {
        "seed": seed,
        "parameters": parameters,
        "fit_records": {"shared": shared_record, "independent": independent_records},
        "artifacts": artifacts,
        "parity": {
            "fixture_seed": fixture_seed,
            "rows_per_task": _FIXTURE_ROWS,
            "tolerance_pp": _FIT["parity_tolerance_pp"],
            "max_difference_pp": parity,
        },
    }
