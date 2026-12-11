# SPDX-License-Identifier: MIT
"""Synthetic experiment inputs and routing. Not for patient care or live clinical use."""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable, Mapping
from functools import lru_cache
from pathlib import Path

import numpy as np

CONFIG = json.loads(Path(__file__).with_name("protocol.json").read_text(encoding="utf-8"))
TASKS = tuple(CONFIG["task_order"])
_FEATURES = CONFIG["features"]
_TASK_INDEX = {task: index for index, task in enumerate(TASKS)}
CONTINUOUS = {task: tuple(_FEATURES[task]["continuous"]) for task in TASKS}
CATEGORIES = {
    task: {
        "sex": tuple(CONFIG["sex"]),
        **{name: tuple(labels) for name, labels in _FEATURES[task].get("categorical", {}).items()},
    }
    for task in TASKS
}
_DISEASE = {task: tuple(_FEATURES[task].get("disease_bits_lsb_first", ())) for task in TASKS}
FIELDS = {
    task: (*CONTINUOUS[task], *CATEGORIES[task], *_FEATURES[task]["flags"], *_DISEASE[task])
    for task in TASKS
}
_CONT_BOUNDS = {
    task: tuple(
        (name, low, high, name in _FEATURES[task].get("upper_open", ()))
        for name, (low, high) in _FEATURES[task]["continuous"].items()
    )
    for task in TASKS
}
_CODE_BOUNDS = {
    task: (
        *(len(labels) for labels in CATEGORIES[task].values()),
        *((2,) * (len(_FEATURES[task]["flags"]) + len(_DISEASE[task]))),
    )
    for task in TASKS
}
_QRISK_SEX = FIELDS["QRISK3"].index("sex")
_QRISK_ED = FIELDS["QRISK3"].index("erectile_dysfunction")
_QRISK_FEMALE = CATEGORIES["QRISK3"]["sex"].index("female")
_SMART_YEARS = FIELDS["SMART2"].index("years_since_diagnosis")
_SMART_YEARS_MAX = _FEATURES["SMART2"]["continuous"]["years_since_diagnosis"][1]
_SMART_DISEASE = FIELDS["SMART2"].index(_DISEASE["SMART2"][0])

Row = tuple[int | float, ...]
Scorer = Callable[[str, list[Row]], np.ndarray]


def _normalize(task: str, values: Iterable) -> Row | None:
    values = iter(values)
    row = []
    for name, low, high, upper_open in _CONT_BOUNDS[task]:
        value = next(values)
        if type(value) not in (int, float) and not isinstance(value, (np.integer, np.floating)):
            return None
        if not low <= value <= high:
            return None
        if name == "age":
            integer = int(value)
            if integer != value:
                return None
            row.append(integer)
        else:
            number = float(value)
            if upper_open and number == high:
                return None
            row.append(number)
    for limit in _CODE_BOUNDS[task]:
        value = next(values)
        if type(value) is not int and not isinstance(value, np.integer):
            return None
        if not 0 <= value < limit:
            return None
        row.append(int(value))
    if task == "QRISK3":
        if (row[_QRISK_SEX] == _QRISK_FEMALE
                and row[_QRISK_ED] != _FEATURES[task]["female_erectile_dysfunction"]):
            return None
    elif task == "SMART2":
        if row[_SMART_YEARS] > min(_SMART_YEARS_MAX, row[0] - 30) or not any(row[_SMART_DISEASE:]):
            return None
    return tuple(row)


def generate(task: str, seed: int, n: int, exclude: Iterable[Row] = ()) -> list[Row]:
    """Draw exactly n candidates, retaining valid unique rows in draw order without refilling."""
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, _TASK_INDEX[task]])))
    features = _FEATURES[task]
    columns = {}
    for name, low, high, _ in _CONT_BOUNDS[task]:
        if name == "age":
            columns[name] = rng.integers(low, high + 1, size=n)
        elif task == "SMART2" and name == "years_since_diagnosis":
            ceiling = np.minimum(_SMART_YEARS_MAX, columns["age"] - 30)
            columns[name] = rng.uniform(low, ceiling, size=n)
        elif name in features.get("log_uniform", ()):
            columns[name] = np.exp(rng.uniform(np.log(low), np.log(high), size=n))
        else:
            columns[name] = rng.uniform(low, high, size=n)
    for name, labels in CATEGORIES[task].items():
        if task == "QRISK3" and name == "diabetes":
            columns[name] = rng.choice(len(labels), size=n, p=features["diabetes_probabilities"])
        else:
            columns[name] = rng.integers(len(labels), size=n)
    for name in features["flags"]:
        columns[name] = (rng.random(n) < features["flag_probability"]).astype(np.int8)
    if task == "QRISK3":
        columns["erectile_dysfunction"][columns["sex"] == _QRISK_FEMALE] = features["female_erectile_dysfunction"]
    elif task == "SMART2":
        low, high = features["mask_uniform_inclusive"]
        masks = rng.integers(low, high + 1, size=n)
        for bit, name in enumerate(_DISEASE[task]):
            columns[name] = (masks >> bit) & 1
    names = FIELDS[task]
    seen = set(exclude)
    accepted = []
    for values in zip(*(columns[name].tolist() for name in names), strict=True):
        row = _normalize(task, values)
        if row is not None and row not in seen:
            seen.add(row)
            accepted.append(row)
    return accepted


@lru_cache(maxsize=len(TASKS))
def _reference(task: str) -> Callable:
    # The learned paths never import the upstream distribution.
    if task == "PREVENT-ASCVD":
        from cvd_risk.prevent import prevent

        return prevent
    if task == "QRISK3":
        from cvd_risk.qrisk3 import qrisk3

        return qrisk3
    if task == "SMART2":
        from cvd_risk.smart2 import smart2

        return smart2
    raise KeyError(task)


def _validated_vector(task: str, values, n: int, maximum: float) -> np.ndarray:
    vector = np.asarray(values, dtype=np.float64)
    if vector.shape != (n,):
        raise ValueError(f"{task}: expected scoring shape {(n,)}, got {vector.shape}")
    if n and not (vector.min() >= 0 and vector.max() <= maximum):
        raise ValueError(f"{task}: scoring output must be finite and in [0, {maximum:g}]")
    return vector


def exact(task: str, rows: list[Row]) -> np.ndarray:
    """Score one normalized task batch with the external reference; return a 1D percent array."""
    fields = FIELDS[task]
    if not rows:
        return np.empty(0, dtype=np.float64)
    matrix = np.asarray(rows, dtype=np.float64)
    columns = {name: matrix[:, index] for index, name in enumerate(fields)}
    for name, labels in CATEGORIES[task].items():
        columns[name] = np.take(labels, columns[name].astype(np.intp))
    if task == "PREVENT-ASCVD":
        factor = _FEATURES[task]["lipid_mg_dl_to_mmol_l"]
        columns["total_chol"] *= factor
        columns["hdl_chol"] *= factor
    fractions = _reference(task)(**columns, **_FEATURES[task].get("exact_options", {}))
    return _validated_vector(task, fractions, len(rows), 1.0) * 100.0


def request(task: str, row: Row) -> dict:
    """Make a deserialized synthetic request with integer category codes and 0/1 flags."""
    return {"task": task, **dict(zip(FIELDS[task], row, strict=True))}


def route(records: Iterable[Mapping], scorer: Scorer) -> list[dict]:
    """Parse synthetic requests and return results in order, batching each accepted task once.

    Category and flag values must be numeric integer codes, not labels, booleans,
    or coerced strings. Rejections carry no numerical risk. Scoring failures are
    experiment failures rather than rejections or predictions.
    """
    results = []
    batches = {}
    for record in records:
        task = record.get("task") if isinstance(record, Mapping) else None
        task = task if isinstance(task, str) else None
        features = _FEATURES.get(task)
        outcome = {
            "task": task,
            "status": "unsupported_task" if features is None else "invalid_input",
            "endpoint": None if features is None else features["endpoint"],
            "horizon_years": None if features is None else features["horizon_years"],
            "risk_percent": None,
        }
        results.append(outcome)
        if features is None:
            continue
        row = _normalize(task, (record.get(name) for name in FIELDS[task]))
        if row is None:
            continue
        if task not in batches:
            batches[task] = ([], [])
        rows, outputs = batches[task]
        rows.append(row)
        outputs.append(outcome)
    for task, (rows, outputs) in batches.items():
        predictions = _validated_vector(task, scorer(task, rows), len(rows), 100.0)
        for result, prediction in zip(outputs, predictions, strict=True):
            result["status"] = "ok"
            result["risk_percent"] = float(prediction)
    return results
