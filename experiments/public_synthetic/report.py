# SPDX-License-Identifier: MIT
"""Summarize synthetic calculator agreement and verify aggregate publication inputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from math import isclose, isfinite, sqrt
from pathlib import Path
import re
from statistics import NormalDist
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

HERE = Path(__file__).resolve().parent
BAND_CUTS = (3, 5, 10)
ERROR_CUTS = (1, 5, 10)
ARMS = ("shared", "independent")
Z95 = NormalDist().inv_cdf(0.975)


def _wilson(count: int, n: int) -> tuple[float, float]:
    p = count / n
    z2 = Z95 ** 2
    center = p + z2 / (2 * n)
    width = Z95 * sqrt((p * (1 - p) + z2 / (4 * n)) / n)
    denominator = 1 + z2 / n
    return ((center - width) / denominator if count else 0.0,
            (center + width) / denominator if count < n else 1.0)


def _paired_percent(truth: ArrayLike, prediction: ArrayLike) -> tuple[NDArray, NDArray]:
    import numpy as np

    left, right = np.asarray(truth, dtype=float), np.asarray(prediction, dtype=float)
    if left.ndim != 1 or right.shape != left.shape:
        raise ValueError("Scores must be aligned one-dimensional percentage vectors")
    if not all(((x >= 0) & (x <= 100)).all() for x in (left, right)):
        raise ValueError("Scores must be finite percentages from 0 to 100")
    return left, right


def metrics(task: str, arm: str, seed: int, truth: ArrayLike, prediction: ArrayLike) -> dict:
    """Return broad agreement metrics in pp, with inclusive tail counts and fraction rates."""
    import numpy as np

    left, right = _paired_percent(truth, prediction)
    n = len(left)
    if not n:
        raise ValueError("The broad agreement denominator must be positive")
    error = right - left
    signed = float(error.mean())
    np.abs(error, out=error)
    p95, p99 = np.quantile(error, (0.95, 0.99), method="linear")
    row = dict(task=task, arm=arm, seed=seed, n=n, mean_signed_error_pp=signed,
               mae_pp=float(error.mean()), p95_pp=float(p95), p99_pp=float(p99), max_pp=float(error.max()))
    for cut in ERROR_CUTS:
        count = int(np.count_nonzero(error >= cut))
        row[f"count_ge_{cut}pp"] = count
        row[f"rate_ge_{cut}pp"] = count / n
    row["ge_5pp_ci95_low"], row["ge_5pp_ci95_high"] = _wilson(row["count_ge_5pp"], n)
    return row


def bands(values: ArrayLike) -> NDArray:
    """Return PREVENT-ASCVD broad bands; equality belongs to the upper band."""
    import numpy as np

    return np.searchsorted(BAND_CUTS, values, side="right")


def crossing(arm: str, seed: int, scope: str, cut_percent: int | str | None,
             truth: ArrayLike, prediction: ArrayLike) -> dict:
    """Count directional band changes (broad) or crossings of one specified cut (near)."""
    import numpy as np

    left, right = _paired_percent(truth, prediction)
    n = len(left)
    if scope == "broad" and cut_percent in ("", None) and n:
        reference, estimated = bands(left), bands(right)
        cut_percent = below = at_or_above = ""
    elif scope == "near" and cut_percent in BAND_CUTS:
        reference, estimated = left >= cut_percent, right >= cut_percent
        at_or_above = int(np.count_nonzero(reference))
        below = n - at_or_above
    else:
        raise ValueError("Expected a nonempty broad sample or one defined near cut")
    up = int(np.count_nonzero(estimated > reference))
    down = int(np.count_nonzero(estimated < reference))
    disagree = up + down
    low, high = _wilson(disagree, n) if scope == "broad" else ("", "")
    return dict(arm=arm, seed=seed, scope=scope, cut_percent=cut_percent, n=n,
                below=below, at_or_above=at_or_above, up=up, down=down, disagree=disagree,
                rate=disagree / n if n else "", ci95_low=low, ci95_high=high)


def primary(errors: dict[str, NDArray]) -> dict[str, float]:
    """Equal-task shared minus independent MAE; bootstrap fixed fits, within synthetic streams."""
    import numpy as np

    config = _json(HERE / "protocol.json")["metrics"]
    rng = np.random.default_rng(config["bootstrap_seed"])
    draws = np.zeros(config["bootstrap_draws"])
    if not errors:
        raise ValueError("The paired comparison needs at least one task")
    estimate = 0.0
    for task in sorted(errors):
        differences = np.asarray(errors[task], dtype=float)
        if differences.ndim != 1 or not differences.size or not np.isfinite(differences).all():
            raise ValueError(f"Paired absolute-error differences must be a nonempty finite vector: {task}")
        estimate += float(differences.mean())
        for start in range(0, draws.size, 64):
            chunk = draws[start:start + 64]
            indices = rng.integers(differences.size, size=(chunk.size, differences.size), dtype=np.intp)
            chunk += differences[indices].mean(axis=1)
    draws /= len(errors)
    low, high = np.quantile(draws, (0.025, 0.975), method="linear")
    return dict(estimate_pp=estimate / len(errors), ci95_low_pp=float(low), ci95_high_pp=float(high))


FIDELITY = ("task arm seed n mean_signed_error_pp mae_pp p95_pp p99_pp max_pp".split() +
            [f"{kind}_ge_{cut}pp" for cut in ERROR_CUTS for kind in ("count", "rate")] +
            ["ge_5pp_ci95_low", "ge_5pp_ci95_high"])
THRESHOLDS = "arm seed scope cut_percent n below at_or_above up down disagree rate ci95_low ci95_high".split()
COVERAGE = "task partition requested accepted overlap_with_train overlap_with_test".split()
TIMING = ("workload batch route processes rounds warmups p50_ms p95_ms paired_median_minus_exact_ms "
          "ci95_low_ms ci95_high_ms").split()
SIZES = "route code_bytes dependency_bytes model_bytes total_bytes".split()
HISTORICAL = ("panel task n cap shortfall eligibility mae_pp p95_pp p99_pp max_pp count_ge_1pp rate_ge_1pp "
              "count_ge_5pp rate_ge_5pp count_ge_10pp rate_ge_10pp").split()
COHORT = "scope n groups disagree up down rate ci95_low ci95_high".split()
SHA256 = re.compile(r"[0-9a-f]{64}")


def _require(condition, label: str) -> None:
    if not condition:
        raise ValueError(label)


def _json(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    _require(isinstance(data, dict), f"Expected a JSON object in {path.name}")
    return data


def _csv(path: Path, fields=()) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        header = reader.fieldnames or []
        _require(header and len(header) == len(set(header)) and (not fields or set(header) == set(fields)),
                 f"Unexpected columns: {path.name}")
        rows = list(reader)
    _require(rows and all(None not in row and None not in row.values() for row in rows),
             f"Empty or malformed rows: {path.name}")
    return rows


def _indexed(rows, key, label):
    index = {key(row): row for row in rows}
    _require(len(index) == len(rows), f"Duplicate keys: {label}")
    return index


def _number(raw, low, high, label):
    try:
        value = float(raw)
    except (TypeError, ValueError):
        raise ValueError(f"Missing or nonnumeric value: {label}") from None
    _require(isfinite(value) and low <= value <= high, f"Out of range: {label}")
    return value


def _count(raw, upper, label):
    _require(isinstance(raw, str) and raw.isascii() and raw.isdecimal(), f"Not a count: {label}")
    value = int(raw)
    _require(value <= upper, f"Count exceeds denominator: {label}")
    return value


def _same(actual, expected, label):
    _require(isclose(actual, expected, rel_tol=0, abs_tol=1e-10), f"Reconciliation failed: {label}")


def _rate(raw, count, n, label):
    if n:
        _same(_number(raw, 0, 1, label), count / n, label)
    else:
        _require(raw == "", f"Zero denominator must have a blank rate: {label}")


def _interval(row, low, high, bounds, label):
    lower = _number(row[low], *bounds, label)
    upper = _number(row[high], lower, bounds[1], label)
    return lower, upper


def _wilson_row(row, low, high, count, n, label):
    for actual, expected in zip(_interval(row, low, high, (0, 1), label), _wilson(count, n), strict=True):
        _same(actual, expected, label)


def _tail_count(row, cut, n, maximum, label):
    count = _count(row[f"count_ge_{cut}pp"], n, label)
    _rate(row[f"rate_ge_{cut}pp"], count, n, label)
    if n:
        _require(bool(count) == (maximum >= cut), f"Maximum and ≥{cut} pp count disagree: {label}")
    return count


def _sha_map(mapping, label):
    _require(isinstance(mapping, dict) and all(isinstance(value, str) and SHA256.fullmatch(value)
                                             for value in mapping.values()), f"Invalid SHA-256 map: {label}")
    return mapping


def _bound_file(base, relative, expected):
    rel = Path(relative)
    path = base / rel
    _require(not rel.is_absolute() and rel.parts and ".." not in rel.parts
             and path.resolve() == path and path.is_file(), f"Missing or unsafe receipt file: {relative}")
    with path.open("rb") as handle:
        actual = hashlib.file_digest(handle, "sha256").hexdigest()
    _require(actual == expected, f"SHA-256 mismatch: {relative}")
    return path


def _manifests(root, tables):
    for namespace in sorted(path for path in tables.iterdir() if path.is_dir()):
        path = namespace / "table_manifest.json"
        resources = {
            "fragments": set(namespace.glob("*.md")),
            "figures": {item for item in namespace.iterdir() if item.suffix.lower() in {".pdf", ".svg", ".png"}},
        }
        if not path.exists() and not any(resources.values()):
            continue
        _require(path.resolve() == path and path.is_file(), f"Missing or unsafe table manifest: {namespace.name}")
        receipt = _json(path)
        groups = ("fragments", "figures", "aggregate_files_sha256", "source_files_sha256")
        _require(any(key in receipt for key in groups), f"Missing digest bindings: {namespace.name}")
        for key in groups:
            bound = set()
            for name, digest in _sha_map(receipt.get(key, {}), f"{namespace.name}/{key}").items():
                if key == "source_files_sha256":
                    base = root
                elif key == "figures" and name.startswith(("tables/", "figures/")):
                    base = tables.parent
                else:
                    base = namespace
                bound.add(_bound_file(base, name, digest))
            _require(resources.get(key, set()) <= bound, f"Unbound {key}: {namespace.name}")


def _synthetic(root, folder):
    code = root / "experiments/public_synthetic"
    receipt = _json(folder / "run_manifest.json")
    fields = "phase protocol_sha256 requirements_lock_sha256 code_sha256 input_sha256 environment fits primary files"
    _require(set(receipt) == set(fields.split()) and receipt["phase"] in ("run", "smoke"),
             "Unexpected synthetic run manifest schema or phase")
    full = receipt["phase"] == "run"
    setting = "full" if full else "smoke"
    _require(full or not (folder / "summary.md").exists(), "Smoke results must not feed the publication summary")
    config = _json(_bound_file(code, "protocol.json", receipt["protocol_sha256"]))
    _require(receipt["requirements_lock_sha256"] == config["requirements_lock_sha256"], "Research lock differs from protocol")
    _bound_file(code, "requirements.lock", receipt["requirements_lock_sha256"])
    code_hashes = _sha_map(receipt["code_sha256"], "synthetic code")
    _require(set(code_hashes) == {path.name for path in code.glob("*.py")}, "Incomplete synthetic code receipt")
    for name, digest in code_hashes.items():
        _bound_file(code, name, digest)
    files = _sha_map(receipt["files"], "synthetic aggregate files")
    _require(set(files) == set(config["outputs"]) - {"run_manifest.json"}, "Incomplete synthetic aggregate receipt")
    for name, digest in files.items():
        _bound_file(folder, name, digest)
    tasks, seeds = config["task_order"], config["fits"][f"{setting}_seeds"]
    sizes = config["sampling"][setting]
    coverage_keys = {(task, part) for task in tasks for part in ("train", "test")} | {(tasks[0], "near_candidates")}
    _require(set(_sha_map(receipt["input_sha256"], "synthetic inputs")) ==
             {f"{task}/{part}" for task, part in coverage_keys}, "Incomplete synthetic input receipt")
    coverage = _indexed(_csv(folder / "coverage.csv", COVERAGE), lambda r: (r["task"], r["partition"]), "coverage")
    _require(set(coverage) == coverage_keys, "Incomplete synthetic coverage")
    for (task, part), row in coverage.items():
        label = f"coverage/{task}/{part}"
        n = sizes[part]
        _require(all(_count(row[key], n, label) == n for key in ("accepted", "requested")) and
                 all(_count(row[key], 0, label) == 0 for key in ("overlap_with_train", "overlap_with_test")),
                 f"Incomplete or overlapping partition: {label}")
    fidelity = _indexed(_csv(folder / "fidelity.csv", FIDELITY), lambda r: (r["task"], r["arm"], r["seed"]), "fidelity")
    _require(set(fidelity) == {(task, arm, str(seed)) for task in tasks for arm in ARMS for seed in seeds},
             "Incomplete synthetic fidelity rows")
    for key, row in fidelity.items():
        label = "/".join(key)
        n = _count(row["n"], sizes["test"], label)
        _require(n == sizes["test"], f"Incomplete fidelity denominator: {label}")
        maximum = _number(row["max_pp"], 0, 100, label)
        p99 = _number(row["p99_pp"], 0, maximum, label)
        _number(row["p95_pp"], 0, p99, label)
        mae = _number(row["mae_pp"], 0, maximum, label)
        _number(row["mean_signed_error_pp"], -mae, mae, label)
        one, five, ten = [_tail_count(row, cut, n, maximum, label) for cut in ERROR_CUTS]
        _require(one >= five >= ten, f"Nested tail counts are not monotone: {label}")
        _wilson_row(row, "ge_5pp_ci95_low", "ge_5pp_ci95_high", five, n, label)
    comparison = receipt["primary"]
    _require(isinstance(comparison, dict) and set(comparison) == {"estimate_pp", "ci95_low_pp", "ci95_high_pp"},
             "Unexpected primary comparison schema")
    representative = str(config["fits"]["representative_seed"])
    estimate = sum(float(fidelity[t, "shared", representative]["mae_pp"]) -
                   float(fidelity[t, "independent", representative]["mae_pp"]) for t in tasks) / len(tasks)
    _same(_number(comparison["estimate_pp"], -100, 100, "primary estimate"), estimate, "primary estimate")
    _interval(comparison, "ci95_low_pp", "ci95_high_pp", (-100, 100), "primary CI")
    _threshold_rows(folder, seeds, sizes, config["sampling"]["near"])
    _engineering_rows(folder, receipt["phase"], config["timing"])
    environment, fits = receipt["environment"], receipt["fits"]
    _require(isinstance(environment, dict) and environment.get("threads") ==
             {f"{item}_NUM_THREADS": "1" for item in ("OMP", "MKL", "OPENBLAS", "BLIS")} and
             environment.get("route_imports") == {"exact": ["numpy", "cvd_risk"], "shared": ["numpy"], "independent": ["numpy"]},
             "Synthetic thread caps or route imports differ from protocol")
    _require(isinstance(fits, list) and all(isinstance(row, dict) for row in fits) and
             [row.get("seed") for row in fits] == seeds, "Incomplete synthetic fit metadata")


def _threshold_rows(folder, seeds, sizes, near):
    rows = _indexed(_csv(folder / "thresholds.csv", THRESHOLDS),
                    lambda r: (r["arm"], r["seed"], r["scope"], r["cut_percent"]), "thresholds")
    cuts = [("broad", "")] + [("near", str(cut)) for cut in near["cuts_percent"]]
    _require(set(rows) == {(arm, str(seed), scope, cut) for arm in ARMS for seed in seeds for scope, cut in cuts},
             "Incomplete synthetic threshold rows")
    reference_counts = {}
    for key, row in rows.items():
        label = "/".join(key)
        broad = row["scope"] == "broad"
        cap = sizes["test"] if broad else min(near["first_per_cut_cap"], sizes["near_candidates"])
        n = _count(row["n"], cap, label)
        up, down, disagree = [_count(row[name], n, label) for name in ("up", "down", "disagree")]
        _require(up + down == disagree, f"Directional crossings do not add up: {label}")
        _rate(row["rate"], disagree, n, label)
        if broad:
            _require(n == cap and row["below"] == row["at_or_above"] == "", f"Incorrect broad threshold denominator: {label}")
            _wilson_row(row, "ci95_low", "ci95_high", disagree, n, label)
        else:
            below, above = (_count(row[field], n, label) for field in ("below", "at_or_above"))
            _require(below + above == n and up <= below and down <= above
                     and row["ci95_low"] == row["ci95_high"] == "", f"Incorrect near threshold counts: {label}")
            _require(reference_counts.setdefault(key[-1], (below, above)) == (below, above),
                     f"Near-cut reference counts changed by fit: {label}")
    _require(sum(sum(counts) for counts in reference_counts.values()) <= sizes["near_candidates"],
             "Near-cut counts exceed candidate count")


def _engineering_rows(folder, phase, config):
    full = phase == "run"
    settings = config["full" if full else "smoke"]
    routes = config["route_order"]
    timings = _indexed(_csv(folder / "timing.csv", TIMING), lambda r: (r["workload"], r["batch"], r["route"]), "timing")
    expected = {(work, str(batch), route) for work, batch in config["workloads"]
                if full or batch <= 32 for route in routes}
    _require(set(timings) == expected, "Timing workloads or routes differ from protocol")
    for key, row in timings.items():
        label = "/".join(key)
        _require(all(_count(row[name], count, label) == count for name, count in settings.items()),
                 f"Timing repetition counts differ from protocol: {label}")
        median = _number(row["p50_ms"], 0, float("inf"), label)
        _number(row["p95_ms"], median, float("inf"), label)
        diff = _number(row["paired_median_minus_exact_ms"], -float("inf"), float("inf"), label)
        if full and row["route"] != "exact":
            _interval(row, "ci95_low_ms", "ci95_high_ms", (-float("inf"), float("inf")), label)
        else:
            _require(row["ci95_low_ms"] == row["ci95_high_ms"] == "", f"Unexpected timing interval: {label}")
        if row["route"] == "exact":
            _same(diff, 0, label)
    records = _indexed(_csv(folder / "sizes.csv", SIZES), lambda r: r["route"], "sizes")
    _require(set(records) == set(routes), "Incomplete deployment size rows")
    for route, row in records.items():
        total = _count(row["total_bytes"], 2**63 - 1, route)
        code, dependency, model = [_count(row[key], total, route) for key in SIZES[1:4]]
        _require(code + dependency + model == total and code > 0 and dependency > 0
                 and (model > 0) == (route != "exact"), f"Deployment size components disagree: {route}")
    _require(records["shared"]["dependency_bytes"] == records["independent"]["dependency_bytes"],
             "Learned dependency footprints must match")


# Anchors identify distinct, frozen engineering panels, not pooled replications.
HISTORICAL_ANCHORS = {
    ("clinical-v2", "QRISK3"): (9450, 4.663528263533906, 37.39283065135824, 76, 13),
    ("clinical-v2", "SMART2"): (9469, 3.04753081111567, 23.8985629951682, 23, 6),
    ("clinical-v3", "QRISK3"): (9464, 4.40568591553756, 35.07672587814719, 57, 12),
    ("clinical-v3", "SMART2"): (9418, 2.8655259759147746, 30.99395782570916, 16, 6),
}
# Denominator, participant components, disagreements, up, down, and bootstrap limits.
COHORT_ANCHORS = {
    "primary": (2920, 2916, 29, 29, 0, (0.006500171057133082, 0.013720447778412932)),
    "restricted": (1039, 1039, 7, 7, 0, (0.0019249278152069298, 0.011549566891241578)),
    "synthetic": (10000, 10000, 110, 66, 44, None),
}
# Frozen mixed-1024 warm full-route P95 and installed logical footprint.
ENGINEERING_ANCHORS = {
    "exact": (120.0560032, 97631099, 0),
    "representative": (151.21371134999998, 1018931047, 1669161),
    "matched_independent": (411.0327613, 615819986, 43026970),
}


def _historical_ledger(path):
    rows = _indexed(_csv(path, HISTORICAL), lambda r: (r["panel"], r["task"]), path.name)
    panels = {panel for panel, _ in HISTORICAL_ANCHORS}
    _require({key[0] for key in rows} == panels and set(HISTORICAL_ANCHORS) <= rows.keys(), "Historical panels are incomplete")
    first, second = ({task for p, task in rows if p == panel} for panel in sorted(panels))
    _require(len(first) == 32 and first == second, "Historical panels must each have the same 32 distinct tasks")
    for key, row in rows.items():
        label = "/".join(key)
        cap = _count(row["cap"], 10000, label)
        n = _count(row["n"], cap, label)
        eligibility = "complete" if n == cap else "partial" if n else "unavailable"
        _require(cap == 10000 and _count(row["shortfall"], cap, label) == cap - n and row["eligibility"] == eligibility,
                 f"Historical coverage differs from design: {label}")
        if n:
            maximum = _number(row["max_pp"], 0, 100, label)
            p99 = _number(row["p99_pp"], 0, maximum, label)
            _number(row["p95_pp"], 0, p99, label)
            _number(row["mae_pp"], 0, maximum, label)
        else:
            p99 = maximum = None
            _require(all(not row[field] for field in ("mae_pp", "p95_pp", "p99_pp", "max_pp")),
                     f"Historical error summary without eligible rows: {label}")
        one, five, ten = (_tail_count(row, cut, n, maximum, label) for cut in ERROR_CUTS)
        _require(one >= five >= ten, f"Historical nested tail counts are not monotone: {label}")
        if key in HISTORICAL_ANCHORS:
            for actual, expected in zip((n, p99, maximum, five, ten), HISTORICAL_ANCHORS[key], strict=True):
                _require(actual is not None, f"Missing historical headline value: {label}")
                _same(actual, expected, label)
    for panel in sorted(panels):
        extract = path.parent / panel / "representative-broad.csv"
        source = _indexed(_csv(extract, HISTORICAL), lambda r: (r["panel"], r["task"]), panel)
        _require(source == {key: row for key, row in rows.items() if key[0] == panel},
                 f"Historical panel extract disagrees with ledger: {panel}")


def _cohort_ledger(path):
    rows = _indexed(_csv(path, COHORT), lambda r: r["scope"], path.name)
    _require(set(rows) == set(COHORT_ANCHORS), "PREVENT cohort comparisons are incomplete")
    fields = ("n", "groups", "disagree", "up", "down")
    for scope, anchor in COHORT_ANCHORS.items():
        row = rows[scope]
        n = anchor[0]
        _require(tuple(_count(row[name], n, scope) for name in fields) == anchor[:-1],
                 f"Frozen PREVENT band count differs: {scope}")
        _rate(row["rate"], int(row["disagree"]), n, scope)
        expected_ci = anchor[-1]
        if expected_ci is None:
            _require(row["ci95_low"] == row["ci95_high"] == "", f"Unexpected cohort interval: {scope}")
        else:
            ci = _interval(row, "ci95_low", "ci95_high", (0, 1), scope)
            for actual, expected in zip(ci, expected_ci, strict=True):
                _same(actual, expected, scope)


def _historical_engineering(folder):
    benchmark = folder / "benchmark.csv"
    footprints = folder / "installed-bytes.csv"
    if not (benchmark.exists() or footprints.exists()):
        return
    timing = _indexed([row for row in _csv(benchmark) if
                       (row["workload"], row["batch"], row["boundary"]) == ("mixed", "1024", "warm_full_route")],
                      lambda row: row["role"], "historical timing")
    installed = _indexed(_csv(footprints), lambda row: row["role"], "historical footprints")
    _require(set(timing) == set(installed) == set(ENGINEERING_ANCHORS), "Incomplete historical engineering comparison")
    for role, (p95, site, weights) in ENGINEERING_ANCHORS.items():
        latency, footprint = timing[role], installed[role]
        _require(latency["status"] == footprint["status"] == "complete" and latency["calls"] == "30",
                 f"Incomplete historical engineering result: {role}")
        _same(_number(latency["p95_ms"], 0, float("inf"), role), p95, role)
        _require([int(footprint[field]) for field in ("site_packages_bytes", "checkpoint_bytes", "total_bytes")] ==
                 [site, weights, site + weights], f"Historical footprint differs from frozen counts: {role}")
    shared = int(installed["representative"]["checkpoint_bytes"])
    independent = int(installed["matched_independent"]["checkpoint_bytes"])
    _require(round(independent / shared, 2) == 25.78, "Historical learned artifact ratio differs from the ledger")


def verify(root: Path) -> None:
    """Check staged aggregate identities and recoverable numerical invariants without NumPy."""
    root = Path(root).resolve()
    tables = root / "paper/tables"
    _require(tables.is_dir(), "Missing publication tables directory")
    _manifests(root, tables)
    historical, cohort = tables / "historical-ledger.csv", tables / "cohort-ledger.csv"
    if historical.exists():
        _historical_ledger(historical)
    if cohort.exists():
        _cohort_ledger(cohort)
    _historical_engineering(tables / "clinical-v3")
    folder = tables / "public-synthetic"
    artifacts = ("run_manifest.json", "fidelity.csv", "coverage.csv", "thresholds.csv", "timing.csv", "sizes.csv", "summary.md")
    if any((folder / name).exists() for name in artifacts):
        _synthetic(root, folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("verify",))
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()
    try:
        verify(args.root)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"Aggregate verification failed: {error}\n")
    print("Aggregate verification passed.")


if __name__ == "__main__":
    main()
