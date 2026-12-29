# SPDX-License-Identifier: MIT
"""Paired software discrepancies. Neither seeds nor cut-enriched rows are patients."""

from collections import defaultdict

import numpy as np

from experiments.public_synthetic.report import _wilson, crossing, metrics
from . import sampling, versions
from .design import upper_bound
from .registry import MARGINS, PROTOCOL, RATES, SPECS


def directions(truth, predicted, cuts):
    """One signed movement per row, regardless of the number of cuts traversed."""
    return np.sign(np.searchsorted(cuts, predicted, side='right') - np.searchsorted(cuts, truth, side='right'))


def crossings(truth, predicted, cuts, *, broad, rounded_truth=None, rounded_prediction=None):
    truth, predicted = np.asarray(truth, float), np.asarray(predicted, float)
    if truth.ndim != 1 or truth.shape != predicted.shape or not all(((x >= 0) & (x <= 100)).all() for x in (truth, predicted)):
        raise ValueError('incompatible paired percentages')
    n = len(truth)
    if rounded_truth is None:
        rounded_truth = versions.round_vector(truth)
    if rounded_prediction is None:
        rounded_prediction = versions.round_vector(predicted)
    raw = directions(truth, predicted, cuts)
    displayed = directions(rounded_truth, rounded_prediction, cuts)
    up, down = int((raw > 0).sum()), int((raw < 0).sum())
    out = dict(n=n, up=up, down=down, unchanged=n-up-down, disagree=up+down,
               hidden=int(((raw != 0) & (displayed == 0)).sum()),
               created=int(((raw == 0) & (displayed != 0)).sum()),
               retained_crossings=int(((raw != 0) & (displayed != 0)).sum()),
               still_same_band=int(((raw == 0) & (displayed == 0)).sum()))
    for key, count in [('up_', up), ('down_', down), ('', up+down)]:
        low, high = _wilson(count, n) if broad and n else ('', '')
        out[key+'rate'] = count/n if n else ''
        out[key+'ci95_low'], out[key+'ci95_high'] = low, high
    return out


def thresholds(panel, predicted, arm, seed, rounded_truth, rounded_prediction):
    task = panel.task
    broad = panel.partition == 'broad'
    age = np.fromiter((r[0] for r in panel.rows), int, count=len(panel.rows))
    for key, rule in sampling.bands(task):
        lo, hi = rule['ages']
        use = (age >= lo) & (age <= hi)
        if broad:
            slices = [('', 'all', use)]
        else:
            slices = [(cut, name, use & (panel.cut == cut) & side) for cut in rule['cuts']
                      for name, side in [('below', panel.labels < cut), ('at or above', panel.labels >= cut)]]
        for cut, side, mask in slices:
            truth, scores = panel.labels[mask], predicted[mask]
            counts = crossings(truth, scores, rule['cuts'] if broad else [cut], broad=broad,
                               rounded_truth=rounded_truth[mask], rounded_prediction=rounded_prediction[mask])
            if key == 'prevent' and (not broad or len(truth)):
                prior = crossing(arm, seed, panel.partition, cut, truth, scores)
                if any(prior[k] != counts[k] for k in ('n', 'up', 'down', 'disagree')):
                    raise ValueError('inconsistent PREVENT band assignment')
            yield dict(task=task, arm=arm, seed=seed, panel=panel.partition, stratum=key, ages=f'{lo}-{hi}',
                       cut_percent=cut, side=side, target='' if broad else PROTOCOL['sampling']['per_side'],
                       shortfall='' if broad else PROTOCOL['sampling']['per_side']-len(truth), **counts)


def rate_bounds(task, arm, seed, errors, changes, multiplicity):
    limit = MARGINS[task]
    if not multiplicity or limit['status'] != 'established':
        return
    alpha = PROTOCOL['clinical']['alpha']/multiplicity
    n = len(errors)
    for k in RATES:
        if not limit[k]:
            continue
        if k == 'max_exceedance_rate':
            count = int((abs(errors) > float(limit['absolute_error_pp'])).sum())
        else:
            if sum(r['n'] for r in changes) != n:
                raise ValueError('incomplete directional denominator')
            count = sum(r[k.split('_')[1]] for r in changes)
        bound, allowed = upper_bound(count, n, alpha), float(limit[k])
        status = ('insufficient precision' if not n or upper_bound(0, n, alpha) > allowed else
                  'within' if bound <= allowed else 'not demonstrated')
        yield dict(task=task, arm=arm, seed=seed, limit=k, n=n, count=count, alpha=alpha,
                   upper=bound, allowed=allowed, status=status)


def weightings(roster):
    groups = defaultdict(list)
    for t in roster:
        groups[SPECS[t]['family_index']].append(t)
    return {'family': {t: 1/len(groups)/len(tasks) for tasks in groups.values() for t in tasks},
            'task': dict.fromkeys(roster, 1/len(roster))}


def estimate(values):
    return {name: sum(values[t]*w for t, w in weights.items()) for name, weights in weightings(values).items()}


def resamples(ids, seed, draws):
    """One reproducible sequence of profile blocks per eligibility stratum."""
    rng = np.random.default_rng(seed)

    def blocks(n):
        for start in range(0, draws, 32):
            stop = min(start+32, draws)
            yield slice(start, stop), rng.integers(n, size=(stop-start, n))

    for tasks in sampling.groups(ids).values():
        base = ids[tasks[0]]
        n = len(base)
        if not n or len(np.unique(base)) != n or any(not np.array_equal(base, ids[t]) for t in tasks):
            raise ValueError('bootstrap requires aligned, unique underlying IDs')
        yield tasks, blocks(n)


def bootstrap(values, ids, seed, draws):
    """Collapse paired fit differences first; resample the same IDs for related tasks."""
    if values.keys() != ids.keys() or any(np.shape(values[t]) != (len(ids[t]),) for t in ids):
        raise ValueError('bootstrap requires a value per profile')
    result = {t: np.empty(draws) for t in values}
    for tasks, indices in resamples(ids, seed, draws):
        for span, idx in indices:
            for t in tasks:
                result[t][span] = values[t][idx].mean(axis=1)
    return estimate(result) | result


def contrasts(errors, ids, settings):
    seeds = settings['fit_seeds']
    for arm in ('shared_update', 'shared_batch'):
        delta = {t: np.asarray([errors[t, seed, arm]-errors[t, seed, 'independent'] for seed in seeds]) for t in ids}
        individual = {t: values.mean(axis=1) for t, values in delta.items()}
        draws = bootstrap({t: values.mean(axis=0) for t, values in delta.items()}, ids,
                          settings['seeds']['bootstrap'], settings['draws'])
        for name, values in (estimate(individual) | individual).items():
            scope = dict(arm=arm, weight='individual' if name in ids else name, task=name if name in ids else '')
            for seed, value in zip(seeds, values, strict=True):
                yield dict(**scope, seed=seed, minus_independent_mae_pp=value,
                           minimum='', maximum='', conditional_low='', conditional_high='')
            low, high = np.quantile(draws[name], [.025, .975], method='linear')
            yield dict(**scope, seed='paired mean', minus_independent_mae_pp=values.mean(),
                       minimum=values.min(), maximum=values.max(), conditional_low=low, conditional_high=high)


def fidelity(panel, predicted, arm, seed, raw):
    truth, ids = panel.labels, panel.ids
    errors = predicted-truth
    if len(errors):
        summary = metrics(panel.task, arm, seed, truth, predicted)
        worst = int(np.argmax(abs(errors)))  # IDs increase with draw, including in enriched panels.
        row_id, signed = int(ids[worst]), float(errors[worst])
    else:
        summary = dict(task=panel.task, arm=arm, seed=seed, n=0, mean_signed_error_pp='', mae_pp='',
                       p95_pp='', p99_pp='', max_pp='')
        for c in (1, 5, 10):
            summary[f'count_ge_{c}pp'], summary[f'rate_ge_{c}pp'] = 0, ''
        row_id, signed = '', ''
    if panel.partition != 'broad':
        summary['ge_5pp_ci95_low'] = summary['ge_5pp_ci95_high'] = ''
    clipped = int((raw != predicted).sum())
    return summary | dict(panel=panel.partition, under=int((errors < 0).sum()), over=int((errors > 0).sum()),
                          equal=int((errors == 0).sum()), clipped=clipped, clip_rate=clipped/len(errors) if len(errors) else '',
                          worst_row_id=row_id, signed_worst_pp=signed)


def export(src, out):
    from .publication import export_tables
    export_tables(src, out)
