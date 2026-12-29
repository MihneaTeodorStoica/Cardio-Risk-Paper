# SPDX-License-Identifier: MIT
"""Descriptive diagnostics of software, not subgroup safety or causal effects."""

from collections import defaultdict

import numpy as np

from . import adapters, controls, engines, gates, report, sampling, versions
from .registry import FIELDS, MARGINS, PROTOCOL, SPECS


def _groups(panel):
    fields = FIELDS[panel.task]
    values = np.asarray(panel.rows, float)
    age = values[:, 0].astype(int)
    for i, (name, f) in enumerate(fields.items()):
        if name in ('sex', 'region', 'country'):
            col = values[:, i]
            for k in np.unique(col):
                yield name, f['labels'][int(k)], col == k
        if name in SPECS[panel.task]['optional']:
            missing = np.isnan(values[:, i])
            yield name, 'missing', missing
            yield name, 'observed', ~missing
    for start in np.unique(age//10*10):
        yield 'age', f'{start}-{start+9}', (age >= start) & (age < start+10)
    strata = sampling.bands(panel.task) or [('descriptive', {'ages': [0, 100], 'cuts': [5, 10, 20]})]
    for name, rule in strata:
        lo, hi = rule['ages']
        bounds = [0, *rule['cuts'], 100]
        idx = np.searchsorted(rule['cuts'], panel.labels, side='right')
        for i, (a, b) in enumerate(zip(bounds, bounds[1:])):
            yield 'risk '+name, f'[{a},{b}' + (']' if b == 100 else ')'), (age >= lo) & (age <= hi) & (idx == i)


def subgroup_rows(panel, arm, seed, errors, groups, movement):
    for name, level, use in groups:
        sample = errors[use]
        yield dict(task=panel.task, panel='broad', arm=arm, seed=seed, variable=name, level=level,
                   n=len(sample), under=int((sample < 0).sum()), over=int((sample > 0).sum()),
                   signed_pp=sample.mean() if len(sample) else '', mae_pp=abs(sample).mean() if len(sample) else '',
                   maximum_pp=abs(sample).max() if len(sample) else '',
                   up=int((movement[use] > 0).sum()) if movement is not None else '',
                   down=int((movement[use] < 0).sum()) if movement is not None else '')


def neighbors(task, row):
    original = adapters.request(task, row)
    yield 'observed', row
    for (name, f), value in zip(FIELDS[task].items(), row, strict=True):
        kind = f['kind']
        if kind == 'category':
            options = range(len(f['labels']))
        elif kind == 'flag':
            options = [1-value]
        elif value is None:
            options = [controls.control(task)[name]]
        else:
            delta = 1 if kind == 'integer' else .01*(f['high']-f['low'])
            options = [value-delta, value+delta]
        for x in options:
            if x == value:
                continue
            changed = adapters.normalize(task, original | {name: x})
            if changed is not None:
                yield f'{name}={x}', changed


def figure_cells(panel, predictions):
    # Compare scores to cut + bin edge to avoid loss of equality after subtraction.
    edges = np.arange(-5, 6)/20
    for i, (low, high) in enumerate(zip(edges, edges[1:])):
        use = (panel.labels >= panel.cut+low) & ((panel.labels <= panel.cut+high) if i == 9 else
                                               (panel.labels < panel.cut+high))
        for arm, scores in predictions.items():
            errors = (scores-panel.labels)[use]
            q = np.quantile(errors, [.1, .5, .9], method='linear') if len(errors) else ('', '', '')
            yield dict(panel=panel.partition, arm=arm, low_pp=low, high_pp=high,
                       center_pp=(low+high)/2, n=len(errors), p10=q[0], median=q[1], p90=q[2])


def _movement(panel, pred):
    if not sampling.bands(panel.task):
        return None
    result = np.zeros(len(pred), dtype=int)
    age = np.asarray([r[0] for r in panel.rows])
    for _, rule in sampling.bands(panel.task):
        lo, hi = rule['ages']
        active = (age >= lo) & (age <= hi)
        result[active] = report.directions(panel.labels[active], pred[active], rule['cuts'])
    return result


def decomposition(panel, seed, arm, pred, official):
    # Rejections count against coverage; they have no numerical difference.
    good = ~np.isnan(official)
    attempted = len(official)
    impl = panel.labels
    if not good.all():
        official, impl, pred = official[good], impl[good], pred[good]
    delta = impl-official
    learned = pred-impl
    total = pred-official
    if not np.allclose(total, learned+delta, rtol=0, atol=1e-12):
        raise ValueError('incompatible paired decomposition')
    return dict(task=panel.task, panel=panel.partition, source=engines.NAMES[panel.task], seed=seed, arm=arm,
                attempted=attempted, n=len(pred), reference_rejected=attempted-len(pred),
                implementation_minus_developer_pp=delta.mean() if len(pred) else '',
                network_minus_implementation_pp=learned.mean() if len(pred) else '',
                network_minus_developer_pp=total.mean() if len(pred) else '',
                implementation_disagreements=int((abs(delta) > PROTOCOL['agreement']['tolerance_pp']).sum()),
                max_implementation_difference_pp=abs(delta).max() if len(pred) else '')


class Analysis:
    def __init__(self, roster, settings, phase):
        self.settings = settings
        self.tables = defaultdict(list)
        self.ids, self.errors, self.worst = {}, {}, {}
        self.m = gates.multiplicity(roster) if phase == 'run' else 0

    def compare(self, panel, outputs, official=None):
        t, truth = panel.task, panel.labels
        broad = panel.partition == 'broad'
        groups = list(_groups(panel)) if broad else []
        if broad:
            self.ids[t] = panel.ids
        rounded = versions.round_vector(truth)
        if t == PROTOCOL['primary_band']:
            figure = {'implementation': truth, 'rounded': rounded}
            for arm in ('independent', 'shared_update'):
                figure[arm] = np.mean([outputs[seed, arm][1] for seed in self.settings['fit_seeds']], axis=0)
            self.tables['figure'].extend(figure_cells(panel, figure))
        alternatives = {('', 'rounded'): (rounded, rounded)}
        if SPECS[t]['implementation'] == 'prevent':
            alt = versions.old_prevent(t, panel.rows, truth)
            alternatives['', 'pre_correction_sensitivity'] = (alt, alt)
        if official is not None:
            good = ~np.isnan(official)
            source = engines.NAMES[t]
            if good.all():
                alternatives['', source] = (official, official)
            else:
                matched = sampling.Panel(t, panel.partition, panel.ids[good], [panel.rows[i] for i in np.flatnonzero(good)],
                                         truth[good], panel.cut[good], panel.selected[good], panel.draws)
                paired = official[good]
                self.tables['fidelity'].append(report.fidelity(matched, paired, source, '', paired))
                if sampling.bands(t):
                    self.tables['thresholds'].extend(report.thresholds(matched, paired, source, '', rounded[good],
                                                                      versions.round_vector(paired)))
        for (seed, arm), (raw, prediction) in (alternatives | outputs).items():
            error = prediction-truth
            summary = report.fidelity(panel, prediction, arm, seed, raw)
            self.tables['fidelity'].append(summary)
            changes = []
            if sampling.bands(t):
                changes = list(report.thresholds(panel, prediction, arm, seed, rounded,
                                                 rounded if arm == 'rounded' else versions.round_vector(prediction)))
                self.tables['thresholds'].extend(changes)
            if seed == '':
                continue
            if official is not None:
                self.tables['decomposition'].append(decomposition(panel, seed, arm, prediction, official))
            if not broad:
                continue
            self.errors[t, seed, arm] = abs(error)
            self.tables['diagnostics'].extend(subgroup_rows(panel, arm, seed, error, groups, _movement(panel, prediction)))
            if self.m and MARGINS[t]['status'] == 'established':
                self.tables['bounds'].extend(report.rate_bounds(t, arm, seed, error, changes, self.m))
            if arm == 'shared_update':
                index = int(np.argmax(abs(error)))
                rank = (-abs(error[index]), seed, int(panel.ids[index]))
                if t not in self.worst or rank < self.worst[t][0]:
                    self.worst[t] = (rank, panel.rows[index])

    def investigate(self, models, reference):
        for task, ((_, seed, row_id), row) in self.worst.items():
            cases = list(neighbors(task, row))
            rows = [r for _, r in cases]
            truth = adapters.exact(task, rows)
            pred = models[seed]['shared_update'](task, rows)
            official = reference(task, 'neighbors', np.arange(len(rows)), rows)
            for i, (change, values) in enumerate(cases):
                accepted = official is not None and not np.isnan(official[i])
                self.tables['worst-cases'].append(dict(task=task, seed=seed, broad_row_id=row_id,
                    exploratory_change=change, inputs=gates.encoded(adapters.labelled(task, values)).decode().strip(),
                    units=gates.encoded(controls.units(task)).decode().strip(), implementation_pp=truth[i],
                    prediction_pp=pred[i], signed_pp=pred[i]-truth[i], developer_pp=official[i] if accepted else '',
                    developer_status='accepted' if accepted else 'rejected' if official is not None else 'not observed',
                    source=engines.NAMES[task] if official is not None else 'no approved executable for this profile'))

    def finish(self):
        self.tables['contrasts'].extend(report.contrasts(self.errors, self.ids, self.settings))
        if len(self.tables.get('bounds', ())) != self.m:
            raise ValueError('rate family differs from locked multiplicity')
        if self.m:
            grouped = defaultdict(list)
            for row in self.tables['bounds']:
                grouped[row['task']].append(row['status'])
            for task, status in grouped.items():
                outcome = ('insufficient precision' if 'insufficient precision' in status else
                           'not demonstrated' if 'not demonstrated' in status else 'within for every fitted seed and arm')
                self.tables['margin-summary'].append(dict(task=task, bounds=len(status), result=outcome))
        return self.tables
