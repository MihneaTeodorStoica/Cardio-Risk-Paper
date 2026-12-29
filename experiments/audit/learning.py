# SPDX-License-Identifier: MIT
"""Secondary broad-panel contrasts. No ranking or selection of fitted models."""

from collections import defaultdict
from itertools import combinations
from math import comb

import numpy as np

from . import baselines, report
from .registry import PROTOCOL, TASKS

CURVE_ARMS = ('independent', 'shared_update')


def grids(roster, sizes, *, subsets=True):
    """Singletons and the full set already exist at full size. Fit each other set once."""
    for n in sizes[:-1]:
        yield f'secondary/prefix-{n}', n, tuple(roster), CURVE_ARMS
    if not subsets:
        return
    for k in range(2, len(roster)):
        for group in combinations(roster, k):
            tag = '-'.join(str(TASKS.index(t)) for t in group)
            yield 'secondary/subset-'+tag, sizes[-1], group, ('shared_update',)


def workload(roster):
    k = len(roster)
    cfg = PROTOCOL['run']
    sizes = PROTOCOL['secondary']['curves']['run']
    samples = 1+len(PROTOCOL['secondary']['samples']['run'])
    return dict(distinct_training_rows=sizes, target_updates=cfg['epochs']*sizes[-1]//PROTOCOL['fit']['batch'],
                task_subsets_per_seed=2**k-1, extra_subset_networks_per_seed=2**k-2-k,
                extra_prefix_networks_per_seed=(k+1)*(len(sizes)-1),
                directed_partner_pairs=k*(k-1), training_samples=samples,
                extra_sample_networks_per_seed=(samples-1)*((k+1)*len(sizes)+1),
                deterministic_fits=samples*len(sizes)*sum(len(baselines.arms(t)) for t in roster))


def contributions(target, roster, errors):
    """Errors are seed × profile absolute errors for each set containing the target."""
    alone = frozenset([target])
    others = [t for t in roster if t != target]
    total = np.zeros_like(errors[alone], dtype=float)
    for partner in others:
        rest = [t for t in others if t != partner]
        allocation = np.zeros_like(total)
        for k in range(len(others)):
            # In a uniform ordering of partners, position is uniform. Given that
            # position, each preceding set of the appropriate size is equiprobable.
            weight = 1 / (len(others)*comb(len(rest), k))
            for context in combinations(rest, k):
                before = alone.union(context)
                increment = errors[before | {partner}] - errors[before]
                allocation += weight*increment
                yield 'add', partner, ';'.join(context), '', increment
        total += allocation
        yield 'allocated', partner, '', '', allocation
    if not np.allclose(total, errors[frozenset(roster)] - errors[alone], rtol=0, atol=1e-10):
        raise ValueError(f'{target}: partner contributions do not recover the joint error change')
    for a, b in combinations(others, 2):
        yield 'swap', a, '', b, errors[alone | {a}] - errors[alone | {b}]


def sustained(sizes, means, benchmark):
    """The tested grid can be nonmonotone. An isolated early win does not suffice."""
    result = ''
    for n, value in reversed(list(zip(sizes, means, strict=True))):
        if value > benchmark:
            break
        result = n
    return result


def _effects(delta, seeds):
    means = delta.mean(axis=1)
    for seed, row in [*zip(seeds, delta, strict=True), ('paired mean', delta.mean(axis=0))]:
        improved = row < 0
        worse = row > 0
        yield dict(seed=seed, n=len(row), delta_mae_pp=row.mean(), improved=int(improved.sum()),
                   worsened=int(worse.sum()), equal=int((row == 0).sum()),
                   reduction_pp=-row[improved].sum()/len(row), increase_pp=row[worse].sum()/len(row),
                   seed_min_pp=means.min() if seed == 'paired mean' else '',
                   seed_max_pp=means.max() if seed == 'paired mean' else '',
                   conditional_low='', conditional_high='')


class Analysis:
    def __init__(self, roster, settings, phase):
        self.roster, self.settings, self.phase = roster, settings, phase
        self.sizes = PROTOCOL['secondary']['curves'][phase]
        self.seeds = settings['fit_seeds']
        self.tables, self.pending, self.ids = defaultdict(list), defaultdict(list), {}

    def _effect(self, table, task, details, delta):
        for stats in _effects(delta, self.seeds):
            record = dict(phase=self.phase, task=task, **details, **stats)
            self.tables[table].append(record)
        # Only the fit-averaged per-profile difference enters resampling.
        self.pending[task].append((record, delta.mean(axis=0)))

    def _curves(self, panel, scores):
        t = panel.task
        conventional = baselines.arms(t)
        errors, means = {}, defaultdict(list)
        for n in self.sizes:
            for arm in (*CURVE_ARMS, *conventional):
                per_fit = []
                for seed in self.seeds if arm in CURVE_ARMS else ['']:
                    raw, clipped = scores[n][seed, arm]
                    per_fit.append(abs(clipped-panel.labels))
                    metrics = report.fidelity(panel, clipped, arm, seed, raw)
                    self.tables['learning-curves'].append(dict(phase=self.phase, distinct_train=n, **metrics,
                        raw_mae_pp=abs(raw-panel.labels).mean(), raw_max_pp=abs(raw-panel.labels).max()))
                errors[n, arm] = np.asarray(per_fit)
                means[arm].append(errors[n, arm].mean())
        full = self.sizes[-1]
        benchmark = means['independent'][-1]
        for arm, curve in means.items():
            self.tables['learning-efficiency'].append(dict(phase=self.phase, task=t, arm=arm,
                full_train=full, reference_independent_mae_pp=benchmark, full_mae_pp=curve[-1],
                first_sustained_n=sustained(self.sizes, curve, benchmark)))
        for i, n in enumerate(self.sizes):
            for arm in means:
                current = errors[n, arm]
                tests = []
                if arm != 'independent':
                    tests.append(('versus independent', n, 'independent'))
                if arm in conventional:
                    tests.append(('versus shared', n, 'shared_update'))
                    if arm not in baselines.DEGREES:
                        tests.append(('versus quadratic', n, 'quadratic_ridge'))
                    elif arm != 'linear_ridge':
                        tests.append(('added terms', n, conventional[conventional.index(arm)-1]))
                if n != full:
                    tests.append(('versus full independent', full, 'independent'))
                if i:
                    tests.append(('versus preceding size', self.sizes[i-1], arm))
                for contrast, ref_n, ref_arm in tests:
                    delta = current - errors[ref_n, ref_arm]
                    tag = dict(arm=arm, distinct_train=n, comparison=contrast, reference_arm=ref_arm,
                               reference_train=ref_n)
                    if arm in conventional and ref_arm in conventional:
                        # One deterministic difference. Never give it artificial seed variation.
                        record = dict(phase=self.phase, task=t, **tag, **next(_effects(delta, [''])))
                        self.tables['learning-effects'].append(record)
                        self.pending[t].append((record, delta[0]))
                    else:
                        self._effect('learning-effects', t, tag, delta)
        return {frozenset([t]): errors[full, 'independent'],
                frozenset(self.roster): errors[full, 'shared_update']}

    def compare(self, panel, scores, subsets):
        t = panel.task
        self.ids[t] = panel.ids
        errors = self._curves(panel, scores)
        for members, predictions in subsets.items():
            errors[frozenset(members)] = np.asarray([
                abs(predictions[s, 'shared_update'][1]-panel.labels) for s in self.seeds])
        for kind, partner, context, alternative, change in contributions(t, self.roster, errors):
            tag = dict(effect=kind, partner=partner, other_partners=context, instead_of=alternative)
            self._effect('interference', t, tag, change)

    def finish(self):
        # Counts, not independent samples for each effect: one profile draw
        # applies to all sizes, partners, methods, fits and related variants.
        draws = self.settings['draws']
        for tasks, indices in report.resamples(self.ids, self.settings['seeds']['bootstrap'], draws):
            pending = [item for t in tasks for item in self.pending[t]]
            values = np.column_stack([v for _, v in pending])
            n = len(values)
            sampled = np.empty((draws, len(pending)))
            for span, idx in indices:
                counts = np.asarray([np.bincount(row, minlength=n) for row in idx], dtype=float)
                sampled[span] = (counts @ values) / n
            limits = np.quantile(sampled, [.025, .975], axis=0, method='linear')
            for (record, _), (lo, hi) in zip(pending, limits.T, strict=True):
                record.update(conditional_low=lo, conditional_high=hi)
        return self.tables
