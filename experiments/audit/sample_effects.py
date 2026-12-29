# SPDX-License-Identifier: MIT
"""Finite crossed design: one held-out broad panel, varied training samples and fits."""

from collections import defaultdict

import numpy as np

from . import baselines, report, sampling, structural
from .registry import PROTOCOL


def variation(x):
    """Rows are training streams; columns are paired fit seeds, or a single fixed fit."""
    samples, seeds = x.mean(axis=1), x.mean(axis=0)
    center = samples.mean()
    result = dict(mean_pp=center, sample_min_pp=samples.min(), sample_max_pp=samples.max(),
                  sample_sd_pp=samples.std(), seed_min_pp='', seed_max_pp='', seed_sd_pp='', interaction_rms_pp='')
    if len(seeds) > 1:
        interaction = x - samples[:, None] - seeds + center
        result.update(seed_min_pp=seeds.min(), seed_max_pp=seeds.max(), seed_sd_pp=seeds.std(),
                      interaction_rms_pp=np.sqrt(np.mean(interaction**2)))
    return result


class Crossed:
    def __init__(self, roster, settings, phase):
        self.phase, self.roster = phase, roster
        self.seeds = settings['fit_seeds']
        self.streams = sampling.training_streams(phase, settings)
        self.sizes = PROTOCOL['secondary']['curves'][phase]
        self.values = defaultdict(dict)
        self.training = []
        self.initial = {}

    def record(self, part, folder, primary, prefixes, regressions):
        def identity(n, row, directory):
            return dict(phase=self.phase, partition=part, sample_seed=self.streams[part], distinct_train=n,
                        directory=folder+directory, arm=row['arm'], seed=row.get('seed', ''),
                        network=row.get('network', row.get('task')), steps=row.get('steps', ''),
                        batch=row.get('batch', ''), per_task=row.get('per_task', ''),
                        parameters=row['parameters'], training_ns=row['training_ns'],
                        initial_sha256=row.get('initial_sha256', ''), design_sha256=row['design_sha256'],
                        weight_sha256=row['weight_sha256'], response=row.get('response', 'fraction'),
                        link_clipped=row.get('link_clipped', ''))

        for row in (*primary, *prefixes):
            n = int(row.get('distinct_train', self.sizes[-1]))
            if 'directory' in row and n == self.sizes[-1]:
                continue  # other partner subsets do not enter the crossed design
            key = int(row['seed'])
            if self.initial.setdefault(key, row['initial_sha256']) != row['initial_sha256']:
                raise ValueError('initial state differs across training samples')
            self.training.append(identity(n, row, row.get('directory', '') or '.'))
        for row in regressions:
            n = int(row['distinct_train'])
            self.training.append(identity(n, row, baselines.directory(n)))

    def observe(self, part, panel, curves):
        """Store only one scalar per actual fit, not pooled profile replicates."""
        for n in self.sizes:
            for (seed, arm), (_, shown) in curves[n].items():
                self.values[n, arm][part, panel.task, seed] = np.mean(abs(shown-panel.labels))

    def _arrays(self, n, arm):
        seeds = [''] if arm in baselines.PLAN['arms'] else self.seeds
        values = self.values[n, arm]
        individual = {t: np.asarray([[values[p, t, s] for s in seeds] for p in self.streams]) for t in self.roster}
        return individual | report.estimate(individual)

    def _comparisons(self):
        for n in self.sizes:
            arms = [*PROTOCOL['fit']['arms'], *baselines.PLAN['arms']]
            if n != self.sizes[-1]:
                arms.remove('shared_batch')
            matrices = {arm: self._arrays(n, arm) for arm in arms}
            for arm, scores in matrices.items():
                references = ['']
                if arm != 'independent':
                    references.append('independent')
                if arm in baselines.PLAN['arms']:
                    references.append('shared_update')
                    if n == self.sizes[-1]:
                        references.append('shared_batch')
                if arm in (structural.EQUATION, structural.SPLINE):
                    references.append('quadratic_ridge')
                for ref in references:
                    for key, x in scores.items():
                        meta = dict(phase=self.phase, distinct_train=n, arm=arm, reference_arm=ref,
                                    metric='delta_mae' if ref else 'mae',
                                    weight='individual' if key in self.roster else key,
                                    task=key if key in self.roster else '')
                        yield meta, x - matrices[ref][key] if ref else x

    def finish(self):
        grid, means, spread = [], [], []
        for meta, x in self._comparisons():
            fixed = meta['arm'] in baselines.PLAN['arms'] and meta['reference_arm'] not in PROTOCOL['fit']['arms']
            seeds = [''] if fixed else self.seeds
            spread.append(dict(**meta, samples=len(x), paired_seeds=0 if fixed else len(seeds), **variation(x)))
            for (part, seed), row in zip(self.streams.items(), x, strict=True):
                sample = dict(**meta, partition=part, sample_seed=seed)
                for fit, value in zip(seeds, row, strict=True):
                    grid.append(dict(**sample, seed=fit, value_pp=value))
                means.append(dict(**sample, seed='', marginal='sample', value_pp=row.mean()))
            if not fixed:
                for fit, value in zip(seeds, x.mean(axis=0), strict=True):
                    means.append(dict(**meta, partition='', sample_seed='', seed=fit, marginal='fit seed', value_pp=value))
        return {'sample-training': self.training, 'sample-grid': grid, 'sample-means': means,
                'sample-variation': spread}
