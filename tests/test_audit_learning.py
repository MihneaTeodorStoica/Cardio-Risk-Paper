# SPDX-License-Identifier: MIT
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from experiments.audit import adapters, benchmark, bundle, controls, learners, panels, report, sampling, versions
from experiments.audit.registry import FIELDS, PROTOCOL, ROOT, SPECS, read_csv

BASE, FULL, QRISK, SMART = ROSTER = PROTOCOL['smoke']['roster']


def settings():
    return dict(n=dict(train=256, broad=32, near=64, parity=8), epochs=2, fit_seeds=[911], draws=12,
                seeds=dict(train=811, broad=812, near=813, parity=814, timing=815, bootstrap=816),
                benchmark=dict(processes=1, warmups=1, rounds=3, workloads=[['named', 1], ['named', 32], ['mixed', 32]]))


class Paired(unittest.TestCase):
    def test_cohort_leakage_and_cluster_bootstrap(self):
        x = controls.control(BASE)
        y = controls.control(FULL) | x
        a, b = adapters.normalize(BASE, x), adapters.normalize(FULL, y)
        self.assertEqual(sampling.profile_key(BASE, a), sampling.profile_key(FULL, b))
        seen = sampling.Seen()
        self.assertTrue(seen.claim({BASE: a, FULL: b}))
        self.assertFalse(seen.claim({FULL: adapters.normalize(FULL, dict(y, uacr=3))}))
        v = np.arange(6.)
        ids = {BASE: v, FULL: v}
        draws = report.bootstrap({BASE: v, FULL: -v}, ids, 824, 200)
        for key in ('family', 'task'):
            np.testing.assert_array_equal(draws[key], np.zeros(200))
        np.testing.assert_array_equal(draws[BASE], -draws[FULL])
        self.assertGreater(draws[BASE].std(), 0.)
        with self.assertRaises(ValueError):
            report.bootstrap({BASE: v, FULL: -v}, ids | {FULL: v[::-1]}, 824, 12)
        self.assertEqual(report.estimate({BASE: 1, FULL: 3, QRISK: 8}), {'family': 5, 'task': 4})

    def test_equal_average_cannot_hide_opposite_task_contrasts(self):
        cfg = settings()
        ids = {BASE: np.arange(4), FULL: np.arange(4)}
        errors = {(t, 911, arm): np.full(4, 2. if arm == 'independent' else value)
                  for t, value in ((BASE, 1.), (FULL, 3.)) for arm in learners.ARMS}
        rows = {(r['arm'], r['weight'], r['task']): r for r in report.contrasts(errors, ids, cfg)
                if r['seed'] == 'paired mean'}
        for arm in ('shared_update', 'shared_batch'):
            self.assertEqual(rows[arm, 'family', '']['minus_independent_mae_pp'], 0.)
            self.assertEqual(rows[arm, 'individual', BASE]['conditional_high'], -1.)
            self.assertEqual(rows[arm, 'individual', FULL]['conditional_low'], 1.)

    def test_thresholds_signs_and_empty_slices(self):
        truth, predictions = np.array([4.99, 5., 10.]), np.array([5., 4.99, 10.])
        p = sampling.Panel(BASE, 'broad', np.arange(3), [(60,)]*3, truth, np.array([5., 5., 10.]),
                           np.ones(3, bool), np.zeros(3, np.uint8))
        result = report.fidelity(p, predictions, 'shared_update', 909, predictions)
        self.assertAlmostEqual(result['mean_signed_error_pp'], 0.)
        self.assertAlmostEqual(result['mae_pp'], .02/3)
        r = report.crossings(truth, predictions, [3, 5, 10], broad=True)
        self.assertEqual([r[k] for k in ('up', 'down', 'unchanged', 'hidden', 'created')], [1, 1, 1, 2, 0])
        r = report.crossings([4.94, 1.], [4.96, 11.], [3, 5, 10], broad=True)
        self.assertEqual((r['created'], r['retained_crossings'], r['up']), (1, 1, 1))
        for rule in PROTOCOL['bands'].values():
            for cut in rule['cuts']:
                self.assertEqual(report.crossings([cut-.01], [cut], rule['cuts'], broad=True)['up'], 1)
                self.assertEqual(report.crossings([cut], [cut-.01], rule['cuts'], broad=True)['down'], 1)
        p.partition = 'near'
        row = next(report.thresholds(p, predictions, 'shared_batch', 910, versions.round_vector(truth),
                                     versions.round_vector(predictions)))
        self.assertEqual((row['n'], row['rate'], row['ci95_low']), (0, '', ''))
        self.assertEqual(row['shortfall'], 500)
        self.assertGreater(report.upper_bound(0, 10000, .05), 0)
        self.assertAlmostEqual(report.upper_bound(1, 2, .05), np.sqrt(.95))
        self.assertEqual(report.upper_bound(2, 2, .05), 1.)
        self.assertIsNone(report.upper_bound(0, 0, .05))
        self.assertEqual(list(report.rate_bounds(BASE, 'independent', 910, truth, [], 0)), [])

    def test_ties_bounds_and_shortfall(self):
        risk = np.array([4., 4.75, 4.749, 5., 5.25, 5.251])
        age = np.full(len(risk), 40)
        assignment = sampling.assignments(BASE, age, risk)
        self.assertEqual(assignment[0], 3)
        self.assertEqual(sampling.selected(BASE, age, risk, assignment).tolist(), [False, True, False, True, True, False])
        ages = np.array([49, 50])
        self.assertEqual(list(sampling.assignments('SCORE2', ages, np.array([4., 4.]))), [2.5, 5.])
        with self.assertRaisesRegex(ValueError, 'shortfall'):
            panels.check_draws('train', np.array([0, 1], np.uint8), 2, True)

    def test_semantics_scaling_masks_and_clipping(self):
        tasks = ('MESA-CHD', FULL, QRISK, 'SCORE2', 'SMART2', 'WHO-2019-lab')
        names, _ = learners.layout(tasks)
        self.assertEqual(len([s for s in names if s[0] == 'family_history']), 2)
        task = FULL
        row = adapters.normalize(task, controls.control(task) | dict(hba1c=None))
        mu, sd = learners.scalers(task, [row, row])
        self.assertTrue((sd == 1.).all())
        self.assertEqual(mu[list(FIELDS[task]).index('hba1c')], 0.)
        x = learners.design(task, [row], tasks, (mu, sd))
        missing = [i for i, key in enumerate(names) if key[0] == 'hba1c' and key[-1] == 'missing']
        self.assertEqual(x[0, missing].sum(), 1)
        raw, clipped = learners._percent([-.1, .1, 1.1])
        np.testing.assert_allclose(raw, [-10., 10., 110.])
        np.testing.assert_array_equal(clipped, [0., 10., 100.])
        with self.assertRaisesRegex(ValueError, 'nonfinite raw'):
            learners._percent([np.inf])


class Optimization(unittest.TestCase):
    def test_equal_initialization_counter_parity_and_routes(self):
        cfg, seed = settings(), 911
        params = learners.parameters(cfg)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seen = sampling.Seen()
            data = {}
            for part in ('train', 'broad', 'parity'):
                data[part] = {p.task: p for p in sampling.draw_partition(ROSTER, part, cfg, seen, small=True)}
                for t, pan in data[part].items():
                    bundle.save(root / panels.path(t, part), **pan.arrays())
            train = data['train']
            directory = root / 'fits' / str(seed)
            records = learners.fit({t: p.rows for t, p in train.items()}, {t: p.labels for t, p in train.items()},
                    seed, directory, protocol=params, roster=ROSTER, parity={t: p.rows for t, p in data['parity'].items()})
            self.assertEqual([r['steps'] for r in records], [2, 2, 2, 2, 2, 8])
            self.assertEqual([r['batch'] for r in records], [256]*4 + [1024, 256])
            self.assertEqual([r['examples'] for r in records], [512]*4 + [2048, 2048])
            self.assertEqual({r['per_task'] for r in records}, {512})
            self.assertEqual(len({r['initial_sha256'] for r in records}), 1)
            bundle.write_csv(root / 'training.csv', records)
            observed = list(read_csv(root / 'training.csv'))
            models = learners.verify_fits(directory, seed, observed, train, data['parity'], protocol=params, roster=ROSTER)
            observed[-1]['steps'] = '2'
            with self.assertRaisesRegex(ValueError, 'exposures'):
                learners.verify_fits(directory, seed, observed, train, data['parity'], protocol=params, roster=ROSTER)
            for arm, model in models.items():
                self.assertTrue(all(x.dtype == np.dtype('<f8') for x in model.arrays.values()))
                row = data['broad'][BASE].rows[0]
                query = [adapters.request(BASE, row)]
                expected = adapters.route(query, model)
                # A fresh interpreter without the reference or fitting library must agree.
                code = f'''import sys
sys.modules['cvd_risk'] = sys.modules['sklearn'] = None
from pathlib import Path
from experiments.audit import adapters, learners
from experiments.audit.registry import PROTOCOL
score = learners.load(Path({str(directory / (arm+'.npz'))!r}), protocol=PROTOCOL['fit'], roster={ROSTER!r})
assert adapters.route({query!r}, score) == {expected!r}
'''
                subprocess.run([sys.executable, '-c', code], cwd=ROOT, check=True)
            benchmark.measure(root, ROSTER, cfg)
            timings = list(benchmark.summarize(root, ROSTER, cfg, infer=False))
            self.assertEqual(len(timings), 9)
            self.assertTrue(all(r['p50_ms'] > 0 and not r['minus_independent_low_ms'] for r in timings))
            self.assertEqual(len(list(benchmark.sizes(root, [seed]))), 4)
            self.assertEqual(benchmark.workloads(cfg, [QRISK, SMART]), [('mixed', 32)])
