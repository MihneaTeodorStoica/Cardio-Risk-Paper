# SPDX-License-Identifier: MIT
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
import tempfile
import unittest

import numpy as np

from experiments.audit import (adapters, age_bounds, baselines, bundle, controls, learners, learning,
                               report, sampling, tails)
from experiments.audit.registry import FIELDS, HERE, PROTOCOL, TASKS, read_csv, read_json

BASE, FULL, QRISK, SMART = ROSTER = PROTOCOL['smoke']['roster']


class Attribution(unittest.TestCase):
    def test_partner_sign_depends_on_context_and_direction(self):
        tasks = ('a', 'b', 'c')
        loss = {frozenset(k): np.array([[v]]) for k, v in
                {'a': 3., 'b': 1., 'ab': 2., 'ac': 1., 'bc': 2., 'abc': 4.}.items()}
        result = {(kind, partner, rest, swap): float(x[0, 0])
                  for kind, partner, rest, swap, x in learning.contributions('a', tasks, loss)}
        self.assertEqual(result['add', 'b', '', ''], -1.)
        self.assertEqual(result['add', 'b', 'c', ''], 3.)
        self.assertEqual(result['allocated', 'b', '', ''], 1.)
        self.assertEqual(result['allocated', 'c', '', ''], 0.)
        self.assertEqual(result['swap', 'b', '', 'c'], 1.)
        reverse = next(x for kind, p, rest, _, x in learning.contributions('b', tasks, loss)
                       if kind == 'add' and p == 'a' and not rest)
        self.assertEqual(reverse[0, 0], 1.)

    def test_every_profile_matches_exhaustive_orderings(self):
        # Equal weights on arbitrary subsets would overweight middle positions.
        rng = np.random.default_rng(954)
        target, *partners = ROSTER
        errors = {frozenset([target, *s]): rng.uniform(0, 100, (2, 5))
                  for n in range(4) for s in combinations(partners, n)}
        observed = {p: d for k, p, _, _, d in learning.contributions(target, ROSTER, errors) if k == 'allocated'}
        for p in partners:
            increments = []
            for order in permutations(partners):
                before = frozenset([target, *order[:order.index(p)]])
                increments.append(errors[before | {p}]-errors[before])
            np.testing.assert_allclose(observed[p], np.mean(increments, axis=0), atol=1e-12)
        np.testing.assert_allclose(sum(observed.values()), errors[frozenset(ROSTER)]-errors[frozenset([target])])

    def test_bootstrap_averages_fits_before_resampling_and_preserves_family(self):
        cfg = dict(fit_seeds=[911, 912], seeds=dict(bootstrap=813), draws=64)
        analysis = learning.Analysis([BASE, FULL], cfg, 'smoke')
        analysis.ids = {BASE: np.arange(6), FULL: np.arange(6)}
        values = np.array([-.5, 0., 1., 2., -2., 4.])
        for task, sign in ((BASE, 1), (FULL, -1)):
            paired = np.array([values+100., values-100.])*sign
            analysis._effect('interference', task, {}, paired)
        rows = [r for r in analysis.finish()['interference'] if r['seed'] == 'paired mean']
        expected = report.bootstrap({BASE: values, FULL: -values}, analysis.ids, 813, 64)
        for r in rows:
            self.assertEqual(r['n'], 6)
            self.assertAlmostEqual(r['increase_pp']-r['reduction_pp'], r['delta_mae_pp'])
            np.testing.assert_allclose([r['conditional_low'], r['conditional_high']],
                                       np.quantile(expected[r['task']], [.025, .975]))
        self.assertEqual(rows[0]['improved'], 2)
        self.assertEqual(rows[0]['worsened'], 3)
        self.assertAlmostEqual(rows[0]['conditional_high'], -rows[1]['conditional_low'], delta=1e-14)

    def test_nonmonotone_curves_do_not_count_an_isolated_win(self):
        sizes = [8, 16, 32, 64]
        self.assertEqual(learning.sustained(sizes, [1., 3., 2., 1.], 2.), 32)
        self.assertEqual(learning.sustained(sizes, [1., 1., 1., 3.], 2.), '')
        self.assertEqual(learning.sustained(sizes, [2.]*4, 2.), 8)


class FitDesign(unittest.TestCase):
    def test_subset_uses_fixed_width_and_prefix_ignores_the_suffix(self):
        cfg = dict(n=dict(train=512, broad=16, parity=6), epochs=2, fit_seeds=[956],
                   seeds=dict(train=926, parity=927, broad=928))
        seen = sampling.Seen()
        train, parity, broad = [{p.task: p for p in sampling.draw_partition(ROSTER, part, cfg, seen, small=True)}
                                for part in ('train', 'parity', 'broad')]
        active = (BASE, QRISK)
        groups = [tuple(ROSTER), active]
        params = learners.parameters(cfg) | dict(layout_roster=ROSTER, arms=['shared_update'])
        with tempfile.TemporaryDirectory() as tmp:
            def train_run(group, tag, prefix):
                spec = params | dict(prefix=prefix)
                folder = Path(tmp)/tag
                records = learners.fit({t: train[t].rows for t in group}, {t: train[t].labels for t in group},
                    956, folder, protocol=spec, roster=group, parity={t: parity[t].rows for t in group})
                bundle.write_csv(folder/'records.csv', records)
                model = learners.verify_fits(folder, 956, list(read_csv(folder/'records.csv')), train, parity,
                                             protocol=spec, roster=group)['shared_update']
                return records[0], model

            whole, _ = train_run(groups[0], 'all', 512)
            pair, full = train_run(groups[1], 'pair', 512)
            small, prefix = train_run(active, 'small', 256)
            self.assertEqual([r['batch'] for r in (whole, pair, small)], [1024, 512, 512])
            self.assertEqual({r['steps'] for r in (whole, pair, small)}, {4})
            self.assertEqual({r['per_task'] for r in (whole, pair, small)}, {1024})
            self.assertEqual(len({r['initial_sha256'] for r in (whole, pair, small)}), 1)
            self.assertEqual(full.layers[BASE][0][0].shape[0], len(learners.layout(tuple(ROSTER))[0]))
            with self.assertRaisesRegex(ValueError, 'not fitted'):
                full.predict(FULL, broad[FULL].rows)
            self.assertAlmostEqual(prefix.scaler(BASE)[0][0], np.mean([r[0] for r in train[BASE].rows[:256]]))
            train[BASE].rows[256:] = [train[BASE].rows[0]]*256
            train[QRISK].labels[256:] = 0.
            changed, replica = train_run(active, 'suffix', 256)
            self.assertEqual(changed['weight_sha256'], small['weight_sha256'])
            np.testing.assert_array_equal(replica(BASE, broad[BASE].rows), prefix(BASE, broad[BASE].rows))
            with self.assertRaisesRegex(ValueError, 'prefix'):
                train_run(active, 'uneven', 200)

    def test_curvature_alone_relaxes_the_common_second_difference(self):
        rows = [adapters.normalize(BASE, controls.control(BASE, sex) | dict(age=age))
                for sex in (0, 1) for age in (34, 52, 70)]
        scale = learners.scalers(BASE, rows)
        quadratic = baselines.matrix(BASE, rows, scale, 2)
        extended = baselines.matrix(BASE, rows, scale, 3)
        np.testing.assert_array_equal(extended[:, :-1], quadratic)
        # Each line has standardized ages -sqrt(1.5), 0 and sqrt(1.5).
        contrast = np.array([-1, 2, -1, 1, -2, 1]) @ extended
        np.testing.assert_allclose(contrast[:-1], 0, atol=1e-12)
        self.assertAlmostEqual(contrast[-1], 6.)
        self.assertNotIn('sex_curvature_ridge', baselines.arms('Reynolds-Men'))

    def test_polynomial_predictions_match_an_independent_augmented_solve(self):
        cfg = dict(n=dict(train=128, parity=12, broad=16), seeds=dict(train=941, parity=942, broad=943))
        seen = sampling.Seen()
        train, parity, broad = [{p.task: p for p in sampling.draw_partition([FULL], part, cfg, seen, small=True)}
                                for part in ('train', 'parity', 'broad')]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fitted = baselines.prepare(root, None, train, parity, [64, 128])
            for n in (64, 128):
                for name, degree in baselines.DEGREES.items():
                    model = fitted[FULL, n][name]
                    x = baselines.matrix(FULL, train[FULL].rows[:n], model.scaler, degree)
                    x = np.column_stack((np.ones(n), x))
                    penalty = np.eye(x.shape[1])*np.sqrt(n*baselines.PLAN['ridge'])
                    penalty[0, 0] = 0.
                    y = np.concatenate((train[FULL].labels[:n]/100, np.zeros(len(penalty))))
                    coef = np.linalg.lstsq(np.vstack((x, penalty)), y, rcond=None)[0]
                    test = baselines.matrix(FULL, broad[FULL].rows, model.scaler, degree)
                    raw, clipped = model.predict(FULL, broad[FULL].rows)
                    np.testing.assert_allclose(raw, 100*(test @ coef[1:]+coef[0]), atol=1e-8, rtol=0)
                    np.testing.assert_array_equal(clipped, np.clip(raw, 0, 100))
            pairs = baselines.products(FULL)
            names = learners.layout((FULL,))[0][1:]
            self.assertIn((0, 0), pairs)
            self.assertTrue(all(i == j or names[i][0] != names[j][0] for i, j in pairs))
            self.assertTrue(all(names[i][2] in ('integer', 'continuous') and names[i][-1] != 'missing'
                                for i, j in pairs if i == j))


class Extremes(unittest.TestCase):
    def test_clipping_changes_the_worst_id_and_age_grid_respects_duration(self):
        t = SMART
        base = controls.control(t)
        rows = [adapters.normalize(t, base | dict(age=age, years_since_diagnosis=20.)) for age in (55, 60)]
        truth = adapters.exact(t, rows)
        panel = sampling.Panel(t, 'broad', np.array([7, 9]), rows, truth, np.zeros(2), np.ones(2, bool), np.zeros(2))
        class Scorer:
            def predict(self, task, data):
                raw = np.array([-200. if r[0] == 55 else 100. for r in data])
                return raw, np.clip(raw, 0, 100)
        model = Scorer()
        scores = model.predict(t, rows)
        tables = defaultdict(list)
        tails.investigate(panel, {(971, 'test'): scores}, {(971, 'test'): model}, tables, 'smoke')
        a, b = tables['error-tails']
        self.assertEqual((a['broad_row_id'], b['broad_row_id']), (7, 9))
        self.assertAlmostEqual(a['clipping_gain_pp'], 200.)
        self.assertEqual(a['valid_ages'], 31)
        self.assertEqual({r['age'] for r in tables['age-sweeps']}, set(range(50, 81)))
        self.assertEqual(sum(r['observed'] for r in tables['age-sweeps']), 2)
        self.assertGreaterEqual(abs(b['age_signed_worst_pp']), abs(b['signed_worst_pp']))

    def test_zero_error_and_ties(self):
        truth = np.zeros(101)
        i, r = tails.extreme(np.arange(101)[::-1], truth, truth)
        self.assertEqual((i, r['top_n'], r['top_share']), (100, 2, ''))
        pred = truth.copy()
        pred[:3] = [-1., 2., 1.]
        i, r = tails.extreme(np.arange(101), truth, pred)
        self.assertEqual((i, r['top_share']), (1, .75))


class LowerBounds(unittest.TestCase):
    def test_an_affine_raw_score_may_be_non_affine_after_clipping(self):
        points = tuple(age_bounds.Point(str(i), x, Fraction(y)) for i, (x, y) in enumerate([(30, 0), (40, 0), (60, 20)]))
        low, raw, cap, _, weights = age_bounds.certificate(points)
        self.assertEqual((low, raw, cap), (0, Fraction(10, 3), 0))
        self.assertEqual(sum(map(abs, weights)), 1)
        self.assertEqual(sum(w*p.age for w, p in zip(weights, points)), 0)
        for line in (points, tuple(age_bounds.Point(p.case, p.age, 100-p.score) for p in points)):
            self.assertTrue(age_bounds.feasible([line], 1, 0, common=True, clipped=True))
            self.assertFalse(age_bounds.feasible([line], 1, 0, common=True, clipped=False))
            self.assertTrue(age_bounds.feasible([line], 1, raw, common=True, clipped=False))
            self.assertFalse(age_bounds.feasible([line], 1, raw-Fraction(1, 10**20), common=True, clipped=False))

    def test_separate_quadratics_need_not_share_curvature(self):
        def line(prefix, factor):
            return tuple(age_bounds.Point(prefix+str(x), x, Fraction(20+factor*(x-50)**2)) for x in (47, 49, 52, 53))
        first, second = line('a', 1), line('b', 3)
        self.assertEqual(age_bounds.certificate(first)[0], 0)
        self.assertEqual(age_bounds.certificate(second)[0], 0)
        for clipped in (False, True):
            self.assertTrue(age_bounds.feasible([first, second], 2, 0, common=False, clipped=clipped))
            self.assertFalse(age_bounds.feasible([first, second], 2, 0, common=True, clipped=clipped))
            # On these four ages (x-50)^2 ranges from 1 to 9, with identical
            # extreme endpoints. The two slopes cannot remove the 8-point range.
            self.assertTrue(age_bounds.feasible([first, second], 2, 4, common=True, clipped=clipped))
            self.assertFalse(age_bounds.feasible([first, second], 2, Fraction(399, 100), common=True, clipped=clipped))
        lower, _, _, points, weights = age_bounds.certificate(first[:3], second[:3])
        self.assertGreater(lower, 0)
        self.assertEqual(sum(p.age**2*w for p, w in zip(points, weights)), 0)
        for k in (0, 1):
            self.assertEqual(sum(p.age**k*w for p, w in zip(points[:3], weights[:3])), 0)

    def test_witnesses_are_exact_and_use_only_preexisting_controls(self):
        dev = HERE/'development'
        data = read_json(dev/'age-controls.json')
        self.assertEqual(data['comparisons_sha256'], PROTOCOL['secondary']['age_controls']['comparisons_sha256'])
        self.assertEqual(bundle.digest(dev/'comparisons.csv'), PROTOCOL['archived_answers']['ledger_sha256'])
        self.assertEqual([t['task'] for t in data['tasks']], list(TASKS))
        cases = {(t['task'], case): (age, Fraction(score)) for t in data['tasks'] for line in t['lines']
                 for case, age, score in line['points']}
        retained = {(r['task'], r['case']): Fraction(r['actual_pp'])
                    for r in read_csv(dev/'comparisons.csv')
                    if r['origin'] == 'constructed' and (r['task'], r['case']) in cases and r['actual_pp']}
        self.assertEqual(retained, {key: value for key, (_, value) in cases.items()})
        for row in read_csv(dev/'approximation-bounds.csv'):
            t = row['task']
            if not FIELDS[t]:
                self.assertEqual(row['lower_pp'], '')
                continue
            terms = [(case[0], *cases[t, case], Fraction(w)) for case, w in
                     zip(row['cases'].split(';'), row['weights'].split(';'), strict=True)]
            d = int(row['degree'])
            self.assertEqual(sum(abs(w) for _, _, _, w in terms), 1)
            for s in ('0', '1'):
                for power in range(d):
                    self.assertEqual(sum(x**power*w for sex, x, _, w in terms if sex == s), 0)
            self.assertEqual(sum(x**d*w for _, x, _, w in terms), 0)
            exact = min(sum(y*w for _, _, y, w in terms), min(y if w > 0 else 100-y for _, _, y, w in terms))
            self.assertEqual(Fraction(row['exact_lower_pp']), exact)
            self.assertTrue(0 <= exact-Fraction(row['lower_pp']) < Fraction(1, 10**9))
