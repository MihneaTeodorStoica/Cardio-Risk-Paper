# SPDX-License-Identifier: MIT
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from experiments.audit import adapters, baselines, controls, sample_effects, sampling, structural
from experiments.audit.registry import FIELDS, PROTOCOL, read_csv

BASE, FULL, QR, SMART = PROTOCOL['smoke']['roster']


def row(task, **changes):
    p = controls.control(task) | changes
    result = adapters.normalize(task, p)
    if result is None:
        raise ValueError(f'{task}: invalid test point')
    return result


class Structural(unittest.TestCase):
    def test_links_keep_zero_and_hundred_out_of_training_logarithms(self):
        y = np.array([0., 1e-10, .02, .5, .99, 1.])
        for task in (BASE, QR):
            target, _, count = structural.response(task, structural.EQUATION, y)
            self.assertEqual(count, 2)
            np.testing.assert_allclose(structural.inverse(task, structural.EQUATION, target),
                                       np.clip(y, 1e-12, 1-1e-12), atol=1e-16, rtol=1e-14)
            np.testing.assert_array_equal(structural.inverse(task, structural.EQUATION, np.array([-1000., 1000.])),
                                          [0., 1.])
        self.assertEqual((y[0], y[-1]), (0., 1.))

    def test_equation_branches_and_inactive_predictors(self):
        def terms(task, *changes):
            return structural.features(task, [row(task, **p) for p in changes], structural.EQUATION)
        for t in (BASE, FULL):
            a, b = terms(t, dict(bmi=22), dict(bmi=36))
            np.testing.assert_array_equal(a, b)
        a, b, d = terms('PCE-2013', dict(race=0), dict(race=2), dict(race=1))
        np.testing.assert_array_equal(a, b)
        self.assertFalse(np.array_equal(a, d))
        a, b = terms('MESA-CHD-CAC', dict(cac=0.), dict(cac=1.))
        self.assertAlmostEqual(np.linalg.norm(b-a), np.log(2))
        for task in structural.FRAMINGHAM:
            a, b, c = terms(task, dict(sbp=100.), dict(sbp=125.), dict(sbp=156.25))
            np.testing.assert_allclose(a+c, 2*b, atol=1e-14)
        for t in (SMART, QR):
            points = [dict(age=a, sbp=s) for a in (55, 60) for s in (110., 130.)]
            a, b, c, d = terms(t, *points)
            self.assertEqual(np.linalg.norm((a-b)-(c-d)) > 1e-10, t == QR)

    def test_missing_is_distinct_from_each_reference_value(self):
        for arm in (structural.EQUATION, structural.SPLINE):
            for k, reference in [('hba1c', 5.3), ('uacr', 1.), ('sdi', 1)]:
                values = [row(FULL, **{k: x}) for x in (None, reference)]
                a, b = structural.features(FULL, values, arm)
                self.assertTrue(np.isfinite(a).all() and np.isfinite(b).all())
                self.assertGreaterEqual(abs(a-b).max(), 1.)

    def test_spline_knots_use_bounds_not_the_evaluation_sample(self):
        f = FIELDS[BASE]['sbp']
        profiles = [row(BASE, sbp=f['low']+(f['high']-f['low'])*t) for t in (0., .25, .5, .75, 1.)]
        x = structural.features(BASE, profiles, structural.SPLINE)
        active = x[:, np.ptp(x, axis=0) > 0]
        z = np.arange(5)/4
        expected = np.column_stack((z, z**2, z**3, *[np.maximum(z-k, 0.)**3 for k in z[1:-1]]))
        np.testing.assert_allclose(active, expected, rtol=0, atol=1e-15)
        # Changing a flag must not change the pressure increment in an additive design.
        flag = [row(BASE, smoker=1, sbp=p[2]) for p in profiles]
        shifted = structural.features(BASE, flag, structural.SPLINE)
        np.testing.assert_array_equal(np.diff(shifted, axis=0), np.diff(x, axis=0))

    def test_prefix_only_and_augmented_solve_with_scoring_disabled(self):
        cfg = dict(n=dict(train=128, parity=9, broad=13), seeds=dict(train=619, parity=620, broad=621))
        seen = sampling.Seen()
        train, parity, broad = [{p.task: p for p in sampling.draw_partition([FULL, QR], part, cfg, seen, small=True)}
                                for part in ('train', 'parity', 'broad')]
        n = 64
        with tempfile.TemporaryDirectory() as tmp, patch.object(adapters, 'exact', side_effect=AssertionError), \
                patch.object(adapters, 'implementation', side_effect=AssertionError):
            out = Path(tmp)
            fitted = baselines.prepare(out, None, train, parity, [n])
            for t in train:
                for arm in (structural.EQUATION, structural.SPLINE):
                    model = fitted[t, n][arm]
                    train_x = structural.features(t, train[t].rows[:n], arm)
                    test_x = structural.features(t, broad[t].rows, arm)
                    mean = train_x.mean(0)
                    sd = np.where(np.ptp(train_x, axis=0) == 0., 1., train_x.std(0))
                    target = train[t].labels[:n]/100.
                    if arm == structural.EQUATION:
                        p = np.clip(target, 1e-12, 1-1e-12)
                        target = np.log(p/(1-p)) if t == FULL else np.log(-np.log1p(-p))
                    x = np.column_stack((np.ones(n), (train_x-mean)/sd))
                    penalty = np.eye(x.shape[1])*np.sqrt(n*baselines.PLAN['ridge'])
                    penalty[0, 0] = 0.
                    y = np.concatenate((target, np.zeros(len(penalty))))
                    beta = np.linalg.lstsq(np.vstack((x, penalty)), y, rcond=None)[0]
                    v = ((test_x-mean)/sd) @ beta[1:]+beta[0]
                    if arm == structural.EQUATION:
                        v = 1/(1+np.exp(-v)) if t == FULL else 1-np.exp(-np.exp(v))
                    raw, clipped = model.predict(t, broad[t].rows)
                    np.testing.assert_allclose(raw, 100*v, rtol=0, atol=1e-8)
                    np.testing.assert_array_equal(clipped, np.clip(raw, 0, 100))
                train[t].rows[n:] = [train[t].rows[0]]*n
                train[t].labels[n:] = 0.
            (out/'changed').mkdir()
            baselines.prepare(out/'changed', None, train, parity, [n])
            def digests(root):
                return [(r['design_sha256'], r['weight_sha256']) for r in read_csv(root/'baseline-training.csv')]
            self.assertEqual(digests(out), digests(out/'changed'))


class TrainingVariation(unittest.TestCase):
    def test_average_effect_can_mask_a_sample_by_seed_reversal(self):
        x = np.asarray([[0., 8.], [6., 2.]])
        stats = sample_effects.variation(x)
        self.assertEqual(stats['sample_sd_pp'], 0.)
        self.assertEqual(stats['seed_sd_pp'], 1.)
        self.assertEqual(stats['interaction_rms_pp'], 3.)
        fixed = sample_effects.variation(np.asarray([[2.], [4.]]))
        self.assertEqual(fixed['sample_sd_pp'], 1.)
        self.assertEqual((fixed['seed_sd_pp'], fixed['interaction_rms_pp']), ('', ''))
