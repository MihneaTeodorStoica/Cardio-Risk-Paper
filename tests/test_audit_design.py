# SPDX-License-Identifier: MIT
from math import comb
import unittest
from unittest.mock import patch

import numpy as np

from experiments.audit import design, gates, report, sampling
from experiments.audit.registry import FIELDS, MARGINS, PROTOCOL, RATES, TASKS


def probability(n, k, p):
    return sum(comb(n, i)*p**i*(1-p)**(n-i) for i in range(k+1))


class Planning(unittest.TestCase):
    def test_precision_targets_apply_to_full_denominators_not_small_slices(self):
        grid = dict(max_mcse_pp=.5, max_wilson_half_width_pp=1.)
        full = design.broad_precision(10000, grid)
        self.assertTrue(full['meets_both'])
        self.assertEqual(full['worst_mcse_pp'], .5)
        self.assertFalse(design.broad_precision(9999, grid)['meets_both'])
        n = full['minimum_n_wilson_envelope']
        self.assertGreater(design.broad_precision(n-1, grid)['worst_wilson95_half_width_pp'], 1.)
        self.assertLessEqual(design.broad_precision(n, grid)['worst_wilson95_half_width_pp'], 1.)
        lo, hi = report._wilson(5000, 10000)
        self.assertAlmostEqual(full['worst_wilson95_half_width_pp'], 50*(hi-lo))
        self.assertFalse(design.broad_precision(3333, grid)['meets_both'])
        with self.assertRaises(ValueError):
            design.broad_precision(0, grid)

    def test_exact_capacity_including_zero_and_impossible_limits(self):
        alpha = .05/765
        tiny = design.capacity(10000, .0005, alpha)
        self.assertFalse(tiny['assessable'])
        self.assertIsNone(tiny['max_failures'])
        self.assertEqual(tiny['minimum_n_zero'], 19267)
        self.assertAlmostEqual(tiny['best_upper'], 1-alpha**.0001, places=14)
        self.assertTrue(design.capacity(10000, tiny['best_upper'], alpha)['assessable'])
        self.assertIsNone(design.capacity(12, 0, .05)['minimum_n_zero'])
        self.assertEqual(design.capacity(12, 1, .05)['max_failures'], 12)
        for k in (0, 1, 5, 11):
            bound = design.upper_bound(k, 12, .05)
            self.assertAlmostEqual(probability(12, k, bound), .05)
            self.assertEqual(design.capacity(12, bound, .05)['max_failures'], k)

    def test_power_checks_the_first_feasible_n_not_a_monotone_surrogate(self):
        p0, p1, alpha, goal = .3, .05, .05, .8
        brute = []
        for n in range(1, 45):
            k = max((i for i in range(n) if probability(n, i, p0) <= alpha), default=-1)
            brute.append(probability(n, k, p1))
        first = next(i+1 for i, p in enumerate(brute) if p >= goal)
        self.assertLess(brute[first], brute[first-1])
        self.assertEqual(design.minimum_n(p0, p1, alpha, goal), first)
        plan = design.power(10000, .001, .0005, 105, .8, .05)
        self.assertEqual(plan['max_failures'], 0)
        self.assertAlmostEqual(plan['power_one'], .9995**10000)
        self.assertEqual(plan['all_lower_if_identical'], 0.)
        self.assertEqual(plan['all_upper_if_identical'], plan['power_one'])
        impossible = design.power(10000, .0005, .00025, 105, .8, .05)
        self.assertEqual(impossible['power_one'], 0.)
        with self.assertRaises(ValueError):
            design.minimum_n(.01, .01, .05, goal)

    def test_supported_rates_only_and_uncertainty_is_not_proof_of_excess(self):
        task, other = 'PREVENT-ASCVD', 'Framingham-CVD-BMI'
        banded = dict(status='established', absolute_error_pp='1', max_exceedance_rate='.5',
                      max_up_rate='.01', max_down_rate='.8')
        plain = dict(banded, max_down_rate='', max_up_rate='')
        limits = {task: banded, other: plain}
        self.assertEqual(gates.multiplicity([task], limits), 0)
        self.assertEqual(gates.multiplicity(TASKS), 0)
        m = gates.multiplicity([task, other], limits)
        self.assertEqual(m, 60)
        rows = gates.resolution([task, other], limits)
        self.assertEqual([(r['task'], r['limit']) for r in rows], [(task, k) for k in RATES]+[(other, RATES[0])])
        self.assertTrue(all(r['alpha'] == .05/60 for r in rows))
        with patch.dict(MARGINS, limits):
            changes = [dict(n=10, up=0, down=0), dict(n=10, up=1, down=2)]
            errors = np.array([1., -1., 1.1, -2.]*5)
            results = list(report.rate_bounds(task, 'independent', 1, errors, changes, m))
            self.assertEqual([r['count'] for r in results], [10, 1, 2])
            self.assertEqual([r['status'] for r in results], ['not demonstrated', 'insufficient precision', 'within'])
            with self.assertRaisesRegex(ValueError, 'denominator'):
                list(report.rate_bounds(task, 'independent', 1, errors, changes[:1], m))

    def test_detection_and_near_fill_are_distinct(self):
        example = next(r for r in design.precision() if r['scenario'].startswith('executable') and r['hypothetical_rate'] == .0001)
        self.assertEqual(example['iid_n_for_95pct_detection'], 29956)
        self.assertAlmostEqual(example['iid_detection'], 1-.9999**10000)
        half = next(r for r in design.near_yield() if r['hypothetical_yield'] == .005)
        self.assertEqual(half['expected'], half['target_per_side'])
        self.assertAlmostEqual(half['probability_fill'], .505991872, places=7)
        self.assertGreater(half['yield_for_95pct_fill'], .005)

    def test_even_region_cycles_do_not_identify_sex(self):
        for t in ('SCORE2', 'SCORE2-Diabetes', 'SMART2', 'WHO-2019-lab'):
            cols = {'region': None}
            sampling.balance_manual(t, cols, 20)
            labels = FIELDS[t]['region']['labels']
            self.assertEqual(sum(cols['sex']), 10)
            self.assertEqual([labels[i] for i in cols['region']], (sorted(labels)*5)[:20])
            if len(labels) == 4:
                for r in range(4):
                    self.assertEqual({s for i, s in zip(cols['region'], cols['sex']) if i == r}, {0, 1})
        fixed = {'sex': [1]*20}
        sampling.balance_manual('Reynolds-Men', fixed, 20)
        self.assertEqual(fixed['sex'], [1]*20)
