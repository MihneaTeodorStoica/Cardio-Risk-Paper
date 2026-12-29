# SPDX-License-Identifier: MIT
from itertools import product
import math
import unittest

from experiments.audit import chart_conflicts as charts, reconcile


class ChartConflicts(unittest.TestCase):
    def test_strict_regional_reversal_is_not_a_tie_or_a_row_permutation(self):
        grid, article = [], {}
        for sex, region in product(('male', 'female'), reconcile.REGIONS):
            for i in ((0, 1) if region == 'low' else (1, 0)):
                label = 5+i if region == 'low' else 10-i if region == 'high' and sex == 'female' else 12
                key = len(grid)
                grid.append((key, dict(region=region, sex=sex, age=50+i), label, {}))
                article[key] = 5+i
        rows = list(charts.order('SCORE2', grid, article))
        reversal, = [r for r in rows if r['reversed']]
        self.assertEqual((reversal['source'], reversal['sex'], reversal['first'], reversal['second']),
                         ('guideline', 'female', 'low', 'high'))
        self.assertEqual(reversal['reversed_cells'], '8:9/13:12')
        with self.assertRaisesRegex(ValueError, 'unpaired'):
            list(charts.order('SCORE2', grid[:-1], article))

    def test_rounding_can_create_a_tie_and_parity_matters(self):
        grid = [(0, {}, 48, {'source': 48.500012}), (1, {}, 50, {'source': 49.499998})]
        rows = {(r['intermediate_places'], r['final_rule']): r for r in charts.presentation('example', grid, {0: 48, 1: 50})}
        self.assertEqual(rows['direct', 'ROUND_HALF_EVEN']['article_misses'], 2)
        self.assertEqual(rows[3, 'ROUND_HALF_EVEN']['article_misses'], 0)
        self.assertEqual(rows[3, 'ROUND_HALF_UP']['article_misses'], 1)
        self.assertEqual(rows[5, 'ROUND_HALF_EVEN']['article_misses'], 1)

    def test_scale_extrema_switch_when_the_predictor_changes_sign(self):
        bounds = charts._bounds((-2,), (.1,), .5, .1, .1, .9, slope_half=.5, survival_half=.01,
                                center_half=.02, intercept_half=.03, scale_half=.04)
        values = []
        for beta, s, c, a, b in product((-.4, .6), (.49, .51), (.08, .12), (.07, .13), (.86, .94)):
            p = 1-s**math.exp(-2*beta-c)
            values.append(100*(1-math.exp(-math.exp(a+b*math.log(-math.log1p(-p))))))
        for actual, expected in zip(bounds, (min(values), max(values)), strict=True):
            self.assertAlmostEqual(actual, expected, places=12)
