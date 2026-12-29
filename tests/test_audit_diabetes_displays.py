# SPDX-License-Identifier: MIT
"""Scalar display boundaries only. No calculator inputs or calls."""

from decimal import Decimal as D
import unittest

from experiments.audit.diabetes_displays import _summary


class DisplayBoundaries(unittest.TestCase):
    def test_only_opposite_ties_at_different_scores_can_agree(self):
        claims = {'a': {D('1.1'): ['A']}, 'b': {D('2.0'): ['B']}}
        scores = {'a': {'printed': D('1.045')}, 'b': {'printed': D('2.045')}}
        result = _summary(claims, scores, 'printed')
        self.assertEqual(result['two_stage_slack_pp'], 0)
        self.assertEqual(result['min_open_misses'], 1)
        self.assertEqual(result['min_misses_with_ties'], 0)
        self.assertEqual(result['improving_tie_pp'], D('.005'))

    def test_same_score_cannot_break_the_same_tie_both_ways(self):
        claims = {'a': {D('1.0'): ['A', 'B'], D('1.1'): ['C']}}
        result = _summary(claims, {'a': {'printed': D('1.05')}}, 'printed')
        self.assertEqual(result['direct_slack_pp'], 0)
        self.assertEqual(result['min_misses_with_ties'], 1)
        self.assertEqual(result['order_margin_pp'], 0)
        self.assertEqual(result['upper_cases'], 'A/B')

    def test_independent_choices_cannot_bridge_separated_displays(self):
        claims = {'a': {D('1.0'): ['A'], D('1.3'): ['B']}}
        scores = {'a': {'printed': D('1.0'), 'source': D('1.01')}}
        result = _summary(claims, scores, 'any per claim')
        self.assertEqual(result['separate_threshold_gap_pp'], D('.09'))
        self.assertEqual(result['adjacent_margin_pp'], D('-.19'))
        self.assertEqual(result['open_missed_cases'], 'B')
        self.assertEqual(result['min_misses_with_ties'], 1)
