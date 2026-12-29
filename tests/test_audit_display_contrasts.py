# SPDX-License-Identifier: MIT
from decimal import Decimal as D
from itertools import product
import unittest

from experiments.audit import display_contrasts as contrasts
from experiments.audit.enclosure import enclose
from experiments.audit.fingerprint_models import Equation


def _line(points):
    # Abstract log-hazard windows, not calculator inputs or additional displays.
    windows = [contrasts._Window(str(i), {'x': enclose(x)}, enclose(lo), enclose(hi))
               for i, (x, lo, hi) in enumerate(points)]
    return contrasts._summary('line', 'geometry', 'nearest', windows, Equation({'x': D(0)}, D('.9')))


class DisplayContrasts(unittest.TestCase):
    def test_only_the_predictor_difference_can_bridge_the_gap(self):
        result = _line([(100, 0, 1), (101, 2, 3)])
        self.assertEqual(result['smallest_excess_log_hazard'], D('.5'))
        self.assertEqual(result['box_status'], 'excluded by pair')
        tied = _line([(100, 0, 1), (100, 1, 2)])
        self.assertEqual(tied['box_status'], 'indeterminate')
        self.assertEqual(tied['witness_log_hazard_offset'], '')

    def test_separate_pair_witnesses_need_not_agree(self):
        points = [(0, 0, '.1'), (1, '.3', '.4'), (2, 0, '.1')]
        impossible = _line(points)
        self.assertEqual(impossible['excluded_pairs'], 0)
        self.assertEqual(impossible['box_status'], 'indeterminate')
        points[2] = (2, '.6', '.7')
        possible = _line(points)
        for x, lo, hi in points:
            value = possible['witness_log_hazard_offset'] + x*possible['witness_slope_change']
            self.assertTrue(D(lo) < value < D(hi))

    def test_parental_projection_can_be_widest_at_an_interior_knot(self):
        windows = []
        for x, h in product((0, 1), repeat=2):
            terms = {'hscrp': enclose(x), 'parental_history': enclose(h)}
            low = enclose(2*x+3*h)
            windows.append(contrasts._Window(f'{x}:{h}', terms, low, low+1))
        # At either endpoint of the first projection the second collapses to 3.
        bounds = contrasts._women(windows, {'hscrp': 0, 'parental_history': 0})
        self.assertEqual(bounds, (1, 3, 2, 4))
