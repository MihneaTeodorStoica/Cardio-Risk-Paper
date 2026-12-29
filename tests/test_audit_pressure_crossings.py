# SPDX-License-Identifier: MIT
from decimal import Decimal as D, localcontext
import unittest

from experiments.audit import pressure_crossings as crossings
from experiments.audit.enclosure import Interval, enclose


class PressureCrossings(unittest.TestCase):
    def test_original_chord_with_either_slope_and_uncertain_midpoint(self):
        with localcontext(prec=100):
            for b in (D('0.01'), D('-0.01')):
                # The reference switch sits at a dyadic bisection point.
                root = D('95.25')
                z = (-D('0.9').ln()).ln() - b * (root - 95)
                line = dict(curve='line', task='QRISK3', pivot=95,
                            z=[str(z - D('1e-75')), str(z + D('1e-75'))],
                            b=[str(b - D('1e-40')), str(b + D('1e-40'))])
                data = dict(curves=[line], plan=dict(sbp=[90, 200, 10]))
                run = dict(curve='line', cut_pp='10', display_pp='0', start='95', end='96', verdict='unresolved')
                row, = crossings.evaluate(data, [run])

                def exact(x):
                    return 100 * (1 - (-(z + b * (x - 95)).exp()).exp())

                left, right = exact(90), exact(100)
                switch = 90 + 10 * (10 - left) / (right - left)
                for field, value in [('reference_switch', root), ('chord_switch', switch),
                                     ('width', abs(root - switch))]:
                    lo, hi = (row[f'{field}_{edge}_mmHg'] for edge in ('lower', 'upper'))
                    self.assertLessEqual(lo, value)
                    self.assertGreaterEqual(hi, value)
                    self.assertLess(hi - lo, D('4e-18'))
                self.assertEqual((row['verdict'], row['direction']), ('disagreement', 'up'))
                x = row['witness_mmHg']
                self.assertTrue(min(root, switch) < x < max(root, switch))
                for field, value in [('reference', exact(x)), ('chord', left + (x - 90) * (right - left) / 10)]:
                    self.assertLessEqual(row[f'{field}_lower_pp'], value)
                    self.assertGreaterEqual(row[f'{field}_upper_pp'], value)
                self.assertLess(row['reference_upper_pp'], 10)
                self.assertGreater(row['chord_lower_pp'], 10)

    def test_closed_knot_half_up_and_endpoint_only_disagreement(self):
        for sign in (-1, 1):
            def score(x):
                return enclose(D('9.5') + sign * (x - 100) / 2)

            for start in (D(99), D(100)):
                left = D(90) if start == 99 else D(100)
                chord = crossings._chord(score, left, left + 10)
                row = crossings._resolve(score, chord, enclose(sign), start, D(10), D('9.5'))
                width = int((start == 100) == (sign == 1))
                self.assertEqual((row['width_lower_mmHg'], row['width_upper_mmHg']), (width, width))
                self.assertEqual((row['verdict'], row['direction']), ('disagreement', 'up'))
                self.assertEqual(row['witness_location'], 'interior' if width else 'endpoint')
                self.assertEqual(row['right_verdict' if start == 99 else 'left_verdict'], 'disagreement')
                if not width:
                    self.assertEqual(row['witness_mmHg'], 100)
                same = crossings._resolve(score, chord, enclose(sign), start, D('9.5'), D('9.5'))
                self.assertEqual(same['verdict'], 'agreement')

    def test_downward_change_and_ambiguity_within_a_cell(self):
        def reference(x):
            return enclose(10 + x - D('0.25'))

        def chord(x):
            return enclose(10 + x - D('0.75'))

        row = crossings._resolve(reference, chord, enclose(1), D(0), D(10), D(10))
        self.assertEqual((row['direction'], row['witness_mmHg']), ('down', D('0.5')))
        self.assertEqual((row['width_lower_mmHg'], row['width_upper_mmHg']), (D('0.5'), D('0.5')))

        def uncertain(x):
            return Interval(10 + x - D('0.3'), 10 + x - D('0.2'))

        with localcontext(prec=64):
            row = crossings._resolve(uncertain, reference, enclose(1), D(0), D(10), D(10))
        self.assertEqual(row['verdict'], 'unresolved')
        self.assertEqual(row['width_lower_mmHg'], 0)
        self.assertTrue(D('0.05') <= row['width_upper_mmHg'] < D('0.05000000000000001'))

    def test_flat_and_indeterminate_slopes_do_not_assume_a_crossing(self):
        for slope in (enclose(0), Interval(D('-0.1'), D('0.1'))):
            for p, verdict, width in [(enclose('9.95'), 'disagreement', (1, 1)),
                                      (enclose(10), 'agreement', (0, 0)),
                                      (Interval(D('9.94'), D('10.01')), 'unresolved', (0, 1))]:
                def score(x):
                    return p

                row = crossings._resolve(score, score, slope, D(90), D(10), D('9.95'))
                self.assertEqual(row['verdict'], verdict)
                self.assertEqual((row['width_lower_mmHg'], row['width_upper_mmHg']), width)
