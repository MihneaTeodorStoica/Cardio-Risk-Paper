# SPDX-License-Identifier: MIT
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import pairwise, product
import unittest

from experiments.audit import pressure_grids as grids
from experiments.audit.domain_bounds import Curve
from experiments.audit.enclosure import Interval, enclose


SCALE = 10**14


def exhaustive(caps, error):
    # List every partition and try successive positive chord counts on each
    # block. Do not use the dynamic program or its integer square root.
    n = len(caps)
    for cuts in product((False, True), repeat=n-1):
        edges = [0, *(i for i, keep in enumerate(cuts, 1) if keep), n]
        knots = 1
        for a, b in pairwise(edges):
            k = 1
            while max(caps[a:b])*(b-a)**2 > 8*error*k*k:
                k += 1
            knots += k
        yield knots


class PressureGrids(unittest.TestCase):
    def check_grid(self, row, kind, start, caps):
        last, knots, bound = start, 1, Fraction(0)
        for run in row[kind+'_blocks'].split(';'):
            a, b, k = map(int, run.split(':'))
            self.assertEqual(a, last)
            self.assertGreater(b, a)
            self.assertGreater(k, 0)
            last, knots = b, knots+k
            cap = max(caps[a-start:b-start])
            bound = max(bound, Fraction(cap*(b-a)**2, 8*k*k))
        self.assertEqual(last, start+len(caps))
        self.assertEqual(row[kind+'_knots'], knots)
        reported = Fraction(row[kind+'_upper_pp'])
        self.assertLessEqual(bound, reported)
        self.assertLess(reported-bound, Fraction(1, SCALE))
        self.assertLessEqual(reported, Fraction(row['error_pp']))

    def test_optimum_against_all_partitions_and_reconstructed_runs(self):
        for caps in ([1, 1, 1, 128, 128, 1, 1], [12, 1, 3, 7, 0, 9], [0, 0, 3, 3, 0]):
            budgets = [('common', D(e)) for e in ('1', '0.1', '0.07')]
            for row in grids._grids('line', 90, [m*SCALE for m in caps], budgets):
                counts = list(exhaustive(caps, row['error_pp']))
                self.assertEqual(row['uniform_knots'], counts[0])
                self.assertEqual(row['adaptive_knots'], min(counts))
                self.check_grid(row, 'uniform', 90, caps)
                self.check_grid(row, 'adaptive', 90, caps)

    def test_equality_flat_cells_and_tied_partitions(self):
        budgets = [('common', D(1)), ('common', D('0.99999999999999'))]
        exact, below = grids._grids('line', 90, [8*SCALE]*2, budgets)
        self.assertEqual(exact['adaptive_blocks'], '90:92:2')
        self.assertEqual(exact['adaptive_upper_pp'], 1)
        self.assertEqual((below['uniform_knots'], below['adaptive_knots']), (4, 4))
        for row in grids._grids('flat', 90, [0]*4, budgets):
            self.assertEqual((row['uniform_knots'], row['adaptive_knots']), (2, 2))
            self.assertEqual(row['adaptive_upper_pp'], 0)

    def test_curvature_peaks_inside_cell_and_uncertain_negative_slope(self):
        with localcontext() as ctx:
            ctx.prec = 70
            for sign in (-1, 1):
                h = (3+sign*D(5).sqrt())/2
                # The extremum occurs halfway through the cell, not at a knot.
                curve = Curve(enclose(h.ln()-D('.05')), enclose('.1'), 0, False)
                cap, = grids._cell_caps(curve, 0, 1)
                peak = abs(h*(1-h)*(-h).exp())
                self.assertLessEqual(peak, D(cap)/SCALE)
                self.assertLess(D(cap)/SCALE-peak, D('1e-14'))
            curve = Curve(Interval(D('-3'), D('-2')), Interval(D('-.2'), D('-.15')), 0, False)
            for x, cap in enumerate(grids._cell_caps(curve, -1, 2), -1):
                for z, b, offset in product((curve.z.lo, curve.z.hi), (curve.b.lo, curve.b.hi),
                                            (D(0), D('.5'), D(1))):
                    h = (z + b*(x+offset)).exp()
                    second = 100*(-h).exp()*(h*b*b-(h*b)**2)
                    self.assertLessEqual(abs(second), D(cap)/SCALE)

    def test_shared_grid_must_cover_opposite_ends_and_preserve_line_budgets(self):
        def line(name, b):
            return dict(curve=name, task='QRISK3', axis='sbp', scope='interior', pivot=145,
                        z=['-4', '-4'], b=[b, b])
        left, right = line('left', '-.04'), line('right', '.04')
        plan = dict(sbp=[90, 200, 10], errors_pp=['0.000001', '0.01', '0.1', '1'])
        data = dict(plan=plan, curves=[left, right, dict(task='other')])
        old = [dict(right, grid_upper_pp='0.1'), dict(left, grid_upper_pp='0.2')]
        rows = grids.evaluate(data, old)
        self.assertEqual([(r['curve'], r['error_pp']) for r in rows if r['budget'] == 'grid_upper_pp'],
                         [('left', D('.2')), ('right', D('.1'))])
        common = [r for r in rows if r['budget'] == 'common']
        self.assertCountEqual(((r['curve'], r['error_pp']) for r in common),
                              product(('left', 'right', 'shared'), map(D, plan['errors_pp'])))
        strict = {r['curve']: r for r in common if r['error_pp'] == D('0.000001')}
        self.assertGreater(strict['shared']['adaptive_knots'], strict['left']['adaptive_knots'])
        self.assertEqual(strict['shared']['uniform_knots'], strict['left']['uniform_knots'])
        # Both curves have h < (3-sqrt(5))/2 throughout. The largest h in
        # each cell is on the outer endpoint of the corresponding half.
        with localcontext() as ctx:
            ctx.prec = 70
            caps = []
            for x in range(90, 200):
                h = (D(-4)+D('.04')*max(145-x, x+1-145)).exp()
                m = D('.16')*h*(1-h)*(-h).exp()
                caps.append(Fraction(m.quantize(D('1e-14'), rounding='ROUND_CEILING')))
        for row in common:
            if row['curve'] == 'shared':
                self.check_grid(row, 'uniform', 90, caps)
                self.check_grid(row, 'adaptive', 90, caps)
        with self.assertRaisesRegex(ValueError, 'missing'):
            grids.evaluate(data, old[:1])
