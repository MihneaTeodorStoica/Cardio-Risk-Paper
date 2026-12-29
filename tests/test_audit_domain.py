# SPDX-License-Identifier: MIT
from decimal import Decimal as D, ROUND_HALF_UP, localcontext
from itertools import product
import unittest

from experiments.audit import cutoffs, domain_bounds as bounds
from experiments.audit.enclosure import Interval, enclose


class ContinuousBounds(unittest.TestCase):
    def test_derivatives_by_independent_hazard_chain_rule(self):
        with localcontext() as ctx:
            ctx.prec = 70
            for logs, b, pivot in [(True, D('-0.93263'), 60), (True, D('2.81'), 145),
                                   (False, D('0.013'), 145), (False, D('-0.005'), 145)]:
                curve = bounds.Curve(Interval(D('-1.7'), D('0.5')), enclose(b), pivot, logs)
                x = Interval(D(pivot-4), D(pivot+4))
                derivatives = curve.derivatives(x)
                for base, point in product(map(D, ['-1.7', '-0.3', '0.5']), (x.lo, D(pivot), x.hi)):
                    h = (base + b*((point/pivot).ln() if logs else point-pivot)).exp()
                    h1, h2, h3, h4 = [h*b**j for j in range(1, 5)]
                    if logs:
                        h1 = h*b/point
                        h2 = h1*(b-1)/point
                        h3 = h2*(b-2)/point
                        h4 = h3*(b-3)/point
                    exact = (h2-h1**2, h3-3*h2*h1+h1**3,
                             h4-4*h3*h1-3*h2**2+6*h2*h1**2-h1**4)
                    for interval, derivative in zip(derivatives, exact, strict=True):
                        value = 100*(-h).exp()*derivative
                        self.assertLessEqual(interval.lo, value)
                        self.assertGreaterEqual(interval.hi, value)
                    p = 100*(1-(-h).exp())
                    self.assertLessEqual(curve.score(x).lo, p)
                    self.assertGreaterEqual(curve.score(x).hi, p)

    def test_global_intercept_independent_cap_at_both_critical_points(self):
        with localcontext() as ctx:
            ctx.prec = 65
            for sign in (-1, 1):
                h = (3+sign*D(5).sqrt())/2
                self.assertLess(3*h*abs(1-h)*(-h).exp(), 1)

    def test_strict_knots_exact_roots_shared_endpoints_and_clipping(self):
        def slab(i, m, floor=8):
            return bounds.Slab(i, i+2, Interval(D(floor), D(90)), enclose(m), enclose(0), enclose(0))
        grid = [slab(0, 4), slab(2, 4), slab(4, -16), slab(6, 16, 1)]
        # At e=1 the first two cells jointly require two pieces. The third
        # needs two more on its own. At the fourth the clipping cap binds.
        r = bounds.regions(grid, D(1))
        self.assertEqual((r['necessary_pieces'], r['sufficient_chords']), (3, 10))
        self.assertEqual(r['open_blocks'], '0:4:1;4:6:1')
        self.assertEqual(bounds.regions(grid[:1], D('0.99999999999999'))['necessary_pieces'], 2)
        self.assertEqual(bounds.regions(grid[:1], D(1))['necessary_pieces'], 1)
        flat = slab(0, 0)
        self.assertEqual(bounds.regions([flat], D('.01'))['sufficient_chords'], 1)
        self.assertEqual(slab(0, 4).forced(1), 1)
        self.assertEqual(slab(0, 4, 0).forced(1), 0)
        self.assertEqual(slab(0, 4).record()['chord_middle_lower_pp'], D('1.5'))

    def test_guard_accounts_for_raw_equality_and_both_rounding_ties(self):
        for c, step, e in product(map(D, ['5', '7.5', '10']), map(D, ['0', '.1', '1']),
                                  map(D, ['.000001', '.05', '.1', '1'])):
            left, right = cutoffs.guard(c, step, e)
            small = D('1e-10')
            for edge in (left, right, c):
                for p in (edge-small, edge, edge+small):
                    def shown(x):
                        return x.quantize(step, rounding=ROUND_HALF_UP) if step else x
                    agree = all((p >= c) == (shown(y) >= c) for y in (p-e, p+e))
                    self.assertEqual(agree, p < left or p >= right)
        self.assertEqual(cutoffs.guard(D(10), D(1), D('.1')), (D('9.4'), D(10)))
        self.assertEqual(cutoffs.guard(D(10), D(0), D('.1')), (D('9.9'), D('10.1')))
