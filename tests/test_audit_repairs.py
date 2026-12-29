# SPDX-License-Identifier: MIT
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import nextafter
import unittest

from experiments.audit import adapters, rank_sets, repair_banks, repair_check, sampling


def rank(vectors):
    # Independent row reduction, not the selector's line/plane representation.
    basis = {}
    for vector in vectors:
        v = list(map(Fraction, vector))
        for i in range(len(v)):
            x = v[i]
            if x and i not in basis:
                basis[i] = [a/x for a in v]
                break
            if x:
                v = [a-x*b for a, b in zip(v, basis[i])]
    return len(basis)


class RankAndCoverage(unittest.TestCase):
    def test_exact_ties_match_direct_subsets_with_shared_and_mandatory_partners(self):
        def row(name, sex, x, y, token, bound='', base='', only=False):
            return dict(call=name, sex=sex, flags_units=token, boundary=bound, requires=base,
                        check='partner only' if only else 'numeric', direction=(x, y, x*y))
        f, m = 'female', 'male'
        calls = [row('a', f, 1, 0, 'off;mg', 'low'), row('b', f, 1, 0, 'off;mmol', 'low', 'a'),
                 row('c', f, 1, 0, 'off;other', 'low', 'a'), row('d', f, 0, -1, 'on;mg', 'high'),
                 row('e', f, -1, 1, 'on;mg'), row('g', m, 0, 0, 'off;mg', only=True),
                 row('h', m, 0, 0, 'off;mmol', base='g'), row('i', m, 1, 1, 'on;mg', 'low'),
                 row('j', m, 1, 1, 'on;mg', 'low'), row('k', m, 0, 1, 'off;mg')]
        labels = {r['call']: 1 << (i % 3) for i, r in enumerate(calls)}
        labeled = rank_sets.distribution(calls, (4, 5), labels)
        blind = rank_sets.distribution(calls[::-1], (4, 5))
        for b in (4, 5):
            direct = defaultdict(Counter)
            for group in combinations(calls, b):
                ids = {r['call'] for r in group}
                if any(r['requires'] and r['requires'] not in ids for r in group) or ('g' in ids) != ('h' in ids):
                    continue
                c, edge = [len({(r['sex'], v) for r in group for v in r[field].split(';') if v})
                           for field in ('flags_units', 'boundary')]
                n = sum(rank(r['direction'] for r in group if r['sex'] == sex) for sex in (f, m))
                mask = 0
                for key in ids:
                    mask |= labels[key]
                direct[c, n, edge][mask] += 1
            self.assertEqual(labeled[b], direct)
            self.assertEqual({k: v.total() for k, v in direct.items()}, {k: v[0] for k, v in blind[b].items()})
            cmax, rmax, _ = map(max, zip(*direct))
            def objective(key):
                ratios = Fraction(key[0], cmax), Fraction(key[1], rmax)
                return min(ratios), sum(ratios)
            best = max(map(objective, direct))
            winners = [k for k in sorted(direct) if objective(k) == best]
            self.assertEqual(list(rank_sets.families(blind[b]))[-1][2], winners)

    def test_decimal_directions_dependence_and_zero_maxima(self):
        center = {'age': 50, 'sbp': 120}
        u = rank_sets.direction(50.1, 120.2, center)
        self.assertEqual(u, (5, 10, 1))
        self.assertEqual(rank_sets.direction(50, 120, center), ())
        self.assertEqual(rank_sets.direction(None, 135, center), ())
        space = (0,)
        for age, sbp in [(49, 120), (51, 120), (50, 140), (50, 100)]:
            space = rank_sets._extend(space, rank_sets.direction(age, sbp, center))
        self.assertEqual(space[0], 2)
        self.assertEqual(rank_sets._extend(space, u)[0], 3)
        for table, best in [({(0, 0, 0), (0, 2, 0)}, [(0, 2, 0)]),
                            ({(1, 0, 0), (3, 0, 0)}, [(3, 0, 0)]),
                            ({(0, 0, 0), (0, 0, 1)}, [(0, 0, 0), (0, 0, 1)])]:
            self.assertEqual(list(rank_sets.families(table))[-1][2], best)

    def test_corners_are_reserved_and_absent_api_fields_do_not_buy_coverage(self):
        seen = sampling.Seen()
        banks, examples = repair_banks.build_banks(seen)
        for name, bank in banks.items():
            t = bank['task']
            for call in bank['calls']:
                p = bank['requests'][call['call']]
                row = adapters.normalize(t, adapters.entered(t, p, bank['units']))
                self.assertIn(sampling.profile_key(t, row), seen.shared[sampling.stratum(t)])
                for field in bank['omitted']:
                    self.assertNotIn(field+':', call['flags_units']+call['boundary'])
                if name == 'qrisk' and p['sex'] == 'female':
                    self.assertFalse(p['erectile_dysfunction'])
                if name == 'pce' and ':corner:1:' in call['call']:
                    self.assertEqual(p['race'], 'african_american')
        self.assertNotIn(examples['age-gap'][0], banks['regions']['requests'].values())
        self.assertNotIn(examples['heart-failure'][0], banks['hf']['requests'].values())
        self.assertEqual({p['age'] for p in banks['low']['requests'].values()}, {40, 41, 54, 68, 69})


class PairedAlarms(unittest.TestCase):
    def test_prefixes_include_misses_and_weight_each_tied_set_equally(self):
        for b in (4, 5):
            sets = [[False]*b, [True]+[False]*(b-1), [True]*2+[False]*(b-2), [True]*b]
            stats, prefix = repair_check.first_alarm(Counter(map(sum, sets)), b)
            observed = [next((i for i, hit in enumerate(order, 1) if hit), None)
                        for group in sets for order in permutations(group)]
            detected = [i for i in observed if i is not None]
            self.assertEqual(Fraction(stats['mean_calls']), Fraction(sum(i or b for i in observed), len(observed)))
            self.assertEqual(Fraction(stats['first_if_detected']), Fraction(sum(detected), len(detected)))
            for k, numerator, denominator in prefix:
                self.assertEqual(Fraction(numerator, denominator), Fraction(sum(i <= k for i in detected), len(observed)))
            silence, _ = repair_check.first_alarm(Counter({0: 42}), b)
            self.assertEqual((silence['mean_calls'], silence['first_if_detected'], silence['detection']), (str(b), '', '0'))

    def test_exact_tolerance_directions_and_refusals(self):
        numeric = {'field': 'score'}
        tol = repair_check.TOL
        for x, y, expected in [(0, tol, 'same'), (0, nextafter(tol, 1), 'up'), (1, 0, 'down'),
                               (None, 0, 'gained'), (0, None, 'lost'), (None, None, 'both unscored')]:
            self.assertEqual(repair_check.change(numeric, x, y)[0], expected)
        for invalid in [float('nan'), -1, 101, 'error']:
            with self.assertRaises(ValueError):
                repair_check.change(numeric, 1, invalid)
        self.assertEqual(repair_check.change({'patch': 'category-cut', 'field': 'band'}, 'low', 'borderline')[0], 'up')

    def test_distinct_patch_weight_not_number_of_entry_points(self):
        def result(patch, rate):
            return dict(role='repair', kind='arithmetic', calls=5, strategy='balanced', patch=patch,
                        detection=str(rate), mean_calls=str(5-4*rate), changed=rate)
        rows = [result('both ages', 1), result('both ages', 0), result('one age', 0)]
        r, = (r for r in repair_check.macro(rows) if r['stratum'] == 'all repairs')
        self.assertEqual((r['detection'], r['mean_calls'], r['first_if_detected'], r['requests_per_alarm']),
                         ('1/4', '4', '1', '16'))
