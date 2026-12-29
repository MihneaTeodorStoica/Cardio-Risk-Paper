# SPDX-License-Identifier: MIT
from collections import Counter
from itertools import combinations
from math import comb
import unittest

from experiments.audit import budgets, faults, interactions
from experiments.audit.registry import HERE, read_csv

DEV = HERE / 'development'


class CallBudgets(unittest.TestCase):
    def test_exact_ties_match_direct_enumeration_with_shared_partners(self):
        def row(name, old, later, edge, flag, requires=''):
            return dict(call=name, sex=name.partition('-')[0], check='partner only' if name.endswith('base') else 'scored',
                        original=old, later=later, boundary=edge, flags_units=flag, requires=requires)

        calls = [row('female-base', '', '', '', 'off'),
                 row('female-mmol1', 'A', 'x', '', 'off;total', 'female-base'),
                 row('female-mmol2', 'A', 'y', '', 'off;hdl', 'female-base'),
                 row('female-low', 'B', 'z', 'low', 'off'), row('male-low', 'B', 'z', 'low', 'off'),
                 row('male-high', 'A;B', 'x', 'high', 'on'), row('male-med', 'B', '', '', 'on')]
        got = {(r['calls'], r['strategy']): r for r in budgets.distributions('example', calls)}
        for n in range(1, len(calls)+1):
            candidates = []
            for choice in combinations(calls, n):
                if any(c['requires'] for c in choice) != (calls[0] in choice):
                    continue
                old, later, boundary, flags = [len({(r['sex'] if sex_specific else '', item)
                    for r in choice for item in r[field].split(';') if item})
                    for field, sex_specific in [('original', False), ('later', False), ('boundary', True), ('flags_units', True)]]
                candidates.append((old, later, boundary, flags))
            for name, pos in [('uniform', None), ('boundary', 2), ('flags and units', 3), ('original faults', 0)]:
                best = candidates if pos is None else [x for x in candidates if x[pos] == max(v[pos] for v in candidates)]
                r = got[n, name]
                self.assertEqual((r['sets'], r['original_sum'], r['later_sum']),
                                 (len(best), sum(x[0] for x in best), sum(x[1] for x in best)))
                hist = Counter(x[1] for x in best)
                self.assertEqual([r[f'later_{i}'] for i in range(12)], [hist[i] for i in range(12)])

    def test_no_orphan_calls_and_no_double_charging_the_standard_unit(self):
        # Ordinary requests contribute (1+x). Each sex's conversion group
        # contributes 1 + [base alone]x + 2x² + x³, not (1+x)^3.
        for row in read_csv(DEV / 'budgets.csv'):
            if row['strategy'] != 'uniform':
                continue
            full = row['pool'] == 'all'
            plain, n = 46 if full else 10, int(row['calls'])
            group = [1, int(full), 2, 1]
            ways = sum(x*y*comb(plain, n-i-j) for i, x in enumerate(group) for j, y in enumerate(group)
                       if 0 <= n-i-j <= plain)
            self.assertEqual(int(row['sets']), ways)


class Interactions(unittest.TestCase):
    def test_loss_of_an_alarm_is_not_necessarily_cancellation(self):
        self.assertEqual(interactions._effect(True, True, False), 'lost both')
        self.assertEqual(interactions._effect(False, True, False), 'lost one')
        self.assertEqual(interactions._effect(False, False, True), 'new')
        self.assertEqual(interactions._effect(True, True, None), 'unresolved')
        for values, expected in [((8, 12, 10.0000001), 'cancelled'), ((8, 13, 11), 'partial'),
                                 ((8, 13, 12), 'opposed'), ((11, 12, 10), 'other'), ((8, 12, None), 'refusal')]:
            self.assertEqual(interactions._offset(10, *values), expected)

    def test_timing_of_erasure_changes_acceptance_not_the_missing_controls(self):
        rows = [r for r in read_csv(DEV / 'interaction-cases.csv') if r['task'] == 'PREVENT-ASCVD-UACR']
        self.assertEqual(Counter((r['check'], r['order_changed']) for r in rows),
                         {('optional acceptance', '0'): 4, ('AHA ZIP blank', '1'): 6, ('S12 old labels', '1'): 2})
        self.assertTrue(all(r['reversed_result'] == 'detected' for r in rows))

    def test_age_refusal_cannot_be_cancelled_by_a_numeric_operation(self):
        rows = [r for r in read_csv(DEV / 'interaction-cases.csv')
                if r['fault_a'] == 'exclude 30' and r['fault_b'] == 'early tenth' and r['check'] == 'FHS cached']
        self.assertEqual(len(rows), 4)
        for r in rows:
            self.assertEqual((r['joint'], r['offset'], r['effect']), ('detected', 'refusal', 'retained'))

    def test_threshold_equality_and_refusal_do_not_depend_on_the_display(self):
        self.assertEqual(interactions._band(9.9999, 10, 10), 'up')
        self.assertEqual(interactions._band(10, 9.9999, 10), 'down')
        self.assertEqual(interactions._band(10, 10, 10), 'same')
        self.assertEqual(interactions._band(10, None, 10), 'refused')
        groups = Counter((r['task'], r['group'], r['cut_pp']) for r in read_csv(DEV / 'interaction-bands.csv'))
        self.assertEqual(groups, {('QRISK3', 'type1 stress', '10'): 6*6, ('QRISK3', 'other controls', '10'): 101*6,
                                  **{('PREVENT-ASCVD-UACR', 'other controls', str(c)): 12 for c in (3, 5, 10)}})

    def test_full_portable_and_reference_free_contrasts_do_not_pool_pairs(self):
        rows = list(read_csv(DEV / 'interaction-summary.csv'))
        pairs = {(r['task'], frozenset((r['fault_a'], r['fault_b']))) for r in rows}
        self.assertEqual(len(pairs), len(rows))
        self.assertEqual(Counter(t for t, _ in pairs), {faults.LAB: 153, 'SCORE2-Diabetes': 1,
                                                       'QRISK3': 6, 'PREVENT-ASCVD-UACR': 1})
        for r in rows:
            self.assertEqual(bool(r['pattern'] and r['structural'] and r['portable']), r['task'] == faults.LAB)
            self.assertEqual(int(r['checks']), sum(int(r[k]) for k in ('quiet','new','retained','lost_one','lost_both','unresolved')))
            self.assertEqual(int(r['checks']), sum(int(r[k]) for k in ('other','opposed','partial','cancelled','refusal')))
