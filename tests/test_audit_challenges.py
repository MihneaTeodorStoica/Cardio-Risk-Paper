# SPDX-License-Identifier: MIT
from collections import Counter, defaultdict
import math
import unittest

from experiments.audit import adapters, controls, faults
from experiments.audit.comparisons import FAILURES, TOL
from experiments.audit.registry import HERE, TASKS, read_csv

DEV = HERE / 'development'


class Attribution(unittest.TestCase):
    def test_external_differences_keep_their_source_case_and_version(self):
        fields = ('task', 'source', 'same_version', 'authority', 'precision', 'outcome')
        totals, cases = Counter(), defaultdict(set)
        for row in read_csv(DEV / 'comparisons.csv'):
            if row['source'] in ('unit pair', 'boundary'):
                continue
            key = tuple(row[k] for k in fields)
            totals[key] += 1
            if row['outcome'] in FAILURES and row['source'] != 'ACC constants':
                cases[key].add(row['case'])
        grouped = list(read_csv(DEV / 'contribution-index.csv'))
        self.assertEqual({row['task'] for row in grouped}, set(TASKS))
        reviewed = {r['claim'] for r in read_csv(HERE / 'fixtures/contributions.csv')}
        self.assertEqual({r['claim'] for r in grouped}, reviewed)
        for row in grouped:
            key = tuple(row[k] for k in fields)
            self.assertEqual(int(row['n']), totals.pop(key))
            if key in cases and row['n'] != row['source_n']:
                self.assertEqual(set(row['case_ids'].split(';')), cases[key])
        self.assertFalse(totals)
        displays = {r['outcome']: r for r in grouped if r['source'] == 'U-Prevent Diabetes'}
        self.assertEqual(set(displays['disagree']['case_ids'].split(';')), {'4', '17', '23'})
        self.assertTrue(set(displays['reference rejected']['case_ids'].split(';')).isdisjoint({'4', '17', '23'}))
        self.assertEqual({r['same_version'] for r in grouped if r['source'] == 'MESA archived displays'}, {'0'})


class Challenges(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {(r['fault'], r['check'], r['case']): r for r in read_csv(DEV / 'fault-cases.csv')}

    def test_distinct_lipid_paths_and_a_shared_conversion_error(self):
        for sex in (0, 1):
            for k in adapters.LIPIDS:
                case = f'{sex}:equivalent:{k}'
                one = self.rows['mmol divisor', 'unit pair', case]
                both = self.rows['shared factor', 'unit pair', case]
                self.assertEqual(one['result'], 'detected')
                self.assertEqual(float(one['partner_change_pp']), 0.)
                self.assertLess(float(one['change_pp']) if k == 'total_chol' else -float(one['change_pp']), 0.)
                self.assertGreater(float(both['change_pp']), TOL)
                self.assertAlmostEqual(float(both['change_pp']), float(both['partner_change_pp']), delta=TOL)
                self.assertEqual(both['result'], 'missed')
        self.assertEqual(self.rows['shared factor', 'FHS cached', '0']['result'], 'detected')

    def test_swaps_match_printed_terms_and_rounding_can_mask_a_change(self):
        # Published lipid example 0: woman, untreated SBP 124, smoking, no diabetes.
        original = 10.484180203720033
        for fault, lp_change in [('pressure swap', (2.82263-2.76157)*math.log(124)),
                                  ('flag swap', .69154-.52873)]:
            expected = 100*(1-(1-original/100)**math.exp(lp_change))
            r = self.rows[fault, 'paper', '0']
            self.assertAlmostEqual(original+float(r['change_pp']), expected, places=10)
            self.assertEqual(r['result'], 'detected')
        self.assertEqual(self.rows['flag swap', 'FHS cached', '0']['result'], 'unchanged')
        rounded = self.rows['early tenth', 'paper', '0']
        self.assertAlmostEqual(original+float(rounded['change_pp']), 10.5)
        self.assertEqual(rounded['result'], 'missed')
        self.assertEqual(self.rows['early tenth', 'FHS cached', '0']['result'], 'detected')

    def test_age_mutations_do_not_reject_the_neighbour(self):
        for sex in (0, 1):
            profile = dict(task=faults.LAB, **controls.control(faults.LAB, sex))
            for age, step in ((30, 1), (74, -1)):
                responses = adapters.route([profile | {'age': x} for x in (age-step, age, age+step)])
                self.assertEqual([x['status'] for x in responses], ['invalid_input', 'ok', 'ok'])
                key = f'exclude {age}', 'workbook bound'
                bad = self.rows[*key, f'{sex}:age:{age}:+0']
                self.assertEqual((bad['challenged'], bad['result']), ('implementation rejected', 'detected'))
                self.assertEqual(self.rows[*key, f'{sex}:age:{age}:{step:+d}']['result'], 'unchanged')

    def test_absence_and_explicit_null_are_different_fault_paths(self):
        for row in faults.calcium_trials():
            sex, case = row['case'].split(':')
            target = 'omitted' if row['fault'] == 'absent as zero' else 'null'
            self.assertEqual(row['result'], 'detected' if case == target else 'unchanged')
            self.assertEqual(row['status_change'], int(case == target))
            if case == 'null':
                self.assertEqual(row['stage'], 'added')
            if sex == '0' and case == 'omitted':
                self.assertEqual(row['stage'], 'existing')

    def test_unknown_workbook_digits_cannot_earn_a_detection(self):
        self.assertEqual(faults.bounded_outcome(0., TOL, 0.), 'agree')
        self.assertEqual(faults.bounded_outcome(0., TOL, TOL/10), 'indeterminate')
        self.assertEqual(faults.bounded_outcome(0., TOL*2, TOL/10), 'disagree')
        self.assertEqual(faults.bounded_outcome(0., None, 0.), 'implementation rejected')
