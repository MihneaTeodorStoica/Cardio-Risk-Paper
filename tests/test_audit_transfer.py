# SPDX-License-Identifier: MIT
from collections import Counter, defaultdict
import math
import unittest

from experiments.audit import faults, lipid_check, transfer
from experiments.audit.registry import HERE, read_csv

DEV = HERE / 'development'


class NewFaults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.summary = {r['fault']: r for r in read_csv(DEV / 'challenge-summary.csv')}
        cls.by_fault = defaultdict(list)
        for r in read_csv(DEV / 'challenge-cases.csv'):
            cls.by_fault[r['fault']].append(r)

    def test_change_in_both_unit_calls_is_not_an_alarm(self):
        for name in ('fraction as percent', 'reverse sex'):
            pairs = [r for r in self.by_fault[name] if r['check'] == 'unit pair']
            self.assertEqual([r['full'] for r in pairs], ['missed']*4)
            self.assertEqual({r['challenged'] for r in pairs}, {'agree'})
            last, = (r for r in self.by_fault[name] if r['reduced_rule'] == 'acceptance')
            self.assertEqual((last['full'], last['reduced']), ('detected', 'missed'))
        for field in ('total_chol', 'hdl_chol'):
            hits = {(r['check'], r['case']) for r in self.by_fault['round '+field] if r['full'] == 'detected'}
            self.assertEqual(hits, {('unit pair', f'{s}:equivalent:{field}') for s in (0, 1)})

    def test_targeted_omissions_and_cap_have_to_be_exercised(self):
        alarms = {f: {r['case'] for r in rows if r['full'] == 'detected' and r['check'] == 'workbook bound'}
                  for f, rows in self.by_fault.items()}
        self.assertEqual(alarms['cap at 30'], {'0:high_display', '1:high_display'})
        for sex, name in enumerate(('female', 'male')):
            for field in ('diabetes', 'smoker', 'bp_treated'):
                self.assertEqual(alarms[name+' '+field], {f'{sex}:{field}:flip', f'{sex}:high_display'})
        scores = [29.99, 30., 30.01]
        entries = {i: {'actual_pp': v} for i, v in enumerate(scores)}
        self.assertEqual(list(transfer._scores(faults.LAB, 'cap at 30', entries, entries).values()), [29.99, 30., 30.])

    def test_unchanged_portable_checks_can_miss_or_misidentify_faults(self):
        patterns = lipid_check._read()['patterns']
        lipid = {k: r for k, r in self.summary.items() if r['task'] == faults.LAB}
        self.assertEqual({k for k, r in lipid.items() if int(r['reduced_detected'])},
                         {'male diabetes', 'male bp_treated', 'round total_chol', 'reverse sex', 'fraction as percent'})
        self.assertEqual({k for k, r in lipid.items() if not int(r['full_detected'])}, set())
        self.assertEqual(Counter(r['prior_match'] for r in lipid.values()),
                         {'clean': 6, 'unmatched': 3, 'pressure swap': 1, 'mmol divisor': 1})
        self.assertEqual(lipid['reverse sex']['pattern'], patterns['pressure swap'])
        self.assertEqual(lipid['round total_chol']['pattern'], patterns['mmol divisor'])
        self.assertEqual(lipid['male diabetes']['pattern'], lipid['male bp_treated']['pattern'])
        for name in lipid:
            self.assertEqual({(r['check'], r['case']) for r in self.by_fault[name] if r['reduced']},
                             set(lipid_check.PROBES[1:]))

    def test_all_old_minima_are_reused_without_winner_selection(self):
        pools = {'all', 'cache and acceptance'}
        old = {(r['policy'], r['checks']) for r in read_csv(DEV / 'fault-suites.csv') if r['policy'] in pools}
        hits = defaultdict(set)
        for name, rows in self.by_fault.items():
            for r in rows:
                if r['task'] == faults.LAB and r['full'] == 'detected':
                    hits[r['check']+':'+r['case']].add(name)
        for r in read_csv(DEV / 'challenge-suites.csv'):
            old.remove((r['policy'], r['checks']))
            selected = r['checks'].split(';')
            self.assertEqual(sum(k.startswith('unit pair:') for k in selected), 1)
            alarms = set().union(*(hits[k] for k in selected))
            self.assertEqual(int(r['detected']), len(alarms))
            missed = set(r['missed'].split(';'))
            self.assertEqual(missed, {k for k, s in self.summary.items() if s['task'] == faults.LAB} - alarms)
            self.assertEqual(len({'round total_chol', 'round hdl_chol'} & missed), 1)
        self.assertFalse(old)

    def test_interaction_removed_before_sex_and_region_specific_recalibration(self):
        # At age 65 and SBP 140 both scaled values are one. Keep smoking off,
        # diabetes on and all remaining continuous terms at their centres.
        for sex, base, interaction, survival, intercept, slope in (
            ('female', .6624+.1421+.8096-.1272, -.0167, .9776, .5710, .9369),
            ('male', .5368+.1322+.6457-.0983, -.0268, .9605, .3207, .9360),
        ):
            def direct(lp):
                survival10 = survival ** math.exp(lp)
                return 100 * (1-math.exp(-math.exp(intercept+slope*math.log(-math.log(survival10)))))

            p = dict(sex=sex, age=65, sbp=140, region='high')
            clean = direct(base+interaction)
            self.assertAlmostEqual(transfer._omit_interaction(clean, p), direct(base), places=11)
            for neutral in ({'age': 60}, {'sbp': 120}):
                self.assertAlmostEqual(transfer._omit_interaction(clean, p | neutral), clean, places=12)
        for name, count in (('low region', 33), ('omit age by pressure', 23)):
            self.assertEqual(int(self.summary[name]['full_detected']), count)
            excluded, = (r for r in self.by_fault[name] if r['wrapper'] == 'rejected')
            self.assertEqual((excluded['case'], excluded['full']), ('form:13', 'detected'))

    def test_separate_extremes_cannot_detect_refusal_without_missing_cases(self):
        for name, hits in [('reverse smoking', 103), ('reverse diabetes types', 10), ('erase UACR', 8), ('require UACR', 4)]:
            self.assertEqual(int(self.summary[name]['full_detected']), hits)
        for name in ('erase UACR', 'require UACR'):
            chosen = {r['case'] for r in self.by_fault[name] if r['reduced']}
            self.assertEqual(chosen, {'female', '17', '26', '30'})
            for r in self.by_fault[name]:
                missing = r['check'] == 'optional acceptance'
                self.assertEqual(r['full'] == 'detected', missing == (name == 'require UACR'))
                if missing and name == 'require UACR':
                    self.assertEqual(r['challenged'], 'implementation rejected')
                    self.assertFalse(r['reduced'])
        for r in self.by_fault['reverse diabetes types']:
            if r['reduced']:
                self.assertEqual(r['reduced'], 'detected' if ':interaction:84:2' in r['case'] else 'unchanged')
        p = dict(smoking='light', diabetes='none')
        for name in ('reverse smoking', 'reverse diabetes types'):
            self.assertEqual(transfer._input(name, p, {}), p)

    def test_tied_ages_follow_original_ledger_order(self):
        profiles = {key: dict(age=52, sex=sex) for key, sex in zip('zyxabc', ['male', 'female']*3)}
        self.assertEqual(transfer._extremes(profiles), set('zybc'))
        with self.assertRaisesRegex(ValueError, 'distinct checks'):
            transfer._extremes({k: profiles[k] for k in 'zyx'})
