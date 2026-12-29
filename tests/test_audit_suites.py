# SPDX-License-Identifier: MIT
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from itertools import combinations, product
import unittest

from experiments.audit import adapters, faults, lipid_check, suites
from experiments.audit.registry import HERE, read_csv

DEV = HERE / 'development'


class MinimumChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = list(read_csv(DEV / 'fault-suites.csv'))
        cls.access = {r['policy']: r for r in read_csv(DEV / 'fault-access.csv')}

    def test_all_minima_follow_from_four_disjoint_requirements(self):
        triggers = {f: set() for f in faults.LIPID_FAULTS}
        for r in read_csv(DEV / 'fault-cases.csv'):
            if r['task'] == faults.LAB and r['result'] == 'detected':
                triggers[r['fault']].add(r['check'] + ':' + r['case'])
        groups = [triggers[f] for f in ('mmol divisor', 'flag swap', 'exclude 30', 'exclude 74')]
        for x, y in combinations(groups, 2):
            self.assertTrue(x.isdisjoint(y))
        expected = {frozenset(keys) for keys in product(*groups)}
        self.assertTrue(expected)
        self.assertTrue(all(s & hits for s in expected for hits in triggers.values()))
        found = [frozenset(r['checks'].split(';')) for r in self.cases if r['policy'] == 'all']
        self.assertCountEqual(found, expected)
        self.assertEqual(triggers['shared factor'], triggers['early tenth'])
        self.assertEqual(self.access['all']['alarm_ties'], 'shared factor ~ early tenth')

    def test_absence_of_a_reference_is_not_a_pass(self):
        missed = {p: set(filter(None, r['missed'].split(';'))) for p, r in self.access.items()}
        numerical = {'shared factor', 'early tenth'}
        self.assertEqual(missed['neither'], numerical | {'exclude 30', 'exclude 74'})
        self.assertEqual(missed['acceptance only'], numerical)
        self.assertEqual(missed['cache only'], {'exclude 74'})
        self.assertFalse(missed['cache and acceptance'])
        for row in self.cases:
            if missed[row['policy']]:
                self.assertIn('clean ~ ', row['hundredth'])
        self.assertIn('pressure swap ~ flag swap', self.access['neither']['alarm_ties'])
        self.assertNotIn('pressure swap', self.access['neither']['direction_ties'])

    def test_precision_cannot_expose_an_unobserved_digit(self):
        # Two uncertain intervals touch the same rounding boundary. Fall back
        # to direction for this check, not a special label for one of the faults.
        views = list(suites._views(('.', .04999999, .05000001), 2e-8))
        self.assertEqual(views[2][1], views[2][2])
        # Preserve the sign even when both log as magnitude 0.0.
        views = list(suites._views(('.', -.003, .002), 0.))
        self.assertEqual(views[0][1], views[0][2])
        self.assertNotEqual(views[2][1], views[2][2])

    def test_only_a_distinguishing_choice_of_checks_preserves_direction(self):
        rows = [r for r in self.cases if r['policy'] == 'cache and acceptance']
        for row in rows:
            # Of the four caches only case 2 rounds down. The common conversion
            # error increases every cached score. No other portable check sees it.
            self.assertEqual(not row['direction'], 'FHS cached:2' in row['checks'].split(';'))
            self.assertTrue(row['alarm'])
            self.assertFalse(row['hundredth'])


class PortableChecks(unittest.TestCase):
    def test_five_separate_calls_match_each_individual_fault_in_the_full_panel(self):
        data = lipid_check._read()
        for state, expected in {'clean': '....', 'mmol divisor': '-...', 'shared factor': '..+.',
                                'pressure swap': '.-+.', 'flag swap': '.+..', 'early tenth': '..-.',
                                'exclude 30': '..R.', 'exclude 74': '...R'}.items():
            with self.subTest(state=state):
                actual = []
                for probe in data['probes']:
                    p, units = probe['inputs'], probe['units']
                    if state == 'clean':
                        value, = adapters.probe(faults.LAB, [p], units)
                    else:
                        (_, value), = faults._scores(state, [(probe, p)], units)
                    actual.append(value)
                self.assertEqual(lipid_check.signature(data, actual), expected)
                for x, y in zip(actual, data['scores'][state], strict=True):
                    if y is None:
                        self.assertIsNone(x)
                    else:
                        self.assertAlmostEqual(x, y, places=10)

    def test_refusal_indeterminate_and_other_signatures_are_not_forced_matches(self):
        data = lipid_check._read()
        clean = data['scores']['clean']
        for changed, expected in [({0: None, 1: None}, 'R...'), ({2: 15.55}, '.?..'),
                                  ({2: 15.65}, '.?..'), ({1: 20., 4: None}, '+..R')]:
            args = [changed.get(i, v) for i, v in enumerate(clean)]
            with redirect_stdout(StringIO()) as out, self.assertRaises(SystemExit) as failure:
                lipid_check.main(['--scores', *('refused' if x is None else str(x) for x in args)])
            self.assertEqual(failure.exception.code, 1)
            self.assertIn(expected, out.getvalue())
            self.assertIn('No matching single fault', out.getvalue())
        for bad in ('nan', 'inf', '-0.1', '101'):
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit) as failure:
                lipid_check.main(['--scores', '7', '7', '15.6', '1.3', bad])
            self.assertEqual(failure.exception.code, 2)
