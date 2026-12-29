# SPDX-License-Identifier: MIT
from collections import Counter
import unittest

from experiments.audit import adapters, check_data, faults, relations
from experiments.audit.registry import FIELDS, HERE, read_csv

DEV = HERE / 'development'


class StructuralChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = check_data.load('relation-panel.json')
        cls.scores = {}
        for key, row in cls.panel['requests'].items():
            cls.scores[key], = adapters.probe(faults.LAB, [row['inputs']], row['units'])

    def test_double_relabeling_matches_actual_altered_requests_and_restores_order(self):
        rows = relations.demonstrate(self.panel, check_data.load('relation-example.json'))
        self.assertEqual([(r['changed'], r['alarms']) for r in rows], [(0, 0), (30, 2), (4, 2), (30, 0)])
        altered = {}
        for key, row in self.panel['requests'].items():
            p = row['inputs']
            other = p | dict(sex='male' if p['sex']=='female' else 'female', diabetes=p['smoker'], smoker=p['diabetes'])
            altered[key], = adapters.probe(faults.LAB, [other], row['units'])
        self.assertEqual(set(relations.submitted(self.panel, altered).values()), {'pass'})
        self.assertAlmostEqual(rows[-1]['max_abs_pp'], max(abs(v-self.scores[k]) for k, v in altered.items()), places=6)

    def test_shape_does_not_identify_absolute_calibration(self):
        # Doubling the cumulative hazard preserves log slopes and order but
        # changes each absolute probability. A score-free check must admit both.
        different = {k: 100*(1-(1-v/100)**2) for k, v in self.scores.items()}
        self.assertGreater(min(abs(v-different[k]) for k, v in self.scores.items()), .1)
        for scores in (self.scores, different):
            result = relations.submitted(self.panel, scores)
            self.assertEqual(set(result.values()), {'pass'})
            self.assertEqual(Counter(key[1] for key in result),
                             {'acceptance': 30, 'units': 4, 'shape': 8, 'direction': 14, 'relative': 2, 'combined': 2})

    def test_detect_distortion_without_reversing_direction(self):
        key = '1:age:30:+0'
        result = relations.submitted(self.panel, self.scores | {key: self.scores[key]+.001})
        self.assertEqual(result[1, 'direction', 'age'], 'pass')
        self.assertEqual(result[1, 'shape', 'age'], 'alarm')
        self.assertEqual(result[0, 'shape', 'age'], 'pass')

    def test_unavailable_transforms_and_refusals_do_not_become_numeric_alarms(self):
        key = '0:sbp:200:+0'
        result = relations.submitted(self.panel, self.scores | {key: 'refused'})
        self.assertEqual(result[0, 'acceptance', 'sbp:200:+0'], 'alarm')
        self.assertEqual(result[0, 'combined', 'high_display'], 'blocked')
        for value in (0, 100):
            result = relations.submitted(self.panel, self.scores | {key: value})
            self.assertEqual(result[0, 'shape', 'sbp'], 'unresolved')
            self.assertEqual(result[0, 'combined', 'high_display'], 'unresolved')

    def test_invalid_or_incomplete_scores_are_not_refusals(self):
        for value in (True, '10%', None, -1, 101, float('nan'), float('inf')):
            with self.assertRaises(ValueError):
                relations.submitted(self.panel, self.scores | {'0:interior': value})
        with self.assertRaises(ValueError):
            relations.submitted(self.panel, {k: v for k, v in self.scores.items() if k != '1:interior'})

    def test_one_sided_unit_error_and_reversed_labels_have_different_witnesses(self):
        rows = {r['state']: r for r in read_csv(DEV / 'relation-summary.csv')}
        self.assertEqual(int(rows['mmol divisor']['units']), 4)
        self.assertEqual(int(rows['shared factor']['units']), 0)
        self.assertGreater(int(rows['shared factor']['original_alarms']), 0)
        for fault in ('flag swap', 'reverse sex'):
            self.assertEqual((rows[fault]['relative'], rows[fault]['direction']), ('2', '0'))

    def test_isolated_and_mixed_calls_agree_but_reassigned_outputs_fail(self):
        rows = list(read_csv(DEV / 'route-relations.csv'))
        tasks = {t for t, fields in FIELDS.items() if fields}
        for kind in ('interleaved', 'reversed'):
            self.assertEqual(Counter(r['task'] for r in rows if r['kind'] == kind and r['result'] == 'pass'),
                             Counter({t: 4 for t in tasks}))
        swapped = {r['task'] for r in rows if r['injected'] == '1' and r['result'] == 'alarm'}
        self.assertEqual(swapped, tasks)
        self.assertEqual({r['case']:r['result'] for r in rows if r['kind'] == 'conditional HbA1c'},
                         {'invariant': 'pass', 'increasing': 'pass'})
