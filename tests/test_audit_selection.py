# SPDX-License-Identifier: MIT
from collections import defaultdict
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from experiments.audit import demo, selection
from experiments.audit.registry import HERE, TASKS, read_csv

DEV = HERE / 'development'


class ReferenceSelection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.views = {(r['task'], r['view']): r for r in read_csv(DEV / 'reference-sensitivity.csv')}

    def test_missing_evidence_never_resolves_a_conflict(self):
        baseline = {r['task']: r['status'] for r in read_csv(DEV / 'coverage.csv')}
        grouped = defaultdict(dict)
        for (task, view), r in self.views.items():
            self.assertEqual(r['all_sources'], baseline[task])
            self.assertIn(r['view_only'], ('partial', 'conflicted', 'no comparison'))
            self.assertEqual(int(r['checked']), sum(int(r[k]) for k in ('matched', 'disagreements', 'indeterminate')))
            grouped[view][task] = r['view_only']
        for values in grouped.values():
            self.assertEqual(tuple(values), TASKS)
            self.assertEqual(values['SMART'], 'no comparison')
        self.assertEqual(grouped['printed equation']['MESA-CHD'], 'partial')
        self.assertEqual(grouped['paper']['MESA-CHD'], 'conflicted')
        self.assertEqual(grouped['display']['MESA-CHD'], 'no comparison')
        self.assertEqual(grouped['workbook']['SCORE2-Diabetes'], 'partial')
        self.assertEqual(grouped['display']['SCORE2-Diabetes'], 'conflicted')
        self.assertEqual(grouped['paper']['SCORE2-Diabetes'], 'conflicted')
        # The two kinds of published output must not stand in for one another.
        self.assertEqual(grouped['paper']['SCORE2'], 'partial')
        self.assertEqual(grouped['chart']['SCORE2'], 'conflicted')
        self.assertEqual(grouped['chart']['SCORE2-OP'], 'conflicted')
        self.assertEqual(grouped['printed equation']['SCORE2-OP'], 'partial')

    def test_version_selection_and_rejections_are_not_numerical_failures(self):
        amended = self.views['PREVENT-ASCVD-HbA1c', 'workbook']
        self.assertEqual((amended['checked'], amended['other_version_failures'], amended['view_only']),
                         ('0', '2', 'no comparison'))
        unchanged = self.views['PREVENT-ASCVD', 'workbook']
        self.assertEqual((unchanged['matched'], unchanged['other_version']), ('2', '0'))
        pce = self.views['PCE-2013', 'paper']
        self.assertEqual((pce['view_only'], pce['disagreements'], pce['matched']), ('partial', '1', '3'))
        dm = self.views['SCORE2-Diabetes', 'display']
        self.assertEqual((dm['checked'], dm['disagreements'], dm['reference_rejected']), ('22', '3', '10'))
        self.assertEqual(self.views['Globorisk-lab', 'developer code']['both_rejected'], '103')
        self.assertEqual(self.views['SMART2', 'display']['unsupported'], '2')
        # The independent MESA calculation and Appendix 2 also occur in reconciliation.
        self.assertEqual(self.views['MESA-CHD', 'printed equation']['checked'], '32')
        self.assertEqual(self.views['MESA-CHD', 'independent port']['checked'], '0')
        self.assertEqual(self.views['SCORE2-Diabetes', 'printed equation']['checked'], '0')
        self.assertEqual(self.views['SCORE2-Diabetes', 'workbook']['checked'], '40')

    def test_common_inputs_do_not_pool_repeated_outputs(self):
        paired = {(r['task'], r['output']): r for r in read_csv(DEV / 'reference-pairs.csv')}
        for key, counts in {
            ('MESA-CHD', 'MESA Figure 2'): (1, 1), ('MESA-CHD-CAC', 'MESA Figure 2'): (1, 0),
            ('Reynolds-Men', 'paper'): (1, 1), ('Reynolds-Women', 'paper'): (16, 2),
            ('SCORE2', 'ESC chart'): (1536, 7), ('SCORE2-OP', 'ESC chart'): (1024, 172),
            ('SCORE2-Diabetes', 'paper'): (8, 1), ('SCORE2-Diabetes', 'graphical abstract'): (16, 0),
            ('SCORE2-Diabetes', 'U-Prevent Diabetes'): (22, 3),
        }.items():
            row = paired.pop(key)
            self.assertEqual((int(row['paired']), int(row['output_misses'])), counts)
            self.assertEqual(row['calculation_misses'], '0')
            if key == ('SCORE2-Diabetes', 'paper'):
                self.assertEqual(json.loads(row['output_to_calculation'])['2'], 'figure:3')
            if key == ('SCORE2-Diabetes', 'U-Prevent Diabetes'):
                links = json.loads(row['output_to_calculation'])
                self.assertEqual(len(links), 22)
                self.assertEqual(links['17'], 'form:17')
        self.assertFalse(paired)

    def test_one_sided_only_is_conflicted_even_without_a_numerical_pair(self):
        groups = {('X', 'form', 1, 'display', '.1', 'reference rejected'): 1,
                  ('X', 'form', 0, 'display', '.1', 'agree'): 2}
        records = selection.views([dict(task='X', status='conflicted')], groups, {'X': {'form'}}, [])
        display = next(r for r in records if r['view'] == 'display')
        self.assertEqual((display['view_only'], display['checked'], display['other_version']), ('conflicted', 0, 2))

    def test_pairing_uses_all_predictors_not_position_or_score(self):
        data = {('X', 'book'): ([(1, {'age': 53}, 10.), (2, {'age': 58}, 20.)], [10., 20.], None),
                ('X', 'paper'): ([(5, {'age': 58}, 10.), (6, {'age': 53}, None)], [20., 10.], None)}
        self.assertEqual(list(selection._linked('X', 'book', 'paper', data)), [(5, 2, 20., 20.)])
        data['X', 'paper'][1][0] = 10.
        with self.assertRaisesRegex(ValueError, 'implementation changed'):
            list(selection._linked('X', 'book', 'paper', data))


class ReviewerExamples(unittest.TestCase):
    def test_offline_results_include_disagreement_and_a_concordant_control(self):
        text = demo.describe(demo._read(DEV))
        for value in ('8.61365% vs 9.3% (disagree', '3.05898% vs 3.1% (compatible',
                      '20.48956% vs 20.4% (disagree', '13.45965% vs 13.4% (disagree',
                      '14.65615% vs 14.6% (disagree', '7.9% (disagree', '7.6% (compatible',
                      '3% -> 2% (down)', '15% -> 15% (same)', 'CC BY-NC 4.0'):
            self.assertIn(value, text)

    def test_input_identity_and_crossings_are_checked_beyond_receipts(self):
        data = demo._read(DEV)
        graphic = next(r for r in data['examples'] if r['source'] == 'graphical abstract')
        graphic['inputs']['age'] += 1
        with self.assertRaisesRegex(ValueError, 'input, units'):
            demo.describe(data)
        data = demo._read(DEV)
        cell = next(r for r in data['charts'] if r['case'] == '113')
        cell['source_pp'] = cell['printed_pp']
        with self.assertRaisesRegex(ValueError, 'band changes'):
            demo.describe(data)

    def test_missing_examples_or_modified_credits_fail_closed(self):
        data = demo._read(DEV)
        data['examples'].pop()
        with self.assertRaisesRegex(ValueError, 'missing, duplicate'):
            demo.describe(data)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            shutil.copyfile(DEV / 'manifest.json', path / 'manifest.json')
            (path / 'SCORE2-Diabetes.md').write_text('credit removed')
            with self.assertRaisesRegex(ValueError, 'SCORE2-Diabetes.md'):
                demo._read(path)
