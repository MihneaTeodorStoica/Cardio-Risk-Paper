# SPDX-License-Identifier: MIT
from decimal import Decimal as D
from itertools import combinations
import math
import unittest

from experiments.audit import (check_data, fingerprint, fingerprint_branch, fingerprint_fit as fit,
                               fingerprint_models as models, fingerprint_questions as questions,
                               fingerprint_resolution, worked)
from experiments.audit.enclosure import Interval, enclose

TENTH = D('0.1')
MESA = dict(age=70, sex='male', race='hispanic', diabetes=0, smoker=0, family_history=0,
            total_chol=190, hdl_chol=50, sbp=130, lipid_meds=0, bp_meds=1)


def _rows(task, items):
    return [fit.Observation(str(i), models.predict(task, p), D(y)) for i, (p, y) in enumerate(items)]


def _fits(rows, step=TENTH):
    return {f.mechanism: f for f in fit.precision(rows, step, ['nearest'])}


class DisplayInference(unittest.TestCase):
    def test_half_up_is_not_truncation_or_an_uncertain_tie(self):
        tie = enclose('9.95')
        self.assertEqual(fit.display_range(tie, TENTH, 'nearest'), (10, 10))
        self.assertEqual(fit.display_range(tie, TENTH, 'truncate'), (D('9.9'), D('9.9')))
        p = Interval(D('9.94999999999999999999'), D('9.95000000000000000001'))
        model = models.Prediction('branch', None, {}, None, {'candidate': p})
        result = fit.fixed([fit.Observation('x', model, D(10))], ['candidate'], TENTH, ['nearest', 'truncate'])
        self.assertEqual(result['candidate/nearest']['status'], 'indeterminate')
        self.assertEqual(result['candidate/truncate']['status'], 'excluded')

    def test_open_bin_limits_zero_and_one_hundred(self):
        for z, display in [('-15', '0'), ('5', '100')]:
            value = enclose(z)
            eq = models.Equation({}, D('.90'))
            model = models.Prediction('line', eq, {}, value, {'example': models.score(value)})
            row = fit.Observation('a', model, D(display))
            self.assertEqual(_fits([row])['survival'].status, 'compatible')
            truncated, = fit.precision([row], TENTH, ['truncate'])
            self.assertEqual(truncated.status, 'excluded' if display == '100' else 'compatible')

    def test_a_single_build_cannot_switch_rounding_rules_per_row(self):
        records = []
        for i, (value, display) in enumerate([('3.49', '3.5'), ('4.89', '4.8')]):
            model = models.Prediction('branch', None, {}, None, {'x': enclose(value)})
            records.append(fit.Observation(str(i), model, D(display)))
        got = fit.fixed(records, ['x'], TENTH, ['nearest', 'truncate'])
        self.assertEqual(got['x/nearest']['misses'], ['1'])
        self.assertEqual(got['x/truncate']['misses'], ['0'])

    def test_shared_baseline_not_separate_per_observation(self):
        rows = _rows('MESA-CHD', [(MESA, '8.5'), (MESA | {'age': 71}, '9.1')])
        for row in rows:
            self.assertEqual(_fits([row])['survival'].status, 'compatible')
        for order in (rows, rows[::-1]):
            self.assertEqual(_fits(order)['survival'].status, 'excluded')
        old = _rows('MESA-CHD', [(MESA, '9.3')])
        self.assertEqual(list(fit.outside_box(old, TENTH, 'nearest')), ['0'])
        self.assertEqual(fit.fixed(old, ['four-place'], TENTH, ['nearest'])['four-place/nearest']['status'], 'compatible')

    def test_zero_calcium_is_uninformative_but_still_constrains_other_rows(self):
        one = MESA | {'cac': 0}
        rows = _rows('MESA-CHD-CAC', [(one, '3.1')])
        zero = _fits(rows)['slope:log1p_cac']
        self.assertEqual((zero.active_rows, zero.status), (0, 'compatible'))
        self.assertEqual(zero.delta, Interval(D('-.00005'), D('.00005')))
        self.assertIn(D('3.1'), zero.possible(rows[0].prediction, TENTH))
        self.assertEqual(zero.witness, 0)
        wrong = _rows('MESA-CHD-CAC', [(one, '3.2')])
        self.assertEqual(_fits(wrong)['slope:log1p_cac'].status, 'excluded')

    def test_common_slope_works_on_both_sides_of_log_one(self):
        base = dict(sex='female', age=50, sbp=155, total_chol=240, hdl_chol=35, smoker=1,
                    diabetes=0, hba1c=None, parental_history=1)
        rows = []
        for x in (.2, 1, 5):
            p = base | {'hscrp': x}
            original = worked.reynolds(p)[0]
            altered = -100*math.expm1(math.log1p(-original/100)*math.exp(.0003*math.log(x)))
            rows.append((p, f'{altered:.4f}'))
        result = _fits(_rows('Reynolds-Women', rows), D('.0001'))['slope:hscrp']
        self.assertEqual((result.status, result.active_rows), ('compatible', 2))
        self.assertTrue(0 < result.delta.lo < D('.0003') < result.delta.hi < D('.0005'))

    def test_question_minimizes_worst_overlap_not_number_of_possible_outputs(self):
        labels = 'abcd'
        matrices = {'huge': [(0, 9), (0, 4), (1, 3), (6, 8)],
                    'better': [(0, 1), (1, 3), (4, 5), (5, 6)],
                    'best': [(1, 2), (2, 3), (6, 6), (7, 7)]}
        matrix = {key: dict(zip(labels, values, strict=True)) for key, values in matrices.items()}
        # Exhaustively tabulate each possible reply, independently of the sweep.
        def objective(key):
            replies = [{i for i, (a, b) in enumerate(matrices[key]) if a <= y <= b} for y in range(10)]
            overlaps = set().union(*(set(combinations(sorted(s), 2)) for s in replies))
            return max(map(len, replies)), len(overlaps), key
        trial = questions.question(matrix, labels)
        self.assertEqual((trial['worst_left'], 6-trial['separated'], trial['next']), min(map(objective, matrix)))
        self.assertIsNone(questions.question(matrix, 'ab')['next'])
        self.assertIsNone(questions.question({}, labels)['next'])


class CalculatorExamples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.banks = check_data.load('fingerprint-inputs.json')['tasks']

    def test_non_numeric_off_grid_duplicate_and_cross_task_inputs(self):
        bank = self.banks['MESA-CHD-CAC']
        for value in (True, None, '3.1', -1, 101, D('3.10000000000000000000001')):
            with self.assertRaises(ValueError):
                list(fingerprint.transcript(bank, {'0:center': value}, TENTH))
        for invalid in [MESA, MESA | {'cac': None}, MESA | {'cac': 0, 'diabetes': True}]:
            with self.assertRaises(ValueError):
                fingerprint.profile(bank, invalid)
        with self.assertRaises(ValueError):
            check_data.decode('{"x": 3.1, "x": 3.2}', parse_float=D)
        with self.assertRaisesRegex(ValueError, 'identical inputs'):
            fingerprint.analyze('MESA-CHD', self.banks['MESA-CHD'],
                                [('a', MESA, D('8.7')), ('b', MESA | {'sbp': 130.0}, D('9.3'))], TENTH, 'either')

    def test_pce_two_call_path_does_not_repeat_the_first_request(self):
        task = 'PCE-2013'
        bank = self.banks[task]
        one = {'0:edge:age:79:-1': D('27.2')}
        trial = fingerprint.analyze(task, bank, fingerprint.transcript(bank, one, TENTH), TENTH, 'nearest')['next_fixed']
        self.assertEqual(set(trial['candidates']), {'table-a/nearest', 'omnibus/nearest'})
        self.assertNotIn(trial['next'], one)
        self.assertEqual(trial['worst_left'], 1)
        self.assertNotEqual(*trial['display_ranges_pp'].values())
        two = one | {'0:grid:59:190': D('6.6')}
        final = fingerprint.analyze(task, bank, fingerprint.transcript(bank, two, TENTH), TENTH, 'nearest')['next_fixed']
        self.assertEqual(final['candidates'], ['omnibus/nearest'])
        self.assertIsNone(final['next'])

    def test_one_input_separates_all_three_but_not_necessarily_other_builds(self):
        task = 'PCE-2013'
        bank = self.banks[task]
        result = fingerprint_branch.refine(bank)
        witness = result['witness']
        self.assertTrue(all(D(x) < TENTH for x in result['equal_slope_span_upper_pp'].values()))
        self.assertGreater(D(witness['margin_lower_pp']), D('.025'))
        for display, name in [('35.2', 'table-a'), ('34.8', 'plus'), ('34.9', 'omnibus'), ('35.0', None)]:
            rows = _rows(task, [(witness['inputs'], display)])
            fits = fit.fixed(rows, bank['versions'], TENTH, ['nearest'])
            self.assertEqual([k for k, v in fits.items() if v['status'] == 'compatible'],
                             [name+'/nearest'] if name else [])

    def test_pressure_rounding_can_erase_a_real_difference(self):
        task = 'Reynolds-Women'
        bank = self.banks[task]
        result = fingerprint_resolution.refine(bank)
        p = result['inputs']
        def rounded(sbp):
            _, cook, hybrid = worked.reynolds(p | {'sbp': sbp})
            extrapolated = 100*(1-(1-cook/100)**1.25)
            return f'{hybrid:.1f}', f'{extrapolated:.1f}'
        self.assertEqual(rounded(p['sbp']), ('2.3', '2.2'))
        self.assertEqual(sum(a != b for a, b in (rounded(i/100) for i in range(9000, 20001))), 0)
        self.assertEqual(result['grids'][-1]['decimals'], 3)
