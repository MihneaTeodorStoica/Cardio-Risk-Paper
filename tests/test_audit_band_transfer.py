# SPDX-License-Identifier: MIT
from collections import Counter
from decimal import Decimal as D
from itertools import combinations, product
import math
import unittest

from experiments.audit import (band_audit, band_stats, band_windows, call_sets, controls, cutoffs,
                               transfer_audit, transfer_ceilings, transfer_check, versions)
from experiments.audit.band_stats import Pair, Tables
from experiments.audit.registry import FIELDS, HERE, read_json


class BandChanges(unittest.TestCase):
    def test_equal_counts_can_hide_complete_turnover_and_change_anchor_side(self):
        data = Tables()
        rows = [Pair.make('hidden', 7.5, 7.49), Pair.make('created', 7.45, 7.449999),
                Pair.make('both high', 7.7, 7.5), Pair.make('both low', 7.3, 7.29)]
        data.compare('PCE', 'toy', 'left to right', [7.5], rows)
        raw, tenth, whole = (r for r in data.changes if r['cut'] == 'any')
        self.assertEqual((raw['down_ids'], tenth['down_ids'], whole['down_ids']), ('hidden', 'created', 'hidden'))
        self.assertEqual((tenth['hidden_down'], tenth['created_down'], tenth['retained_down']), (1, 1, 0))
        lower, upper = [r for r in data.distances if r['step_pp'] == D('0.1')]
        self.assertEqual((lower['max_distance_pp'], lower['strictly_farther'], upper['max_distance_pp']),
                         (D('0.05'), 1, ''))
        self.assertEqual(data.distances[1]['max_distance_pp'], 0)
        self.assertEqual(cutoffs.effective_cut(D('7.5'), D(1)), D('7.5'))
        self.assertEqual(cutoffs.effective_cut(D('5'), D(1)), D('4.5'))

    def test_side_asymmetry_and_tolerance_do_not_remove_crossings(self):
        data = Tables()
        data.compare('test', '', '', [10], [Pair.make('up', 9.999999, 10), Pair.make('equal', 10.1, 10),
                                           Pair.make('down', 10, 9.95), Pair.make('far', 9, 9.000001)])
        self.assertEqual(data.shifts[0]['within_tolerance'], 2)
        self.assertEqual((data.changes[0]['up'], data.changes[0]['down']), (1, 1))
        low, high = data.distances[:2]
        self.assertEqual((low['sufficient_n'], high['sufficient_n']), (1, 1))
        self.assertEqual((low['sufficient_if_distance'], high['sufficient_if_distance']), ('>', '>='))
        self.assertIsNone(band_stats.display_side(D('5.05'), D('5'), D('.05')))
        self.assertIsNone(band_stats.display_side(D('4.95'), D('5'), D('.05')))
        self.assertFalse(band_stats.display_side(D('4.94'), D('5'), D('.05')))

    def test_counts_cases_once_across_cuts_and_across_alternatives(self):
        table = Tables()
        table.compare('test', '', '', [3, 5, 10], [Pair.make('a', 2, 12, profile='x'),
                                                  Pair.make('b', 2, 12, profile='x')])
        self.assertEqual([r['up'] for r in table.changes[:4]], [2, 2, 2, 2])
        self.assertEqual(table.changes[3]['distinct_up'], 1)
        joint = Tables()
        joint.compare('PCE', '', '', [7.5], [Pair.make('a', 7.6, 7.3, 7.4), Pair.make('b', 7.49, 7.5, 7.3)])
        self.assertEqual((joint.changes[0]['down'], joint.changes[0]['up']), (1, 1))
        self.assertEqual(joint.shifts[0]['mean_signed_pp'], '')
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            table.compare('test', '', '', [10], [Pair.make('a', 2, 12), Pair.make('a', 4, 12)])

    def test_correction_ids_must_match_by_cut_not_just_number(self):
        data = Tables()
        data.compare('PREVENT', '', '', [3, 5], [Pair.make('a', 3.01, 2.98), Pair.make('b', 4.93, 4.97)])
        receipt = dict(up='', down='a@3', hidden='a@3', created_up='b@5', created_down='', task='example')
        band_audit._reconcile(receipt, data.changes)
        with self.assertRaisesRegex(ValueError, 'differs'):
            band_audit._reconcile(receipt | {'created_up': 'b@3'}, data.changes)

    def test_chart_labels_are_not_continuous_reference_values(self):
        table = Tables()
        table.compare('WHO', 'grid', '', [5], [Pair.make('cell', 4.5, 5)], kind='chart')
        self.assertEqual([r['up'] for r in table.changes if r['cut'] == 'any'], [1, 0])
        self.assertEqual(table.shifts, [])
        self.assertEqual(table.distances[0]['displacement_bound_pp'], '')
        table.compare('ESC', 'grid', '', [5], [Pair.make('cell', 5, 4)], kind='labels')
        self.assertEqual(len(table.distances), 4)


class FormulaWindows(unittest.TestCase):
    def test_transformed_pce_bounds_are_attained_at_corners(self):
        fields = FIELDS['PCE-2013']
        edges = [[fields[k][side] for side in ('low', 'high')] for k in ('age', 'sbp', 'total_chol', 'hdl_chol')]
        for sex, race in band_windows.PCE:
            limits = band_windows.pce_shifts(sex, race)
            shifts = [0.]
            for age, sbp, tc, hdl, smoking, diabetes, bp in product(*edges, (0, 1), (0, 1), (0, 1)):
                p = dict(age=age, sbp=sbp, total_chol=tc, hdl_chol=hdl, smoker=smoking, diabetes=diabetes,
                         bp_treated=bp, sex=sex, race=race)
                plus = versions.acc_precision(p, 7.5)
                for score in (plus, versions.omnibus_precision(p, plus)):
                    shifts.append(math.log(math.log1p(-score/100)/math.log1p(-.075)))
            for expected, limit in zip((min(shifts), max(shifts)), limits, strict=True):
                self.assertAlmostEqual(expected, float(limit), places=12)
                score = float(band_windows.preimage(D('7.45'), limit, logit=False))
                self.assertAlmostEqual(100*(1-(1-score/100)**math.exp(expected)), 7.45, places=12)

    def test_prevent_cut_preimage_includes_missing_and_both_hba1c_extremes(self):
        for suffix, sex, dm in product(('full', 'HbA1c'), ('female', 'male'), (0, 1)):
            task = 'PREVENT-ASCVD-' + suffix
            control = controls.control(task, int(sex == 'male'))
            old = []
            for h in (None, 3, 5.3, 15):
                p = control | dict(hba1c=h, diabetes=dm)
                old.append(versions.old_prevent(task, [tuple(p[k] for k in FIELDS[task])], [10.])[0])
            self.assertEqual(old[0], old[2])
            low, high = band_windows.prevent_shifts(task, sex, dm)
            self.assertAlmostEqual(min(old), float(band_windows.preimage(D(10), high, logit=True)), places=12)
            self.assertAlmostEqual(max(old), float(band_windows.preimage(D(10), low, logit=True)), places=12)


class SelectionLimits(unittest.TestCase):
    def test_actual_optional_pool_matches_unordered_sets_without_using_scores(self):
        data = HERE / 'development'
        pool = 'PREVENT-ASCVD-UACR'
        inputs = read_json(data / 'transfer-inputs.json')
        series = read_json(data / 'transfer-alarms.json')[pool]
        calls = inputs['pools'][pool]['calls']
        hits, _ = transfer_check._bits(calls, series)
        complete = call_sets.by_score(calls, 'flags_units', hits, 5)
        for cost in (4, 5):
            direct = Counter()
            for combo in combinations(calls, cost):
                tokens = {(r['sex'], name) for r in combo for name in r['flags_units'].split(';') if name}
                mask = 0
                for row in combo:
                    mask |= hits[row['call']]
                direct[len(tokens), mask] += 1
            self.assertEqual({(s, m): n for (k, s), group in complete.items() if k == cost
                              for m, n in group.items()}, direct)
            blind = call_sets.optimal(calls, 'flags_units', dict.fromkeys(hits, 0), cost)[cost]
            best, dist = call_sets.optimal(calls, 'flags_units', hits, cost)[cost]
            self.assertEqual((best, dist.total()), (blind[0], blind[1].total()))
            self.assertEqual(min(m.bit_count() for s, m in direct if s == best), 8)

    def test_unavailable_budget_and_selection_losses_are_different(self):
        def request(name, tokens, partner=''):
            return dict(call=name, sex='female', check='numeric', requires=partner, flags_units=tokens,
                        boundary='', entered=name, standard=name)
        calls = [request('base', 'a'), request('other', 'b;c'), request('unit', 'a', 'base'), request('d', 'd')]
        inputs = {'budgets': [2], 'pools': {'p': dict(calls=calls, extremes=[])}}
        groups = {'p': [dict(task='t', series='common', resolution='',
                             detected={'never': [], 'pair': ['unit'], 'one': ['d'], 'two': ['unit']})]}
        sets, results, _ = transfer_check.evaluate(inputs, groups)
        row, = transfer_ceilings.ceilings(inputs, groups, sets, results)
        self.assertEqual((row['no_alarm'], row['budget_loss'], row['rule_loss'], row['tie_range']), (1, 1, 1, 1))
        self.assertEqual((row['feasible'], row['minimum_states_lost']), (2, 2))

    def test_sex_specific_interaction_keeps_axes_and_saturated_probabilities_fixed(self):
        center = dict(age=54, sbp=145)
        p = dict(age=40, sbp=180, sex='female')
        def changed(score, patient):
            return transfer_audit._change(score, patient, center, 'female', 'age by pressure')
        for patch in (dict(age=54), dict(sbp=145), dict(sex='male')):
            self.assertEqual(changed(17, p | patch), 17)
        for value in (0, 100):
            self.assertEqual(changed(value, p), value)
        self.assertLess(changed(17, p), 17)
