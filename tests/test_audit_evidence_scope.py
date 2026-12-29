# SPDX-License-Identifier: MIT
from itertools import combinations
import math
import unittest

from experiments.audit import esc_cells, esc_steps, evidence_scope
from experiments.audit.comparisons import Adjudicator, record
from experiments.audit.known import REQUIRED
from experiments.audit.registry import HERE, read_csv


class ChartBands(unittest.TestCase):
    def test_equal_display_on_opposite_sides_of_the_same_cut(self):
        # Figure 3: high-risk region, nonsmoking woman, 40–44, 160–179, non-HDL 4.0–4.9.
        profile = dict(age=42, sex='female', diabetes=0, smoker=0, sbp=170,
                       hdl_chol=1.4, total_chol=5.9, region='high')
        a, b = [esc_cells.printed_score('SCORE2', profile | {'sbp': x}) for x in (170, 171)]
        self.assertAlmostEqual(a, 2.4775923, places=6)
        self.assertAlmostEqual(b, 2.5253557, places=6)
        self.assertLess(a, 2.5)
        self.assertGreater(b, 2.5)
        self.assertEqual(round(a, 1), round(b, 1))

    def test_pressure_step_moves_but_the_count_stays_the_same(self):
        p = dict(age=42, sex='female', diabetes=0, smoker=0, hdl_chol=1.4, total_chol=5.9, region='high')

        def risk(sbp):
            return esc_cells.printed_score('SCORE2', p | dict(sbp=sbp))

        self.assertEqual(list(esc_steps.transitions(range(160, 180), risk, (2.5, 7.5))),
                         [(2.5, 171, 170, True)])
        self.assertEqual(list(esc_steps.transitions(range(170, 172), risk, (2.5,))),
                         [(2.5, 171, None, True)])
        self.assertEqual(list(esc_steps.transitions(range(169, 171), risk, (2.5,))),
                         [(2.5, None, 170, False)])

    def test_display_boundary_is_inclusive_and_can_precede_the_first_pressure(self):
        scores = [2.44, 2.45, 2.50, 2.51]

        def find(i):
            return list(esc_steps.transitions(range(i, 4), scores.__getitem__, (2.5,)))

        self.assertEqual(find(0), [(2.5, 2, 1, True)])
        self.assertEqual(find(1), [(2.5, 2, None, True)])
        self.assertEqual(find(2), [])

    def test_upper_female_lipid_corner_is_not_a_supported_request(self):
        p = dict(age=42.5, sex='female', diabetes=0, smoker=0, sbp=170,
                 hdl_chol=1.4, total_chol=7.9, region='high')
        ages, pressure, lipid_tenths = esc_steps.lattice('SCORE2', p)
        self.assertEqual((ages, pressure), (range(40, 45), range(160, 180)))
        self.assertEqual(lipid_tenths, list(range(74, 83)))
        male = p | dict(sex='male', hdl_chol=1.2, total_chol=7.7)
        self.assertEqual(esc_steps.lattice('SCORE2', male)[2], list(range(72, 82)))

    def test_extrema_include_interactions_but_not_the_next_bin(self):
        # Check both algorithms against a complete discrete grid, including interior points.
        for task, age in [('SCORE2', 65), ('SCORE2-OP', 80)]:
            p = dict(age=age+2.5, sbp=150, total_chol=4.9, hdl_chol=1.4,
                     diabetes=0, smoker=1, region='low', sex='female')
            endpoints = [esc_cells.printed_score(task, r) for r in esc_cells.corners(p)]
            all_values = [esc_cells.printed_score(task, p | dict(age=a, sbp=b, total_chol=c/10))
                          for a in range(age, age+5) for b in range(140, 160) for c in range(44, 54)]
            for bound in (min, max):
                self.assertAlmostEqual(bound(all_values), bound(endpoints), places=11)


class EvidenceScope(unittest.TestCase):
    def test_planned_workbook_is_not_a_retest_of_the_paper_or_form(self):
        dev = HERE / 'development'
        evidence = list(read_csv(dev / 'evidence-scope.csv'))
        rows = list(read_csv(dev / 'panel-scope.csv'))
        by_task = {task: r for r in rows for task in r['tasks'].split(';')}
        self.assertCountEqual([t for r in rows for t in r['tasks'].split(';')], [r['task'] for r in evidence])
        for r in rows:
            members = [x for x in evidence if by_task[x['task']] is r]
            self.assertEqual(int(r['mismatches']), sum(int(x['all_misses']) for x in members))
            self.assertEqual(int(r['unrounded_pairs']), sum(int(x['unrounded_developer']) for x in members))
            self.assertEqual(int(r['with_mismatch']), sum(int(x['all_misses']) > 0 for x in members))
        dm = by_task['SCORE2-Diabetes']
        self.assertEqual((dm['group'], dm['unrounded_misses'], dm['mismatches'], dm['display_misses']),
                         ('planned with prior barrier', '0', '4', '3'))
        self.assertEqual(by_task['Globorisk-lab']['group'], 'executable not selected')
        self.assertEqual(by_task['PREVENT-ASCVD']['group'], 'no executable')
        self.assertEqual(by_task['QRISK3']['group'], 'planned without prior barrier')

    def test_scope_rejects_misaligned_plan_even_for_equal_statuses(self):
        dev = HERE / 'development'
        plan = list(read_csv(dev / 'readiness.csv'))
        plan[0], plan[1] = plan[1], plan[0]
        with self.assertRaisesRegex(ValueError, 'evidence and reference plan differ'):
            list(evidence_scope.panel_scope(read_csv(dev / 'evidence-scope.csv'), plan))

    def test_only_same_version_comparisons_count_even_when_an_explanation_exists(self):
        task = 'PCE-2013'
        audit = Adjudicator()
        audit.known.update(REQUIRED)
        scope = evidence_scope.Evidence()
        for i, (same, value, reason) in enumerate([(True, 5.3, 'intermediate rounding: use displayed predictor'),
                                                   (False, 6.1, 'other version'), (True, None, 'refusal')]):
            pair = record(task, 'example', i, 'paper', '0.1', same, {}, {}, 5.38442, value,
                          wrapper='accepted', origin='constructed', reason=reason)
            scope.add(pair)
            audit.add(pair)
            if i == 0:
                self.assertFalse(audit.permits_pass(task))
                self.assertFalse(audit.conflicts[task])
        result = next(r for r in scope.scope(audit.coverage('develop')) if r['task'] == task)
        self.assertEqual((result['all'], result['all_misses'], result['unrounded_developer']), (1, 1, 0))
        self.assertEqual((result['reference_refused'], result['validator_accepted_refusals']), (1, 1))
        self.assertEqual(result['status'], 'conflicted')

    def test_missing_one_outcome_is_not_a_complete_profile(self):
        rows = [r for r in read_csv(HERE / 'development/comparisons.csv')
                if r['source'] == 'AHA ZIP blank' and r['task'].endswith(('-HbA1c', '-full'))]
        results = list(evidence_scope.resolution(rows))
        hf = [r for r in results if r['task'] == 'PREVENT-HF-HbA1c' and r['displays']]
        self.assertTrue(hf and all(r['both_compatible'] == r['displays'] for r in hf))
        self.assertTrue(any(r['corrected_only'] and r['strict_R_paired_corrected_only'] < r['corrected_only']
                            for r in results))
        with self.assertRaisesRegex(ValueError, 'missing archived PREVENT endpoint'):
            list(evidence_scope.resolution(rows[1:]))
        with self.assertRaisesRegex(ValueError, 'duplicate archived PREVENT endpoint'):
            list(evidence_scope.resolution([*rows, rows[0]]))
        for changed in ({'outcome': 'disagree'}, {'outcome': 'indeterminate'}, {'actual_pp': '4.05'}):
            with self.assertRaisesRegex(ValueError, 'does not identify a unique tenth'):
                list(evidence_scope.resolution([rows[0] | changed, *rows[1:]]))

    def test_budgets_at_the_last_quiet_set(self):
        for n in range(1, 8):
            for hits in range(n+1):
                for k in range(1, n+1):
                    successes = sum(any(i < hits for i in trial) for trial in combinations(range(n), k))
                    expected = ('impossible' if not successes else
                                'forced' if successes == math.comb(n, k) else 'choice matters')
                    self.assertEqual(evidence_scope.opportunity(n, hits, k), expected)
        for args in ((4, 1, 5), (4, 1, 0), (4, 5, 2)):
            with self.assertRaises(ValueError):
                evidence_scope.opportunity(*args)
