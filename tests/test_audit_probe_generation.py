# SPDX-License-Identifier: MIT
from fractions import Fraction
from math import inf, log, expm1, log1p, nextafter
import unittest

from experiments.audit import (adapters, controls, eligibility, population_spec, probe_check,
                               probe_audit, probe_factory, probe_history, probe_plan, sampling)
from experiments.audit.registry import read_json


class GeneratedInputs(unittest.TestCase):
    def test_missing_null_measured_zero_and_positive_calcium_are_distinct(self):
        task = 'MESA-CHD-CAC'
        cases = probe_factory.catalog(task)
        center = cases['0:center']['inputs']
        states = {p['inputs'].get('cac', 'absent'): p['accepted'] for p in cases.values()
                  if {k: v for k, v in p['inputs'].items() if k != 'cac'} ==
                  {k: v for k, v in center.items() if k != 'cac'}}
        self.assertEqual([states[k] for k in ('absent', None, 0, 1000, nextafter(0, -inf))],
                         [False, False, True, True, False])
        self.assertEqual(len(cases), len({tuple(sorted(c['inputs'].items())) for c in cases.values()}))

    def test_open_bmi_and_knot_neighbors_include_joint_and_single_changes(self):
        task = 'PREVENT-HF'
        seen = sampling.Seen()
        cases = probe_factory.catalog(task, seen)
        center = cases['1:center']['inputs']
        single = {c['inputs']['bmi']: c['accepted'] for c in cases.values()
                  if 'bmi' in c['inputs'] and center | {'bmi': c['inputs']['bmi']} == c['inputs']}
        self.assertEqual([single[x] for x in (nextafter(40, -inf), 40, nextafter(40, inf))], [True, False, False])
        self.assertTrue(all(single[x] for x in (nextafter(30, -inf), 30, nextafter(30, inf))))
        for age in (center['age'], 79):
            for bmi in (center['bmi'], nextafter(40, -inf)):
                request = center | dict(age=age, bmi=bmi)
                self.assertIn(request, [r['inputs'] for r in cases.values() if r['accepted']])
                row = adapters.normalize(task, adapters.entered(task, request, controls.units(task)))
                self.assertFalse(seen.claim({task: row}))
                other = 'PREVENT-ASCVD'
                self.assertFalse(seen.claim({other: adapters.normalize(other, adapters.entered(other, request, controls.units(other)))}))

    def test_structural_conflicts_are_stress_not_normal_inputs(self):
        rows = probe_factory.catalog('QRISK3')
        self.assertFalse(rows['0:conflict:diabetes']['accepted'])
        self.assertFalse(any(c['inputs']['erectile_dysfunction'] for c in rows.values()
                             if c['accepted'] and c['inputs']['sex'] == 'female'))
        diabetic = probe_factory.catalog('SCORE2-Diabetes')
        self.assertFalse(diabetic['0:diagnosis:1']['accepted'])
        self.assertTrue(all(r['inputs']['age_at_diabetes_diagnosis'] <= r['inputs']['age']
                            for r in diabetic.values() if r['accepted']))

    def test_eligibility_intersection_respects_both_open_sides(self):
        spec = population_spec.build(eligibility.Audit().rules)
        values = {(r['inputs'].get('egfr'), r['inputs'].get('uacr')): r['expected']
                  for r in probe_factory.intake(spec, 'SCORE2-Diabetes') if r['case'].startswith('egfr:')}
        low = nextafter(60, -inf)
        self.assertEqual(values[low, 30], 'ineligible')
        self.assertEqual(values[low, nextafter(30, -inf)], 'eligible')
        self.assertEqual(values[60, 30], 'eligible')
        self.assertEqual(values[60, nextafter(300, inf)], 'ineligible')

    def test_separation_is_maximal_on_finite_valid_menu_and_cut_is_nearest(self):
        task = 'MESA-CHD'
        cases = probe_factory.catalog(task)
        bank = probe_plan.project(task, cases)
        valid = [r['inputs'] for r in cases.values() if r['kind'] == 'valid']
        x = adapters.probe(task, valid, controls.units(task))
        deltas = [abs(v + 100*expm1(log1p(-v/100)*log(.9996)/log(.99963))) for v in x if v is not None]
        goal, = bank['goals']
        self.assertAlmostEqual(goal['distance_pp'], max(deltas), places=11)
        self.assertIn(goal['case'], bank['requests'])
        task = 'PCE-2013'
        cases = probe_factory.catalog(task)
        bank = probe_plan.project(task, cases, allowed={'race': ('white',)})
        valid = [r['inputs'] for r in cases.values() if r['kind'] == 'valid' and r['inputs']['race'] == 'white']
        x = adapters.probe(task, valid, controls.units(task))
        self.assertTrue(all(p['race'] == 'white' for p in bank['requests'].values()))
        for goal in bank['goals']:
            if goal['kind'] == 'cut':
                self.assertEqual(goal['distance_pp'], min(abs(v-goal['other_pp']) for v in x if v is not None))

    def test_high_pressure_is_not_a_separately_recorded_history_flag(self):
        panels = dict(probe_history.panels(probe_history.sources_reviewed()))
        cases = probe_history.diagnostics({'panels': panels})
        for task in ('SCORE2', 'SCORE2-OP'):
            case = cases[task+' marked']
            panel = panels[case['panel']]
            for stage in ('parent', 'fixed'):
                ordinary = probe_history.arguments(panel, case['inputs'], stage)
                self.assertGreaterEqual(ordinary['sbp'], 180)
                self.assertNotIn('severeRiskFactor', ordinary)
                self.assertEqual(ordinary | {'severeRiskFactor': True}, case['arguments'])
                missing = probe_history.arguments(panel, case['inputs'] | {'sbp': None}, stage)
                self.assertIsNone(missing['sbp'])

    def test_unselected_cases_and_separate_witnesses_are_excluded_from_sampling(self):
        seen = sampling.Seen()
        probe_audit.reserve(seen)
        task = 'Framingham-CVD-labs'
        catalog = probe_factory.catalog(task)
        selected = probe_plan.project(task, catalog)['requests'].values()
        other = next(r['inputs'] for r in catalog.values() if r['kind'] == 'valid' and r['inputs'] not in selected)
        requests = [(task, other)]
        for case in read_json(probe_history.SELECTION)['diagnostics'].values():
            if case['task']:
                requests.append((case['task'], case['inputs']))
        for task, p in requests:
            row = adapters.normalize(task, adapters.entered(task, p, controls.units(task)))
            self.assertFalse(seen.claim({task: row}))

    def test_point_table_preserves_the_published_hdl_band_and_pressure_parser_refuses_truncation(self):
        panels = dict(probe_history.panels(probe_history.sources_reviewed()))
        cases = probe_history.diagnostics({'panels': panels})
        lipid = cases['published HDL']['arguments']
        self.assertTrue(1.2 <= lipid['hdl_cholesterol'] < 1.3)
        self.assertTrue(5.2 <= lipid['total_cholesterol'] < 6.2)
        centered = cases['zero age products']
        self.assertAlmostEqual(float(centered['arguments']['hdl']), 1.3)
        self.assertAlmostEqual(float(centered['arguments']['cht']), 6)
        with self.assertRaisesRegex(ValueError, 'unsupported'):
            probe_history.arguments(panels[centered['panel']], centered['inputs'] | {'sbp': 120.5}, 'fixed')


class PairedChanges(unittest.TestCase):
    def test_refusals_nonfinite_display_and_software_tolerance(self):
        for a, b, label in [(None, None, 'both unscored'), ('nonfinite display', None, 'lost'),
                            (None, 0, 'gained'), (0, 1e-6, 'same'), (0, nextafter(1e-6, inf), 'up')]:
            self.assertEqual(probe_check.change('score', a, b), label)
        for value in (float('nan'), 'crash', False, -1):
            with self.assertRaises(ValueError):
                probe_check.change('score', value, None)
        self.assertEqual(probe_check.change('band', 'low', 'high'), 'changed label')

    def test_one_call_per_pair_and_outcomes_cannot_select_inputs(self):
        pool = dict(task='example', calls=[dict(call=str(i), sex='male', direction=(), boundary='',
                    requires='', check='scalar', flags_units='') for i in range(6)],
                    requests={str(i): {'age': 50+i} for i in range(6)}, omitted=[])
        panel = dict(cohort='test', repository='example', patch='a', kind='arithmetic', role='repair',
                     field='score', menus={'generated': 'test'})
        data = dict(budgets=[5], banks={'test': pool}, panels={'comparison': panel})
        stamp = probe_check.selection(data)
        answers = {'comparison': {str(i): [1, 2 if i == 5 else 1] for i in range(6)}}
        def stats():
            return {r['strategy']: r for r in probe_check.evaluate(data, answers, stamp)['probe-summary']}
        summary = stats()
        self.assertEqual(summary['ordered']['mean_calls'], '5')
        self.assertEqual(summary['ordered']['detection'], '0')
        self.assertEqual(Fraction(summary['balanced']['detection']), Fraction(5, 6))
        answers['comparison']['0'] = [0, 1]
        self.assertEqual(stats()['ordered']['mean_calls'], '1')
        pool['calls'].reverse()
        with self.assertRaisesRegex(ValueError, 'coverage'):
            stats()
        pool['calls'].reverse()
        del answers['comparison']['2']
        with self.assertRaisesRegex(ValueError, 'missing'):
            stats()

    def test_branches_then_patches_then_repository_weights(self):
        rows = [dict(cohort='new', repository=repo, patch=patch, role='repair', kind='arithmetic',
                     calls=5, menu='generated', strategy='ordered', detection=value, mean_calls=5, changed=value)
                for repo, patch, value in [('A', 'x', 0), ('A', 'x', 1), ('A', 'y', 0), ('B', 'z', 1)]]
        overall = next(r for r in probe_check.averages(rows) if r['group'] == 'repairs')
        self.assertEqual((overall['detection'], overall['equal_repository']), ('1/2', '5/8'))
        self.assertEqual((overall['omit_one_low'], overall['omit_one_high']), ('1/4', '1'))
