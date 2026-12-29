# SPDX-License-Identifier: MIT
import unittest

from experiments.audit import check_data, population_check
from experiments.audit.registry import HERE, TASKS, decode, read_csv

DEV = HERE / 'development'


class PopulationChecker(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec = check_data.load('population-spec.json')

    def assess(self, task, **facts):
        return population_check.evaluate(self.spec, task, facts)

    def test_all_observable_probes_against_their_source_condition_not_the_study_wrapper(self):
        seen = set()
        for row in read_csv(DEV / 'eligibility-probes.csv'):
            task, key = row['task'], row['rule']
            if key not in self.spec['tasks'][task]['rules']:
                continue
            verdict = self.assess(task, **decode(row['changes']))
            self.assertEqual(verdict['rules'][key], 'pass' if row['side']=='inside' else 'fail', row)
            seen.add((task, key))
        self.assertEqual(len(seen), 70)

    def test_calculator_fields_alone_cannot_certify_any_task(self):
        self.assertEqual(set(self.spec['tasks']), set(TASKS))
        for task, entry in self.spec['tasks'].items():
            self.assertEqual(self.assess(task)['status'], 'unknown')
            if task == 'SMART':
                self.assertEqual(self.assess(task)['implementation'], 'unavailable')
                continue
            fields = entry['fields']
            history = [k for k in fields if k.startswith('prior_') or k=='clinical_stability']
            self.assertEqual(len(history), 1)
            self.assertEqual(fields[history[0]]['origin'], 'additional')
        self.assertEqual(self.assess('Framingham-CVD-labs', age=52, prior_cvd=None)['missing'], ['prior_cvd'])
        self.assertEqual(self.assess('Framingham-CVD-labs', age=52, prior_cvd=0)['status'], 'eligible')
        self.assertEqual(self.assess('Framingham-CVD-labs', age=75)['status'], 'ineligible')
        self.assertEqual(self.assess('WHO-2019-lab', age=80, prior_cvd=0)['status'], 'eligible')

    def test_nice_condition_does_not_rewrite_the_equation_or_cohort(self):
        facts = dict(age=52, prior_cvd=0, statin=0, egfr=60, albuminuria=0, inherited_lipid_disorder=0)
        negative = self.assess('QRISK3', diabetes='type1', **facts)
        self.assertEqual(negative['by_basis']['guideline'], 'ineligible')
        self.assertEqual(negative['by_basis']['cohort'], 'eligible')
        self.assertEqual(self.assess('QRISK3', diabetes='type2', **facts)['status'], 'eligible')
        for change, expected in [({'statin': 1}, 'ineligible'), ({'egfr': 59.99}, 'ineligible'),
                                 ({'albuminuria': None}, 'unknown'), ({'inherited_lipid_disorder': 1}, 'ineligible')]:
            self.assertEqual(self.assess('QRISK3', diabetes='none', **(facts | change))['status'], expected)

    def test_combined_renal_restrictions_and_incomplete_type_information(self):
        t = 'SCORE2-Diabetes'
        base = dict(age=50, diabetes=1, prior_cvd=0, microvascular_sites=2, diabetes_type='type2')
        for gfr, uacr, status in [(44.99, None, 'ineligible'), (45, 29.99, 'eligible'), (45, 30, 'ineligible'),
                                  (59.99, 300, 'ineligible'), (60, 300, 'eligible'), (60, 300.01, 'ineligible'),
                                  (45, None, 'unknown'), (60, None, 'unknown')]:
            self.assertEqual(self.assess(t, **base, egfr=gfr, uacr=uacr)['status'], status)
        result = self.assess(t, **base, egfr=50)
        self.assertEqual(result['missing'], ['uacr'])
        self.assertEqual(result['rules']['albuminuria'], result['rules']['proteinuria'])
        for change, expected in [({'diabetes_type': None}, 'unknown'), ({'diabetes_type':'type1'}, 'ineligible'),
                                 ({'microvascular_sites': 3}, 'ineligible')]:
            self.assertEqual(self.assess(t, **(base | change), egfr=62, uacr=29)['status'], expected)

    def test_shared_disease_history_and_distinct_source_meanings(self):
        self.assertEqual(self.assess('SMART2', age=45, cad=1)['missing'], ['clinical_stability'])
        self.assertEqual(self.assess('SMART2', age=45, cad=0, clinical_stability=1)['status'], 'unknown')
        self.assertEqual(self.assess('SMART2', age=45, aaa=1, clinical_stability=1)['status'], 'eligible')
        self.assertEqual(self.assess('SMART2', cad=0, cerebrovascular=0, pad=0, aaa=0)['status'], 'ineligible')
        self.assertEqual(self.assess('PCE-2013', ldl_chol=190)['status'], 'ineligible')
        self.assertEqual(self.assess('PCE-2013', age=40, ldl_chol=189, prior_ascvd=0)['status'], 'eligible')
        self.assertEqual(self.assess('PREVENT-HF', age=52)['missing'], ['prior_ascvd_or_heart_failure'])

    def test_unknown_is_not_a_catch_all_for_malformed_facts(self):
        for facts in ({'age': 50.1}, {'age': True}, {'age': '45'}, {'prior_cvd': False}, {'prior_cvd': 2}, {'CVD': 0}):
            with self.assertRaises(ValueError):
                self.assess('Framingham-CVD-labs', **facts)
        for text in ('{"x":0,"x":1}', '{"x":NaN}', '{"x":1e999}', '[]'):
            with self.assertRaises(ValueError):
                check_data.decode(text)
        with self.assertRaises(ValueError):
            self.assess('SCORE2-Diabetes', diabetes=0, diabetes_type='type2')
        with self.assertRaises(ValueError):
            self.assess('QRISK3', diabetes=1)
        with self.assertRaises(ValueError):
            self.assess('SMART-REACH', age=50)
