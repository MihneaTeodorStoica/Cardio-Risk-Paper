# SPDX-License-Identifier: MIT
from collections import Counter, defaultdict
import unittest

from experiments.audit import adapters, eligibility
from experiments.audit.registry import HERE, SPECS, TASKS, decode, read_csv

DEV = HERE / 'development'


class PopulationBoundaries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rules = {(r['task'], r['rule']): r for r in read_csv(DEV / 'eligibility-rules.csv')}
        cls.probes = defaultdict(list)
        for row in read_csv(DEV / 'eligibility-probes.csv'):
            cls.probes[row['task'], row['rule']].append(row)

    def status(self, task, rule, **change):
        obs = [r for r in self.probes[task, rule] if decode(r['changes']) == change]
        sexes = {SPECS[task]['fixed']['sex']} if 'sex' in SPECS[task]['fixed'] else {0, 1}
        self.assertCountEqual([int(r['base_sex']) for r in obs], sexes)
        results = {(r['implementation'], r['wrapper']) for r in obs}
        self.assertEqual(len(results), 1)
        return results.pop()

    def test_inventory_does_not_count_unknown_population_history_as_a_pass(self):
        rows = list(read_csv(DEV / 'eligibility-summary.csv'))
        self.assertEqual([r['task'] for r in rows], list(TASKS))
        for r in rows:
            t = r['task']
            if t == 'SMART':
                self.assertEqual(r['unavailable'], 'manifest_disease')
                self.assertEqual(adapters.route([{'task': t}])[0]['status'], 'unavailable')
            else:
                self.assertIn('stable' if t == 'SMART2' else 'history', r['not_observable'].split(';'))
            reported = {key: column.replace('_', ' ') for column in
                        ('implementation', 'wrapper_only', 'neither', 'not_observable', 'unavailable', 'mixed')
                        for key in r[column].split(';') if key}
            expected = {key: rule['classification'] for (task, key), rule in self.rules.items()
                        if task == t and rule['scope'] == 'population'}
            self.assertEqual(reported, expected)
        for pair, r in self.rules.items():
            obs = self.probes[pair]
            if r['classification'] in ('not observable', 'unavailable'):
                self.assertFalse(obs)
                if r['classification'] == 'not observable':
                    self.assertTrue(r['missing_information'])
                    self.assertNotIn(r['missing_information'], SPECS[pair[0]]['fields'])
                continue
            for side in ('inside', 'outside'):
                cases = [v for v in obs if v['side'] == side]
                self.assertEqual(len(cases), int(r[side+'_n']))
                for layer in ('implementation', 'wrapper'):
                    self.assertEqual(sum(v[layer] == 'rejected' for v in cases), int(r[f'{side}_{layer}_rejected']))
            if r['scope'] == 'population':
                self.assertTrue(any(v['side'] == 'inside' and v['implementation'] == 'accepted' for v in obs))
                self.assertTrue(any(v['side'] == 'outside' for v in obs))

    def test_age_boundaries_distinguish_chart_cohort_and_validator(self):
        for t in ('Globorisk-lab', 'Globorisk-office'):
            self.assertEqual(self.status(t, 'age_max', age=74), ('accepted', 'accepted'))
            self.assertEqual(self.status(t, 'age_max', age=75), ('accepted', 'rejected'))
            self.assertEqual({decode(r['changes'])['country'] for r in self.probes[t, 'calibration']
                              if r['implementation'] == r['wrapper'] == 'rejected'},
                             {'AND', 'DMA', 'MHL', 'PSE', 'TWN', 'SSD'})
        for t in ('WHO-2019-lab', 'WHO-2019-nonlab'):
            self.assertEqual(self.status(t, 'age_ceiling', age=75), ('accepted', 'rejected'))
            self.assertEqual(self.status(t, 'age_max', age=80), ('accepted', 'rejected'))
            self.assertEqual(self.status(t, 'age_max', age=81), ('rejected', 'rejected'))
            self.assertEqual(self.rules[t, 'age_ceiling']['basis'], 'chart')
        for t in ('MESA-CHD', 'MESA-CHD-CAC'):
            self.assertEqual(self.status(t, 'age_max', age=84), ('accepted', 'accepted'))
            self.assertEqual(self.status(t, 'tool_age', age=85), ('rejected', 'rejected'))
            self.assertEqual(self.status(t, 'race', race='other'), ('rejected', 'rejected'))
        self.assertEqual(self.rules['Reynolds-Men', 'age_max']['basis'], 'cohort')
        self.assertEqual(self.status('Reynolds-Men', 'age_max', age=80), ('accepted', 'rejected'))
        self.assertEqual(self.rules['Reynolds-Women', 'age_ceiling']['basis'], 'study')
        self.assertEqual(self.status('Reynolds-Women', 'age_ceiling', age=80), ('accepted', 'rejected'))

    def test_disease_flags_do_not_establish_type_stability_or_organ_damage(self):
        t = 'SCORE2-Diabetes'
        self.assertEqual(self.status(t, 'diabetes', diabetes=0), ('accepted', 'rejected'))
        for gfr in (44, 45, 59, 60):
            self.assertEqual(self.status(t, 'egfr', egfr=gfr), ('accepted', 'accepted' if gfr == 60 else 'rejected'))
        self.assertEqual(int(self.rules[t, 'egfr']['inside_wrapper_rejected']), 4)
        for k in ('type2', 'albuminuria', 'proteinuria', 'microvascular'):
            self.assertEqual(self.rules[t, k]['classification'], 'not observable')
        for t in ('SCORE2', 'SCORE2-OP'):
            self.assertEqual(self.status(t, 'diabetes', diabetes=1), ('accepted', 'rejected'))
        off = dict.fromkeys(adapters.DISEASE, 0)
        self.assertEqual(self.status('SMART2', 'disease', **off), ('rejected', 'rejected'))
        for k in off:
            self.assertEqual(self.status('SMART2', 'disease', **(off | {k: 1})), ('accepted', 'accepted'))
        self.assertEqual(self.rules['SMART2', 'stable']['classification'], 'not observable')

    def test_selected_equation_and_raw_default_are_different_contracts(self):
        for t, sex in [('Reynolds-Men', 'female'), ('Reynolds-Women', 'male')]:
            self.assertEqual(self.status(t, 'sex', sex=sex), ('accepted', 'rejected'))
        self.assertEqual(self.status('Reynolds-Men', 'diabetes', diabetes=1), ('rejected', 'rejected'))
        self.assertEqual(self.status('Reynolds-Women', 'hba1c', diabetes=1, hba1c=None), ('rejected', 'rejected'))
        self.assertEqual(self.status('Reynolds-Women', 'hba1c', diabetes=0, hba1c=None), ('accepted', 'accepted'))
        for name in ('cac_null', 'cac_omitted'):
            self.assertEqual(self.status('MESA-CHD-CAC', name, cac=None), ('accepted', 'rejected'))
        self.assertEqual(self.status('MESA-CHD-CAC', 'cac', cac=None), ('rejected', 'rejected'))
        self.assertEqual(self.status('MESA-CHD-CAC', 'cac', cac=0), ('accepted', 'accepted'))
        self.assertEqual(self.status('QRISK3', 'townsend_omitted', townsend=None), ('accepted', 'rejected'))
        self.assertEqual(self.status('QRISK3', 'townsend', townsend=None), ('rejected', 'rejected'))

    def test_agreement_with_clinrisk_is_separate_from_nice_use(self):
        self.assertEqual(self.status('QRISK3', 'type1', diabetes='type1'), ('accepted', 'accepted'))
        self.assertEqual(self.rules['QRISK3', 'type1']['classification'], 'neither')
        self.assertEqual(self.rules['QRISK3', 'egfr']['classification'], 'not observable')
        cases = [r for r in read_csv(DEV / 'comparisons.csv')
                 if r['source'] == 'ClinRisk 2017 C' and decode(r['inputs'])['diabetes'] == 'type1']
        self.assertEqual(Counter((r['wrapper'], r['outcome']) for r in cases), {('accepted', 'agree'): 6})

    def test_range_exclusions_do_not_hide_in_range_rejections(self):
        for t in TASKS:
            if not t.startswith('PREVENT-'):
                continue
            for field, value in [('total_chol', 130), ('total_chol', 320), ('hdl_chol', 20)]:
                self.assertEqual(self.status(t, field, **{field: value}), ('accepted', 'rejected'))
            self.assertEqual(self.status(t, 'hdl_chol', hdl_chol=100), ('rejected', 'rejected'))
            self.assertEqual(self.status(t, 'bmi', bmi=39.99), ('accepted', 'accepted'))
            self.assertEqual(self.status(t, 'bmi', bmi=40), ('rejected', 'rejected'))
            for key in SPECS[t]['optional']:
                self.assertEqual(self.status(t, key, **{key: None}), ('accepted', 'accepted'))
        self.assertEqual(self.status('PCE-2013', 'sbp', sbp=201), ('accepted', 'rejected'))
        self.assertEqual(self.status('PCE-2013', 'required_measurements', sbp=None), ('rejected', 'rejected'))
        self.assertEqual(self.status('PCE-2013', 'other_race', race='other'), ('accepted', 'accepted'))
        self.assertEqual(self.rules['PCE-2013', 'ldl']['classification'], 'not observable')

    def test_a_partial_rejection_is_not_full_enforcement(self):
        self.assertEqual(eligibility._classification(4, 2, 4), 'mixed')
        self.assertEqual(eligibility._classification(4, 0, 2), 'mixed')
        self.assertEqual(eligibility._classification(0, 0, 0), 'allowed contrast')
