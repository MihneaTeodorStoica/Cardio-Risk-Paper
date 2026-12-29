# SPDX-License-Identifier: MIT
from collections import Counter
from math import log
import unittest

import numpy as np

from experiments.audit import anchor_check, anchors, check_data, faults, relations
from experiments.audit.anchor_bounds import Geometry
from experiments.audit.comparisons import TOL
from experiments.audit.registry import HERE, decode, read_csv

DEV = HERE / 'development'


class AnchoredChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = check_data.load('relation-panel.json')
        cls.clean = check_data.load('relation-example.json')
        cls.proof = check_data.load('anchor-proof.json')

    def check(self, changes, **options):
        return anchor_check.check(self.panel, self.clean, self.proof, self.clean | changes, **options)

    def test_stricter_comparison_is_a_screen_not_the_error_limit(self):
        accepted = self.check({})
        self.assertEqual((accepted['direct'], len(accepted['inferred'])), (16, 14))
        key = '0:age:74:+0'
        result = self.check({key: self.clean[key] + TOL/20})
        self.assertEqual(result['direct'], 30)
        self.assertFalse(result['numerical_exceptions'])
        self.assertFalse(result['structural_exceptions'])
        self.assertEqual(self.check({}, direct=True)['direct'], 30)

    def test_unanchored_refusal_and_near_tie_require_a_full_comparison(self):
        key = '0:equivalent:hdl_chol'
        refused = self.check({key: 'refused'})
        self.assertEqual(refused['numerical_exceptions'], {key: 'refused'})
        self.assertEqual({e['status'] for e in refused['structural_exceptions']}, {'alarm', 'blocked'})
        tie = self.check({key: self.clean[key] + TOL})
        self.assertEqual(tie['numerical_exceptions'], {key: 'indeterminate'})
        for invalid in [True, float('nan'), '9.5', -1, 200]:
            with self.assertRaises(ValueError):
                self.check({key: invalid})

    def test_unit_agreement_is_not_agreement_with_the_reference(self):
        # Two errors of 0.6 tolerance units can accumulate on the alternative path.
        first, second = '0:interior', '0:equivalent:total_chol'
        result = self.check({first: self.clean[first]+.6*TOL, second: self.clean[second]+1.2*TOL})
        self.assertFalse(any(e['kind'] == 'units' for e in result['structural_exceptions']))
        self.assertEqual(result['numerical_exceptions'], {second: 'disagree'})

    def test_two_interior_answers_do_not_fix_the_slope(self):
        changed = anchor_check.pivot(self.clean)
        for sex in ('0:', '1:'):
            self.assertAlmostEqual(changed[sex+'interior'], self.clean[sex+'interior'])
        result = self.check(changed)
        self.assertFalse(result['structural_exceptions'])
        self.assertEqual(set(result['numerical_exceptions']),
                         {k for k in changed if not k.endswith('interior') and ':equivalent:' not in k})

    def test_display_boundary_and_censoring_are_not_numerical_equality(self):
        self.assertEqual(anchors._detect(5.05, 5.2, 1e-13, '0.1', False), 'indeterminate')
        self.assertEqual(anchors._detect(5.04, 5.05, 1e-13, '0.1', False), 'disagree')
        self.assertEqual(anchors._detect(31., 65., 1e-13, '0.1', True), 'agree')
        self.assertEqual(anchors._detect(30., 31., 1e-13, '1', True), 'indeterminate')
        self.assertEqual(anchors._detect(31., 65., 1e-13, '', False), 'disagree')


class PanelIdentification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.controls = {(r['task'], r['case']): r for r in read_csv(DEV / 'comparisons.csv')
                        if r['task'] in (faults.LAB, anchors.BMI) and r['source'] == 'boundary'
                        and r['wrapper'] == 'accepted'}
        cls.proof = check_data.load('anchor-proof.json')

    def test_equation_design_agrees_with_elimination_including_singular_layouts(self):
        for task, model in self.proof['models'].items():
            g = Geometry(bmi=task == anchors.BMI)
            design = []
            for k in g.names:
                p = decode(self.controls[task, '0:'+k]['inputs'])
                design.append([1., *(log(p[f]) for f in g.levels), p['smoker'], p['diabetes'],
                               p['bp_treated']*log(p['sbp'])])
            x = np.array(design)
            for r in read_csv(DEV / 'anchor-layouts.csv'):
                if r['task'] != task:
                    continue
                names = r['anchors'].split(';')
                block = x[[g.names.index(k) for k in names]]
                rank = np.linalg.matrix_rank(block, tol=1e-10)
                self.assertEqual(rank, int(r['rank']))
                if rank == x.shape[1]:
                    gain = np.linalg.norm(x @ np.linalg.inv(block), ord=np.inf)
                    self.assertAlmostEqual(gain, float(r['gain_z']), places=8)
                    self.assertGreaterEqual(gain + 1e-9, model['gain_z'])
                else:
                    self.assertFalse(r['gain_z'])

    def test_saved_witnesses_isolate_the_omission_under_nonlinear_checks(self):
        ledger = Counter()
        base = check_data.load('relation-example.json')
        panel = check_data.load('relation-panel.json')
        for r in read_csv(DEV / 'anchor-omissions.csv'):
            task, sex, target = r['task'], r['sex'], r['omitted']
            g = Geometry(bmi=task == anchors.BMI)
            ledger[task, r['result']] += 1
            if r['result'] == 'implied':
                self.assertEqual((sex, target), ('0', 'interior'))
                self.assertLess(float(r['bound_tau']), 1)
                continue
            clean = {k: float(self.controls[task, sex+':'+k]['actual_pp']) for k in g.names}
            changes = dict(item.split('=') for item in r['offsets_tau'].split(';'))
            trial = {k: v + float(changes.get(k, 0))*TOL for k, v in clean.items()}
            b = self.proof['models'][task]['workbook_bound_pp']
            self.assertEqual([k for k in clean if abs(clean[k]-trial[k])+b > TOL], [target])
            self.assertGreater(abs(clean[target]-trial[target])-b, TOL)
            self.assertLess(g.residual(int(sex), trial), TOL)
            if task == faults.LAB:
                raw = base.copy()
                for name in raw:
                    if name.startswith(sex+':'):
                        raw[name] = trial['interior' if ':equivalent:' in name else name[2:]]
                self.assertEqual(set(relations.evaluate(raw, TOL).values()), {'pass'})
                report = anchor_check.check(panel, base, self.proof, raw)
                self.assertEqual(report['method'], 'all direct')
                self.assertEqual(report['numerical_exceptions'][sex+':'+target], 'disagree')
        self.assertEqual(ledger, {(faults.LAB, 'counterexample'): 25, (anchors.BMI, 'counterexample'): 21,
                                  (faults.LAB, 'implied'): 1, (anchors.BMI, 'implied'): 1})

    def test_an_extra_product_can_be_invisible_even_on_the_cached_bmi_cases(self):
        # At the cache's sole age/pressure combination the bracket vanishes.
        ratio = log(30/52)/log(125/145)
        separate = []
        for r in read_csv(DEV / 'comparisons.csv'):
            if r['task'] != anchors.BMI or r['wrapper'] != 'accepted':
                continue
            p = decode(r['inputs'])
            age, pressure = log(p['age']/52), log(p['sbp']/145)
            size = log(p['bmi']/29.25)
            self.assertAlmostEqual(size*(age-ratio*pressure), 0.)
            if r['source'] == 'FHS cached':
                separate.append((size*age, size*pressure))
        self.assertEqual(len(separate), 4)
        self.assertTrue(all(a and b for a, b in separate))
