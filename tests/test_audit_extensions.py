# SPDX-License-Identifier: MIT
from collections import Counter, defaultdict
from itertools import combinations
import math
import unittest

import numpy as np

from experiments.audit import (adapters, check_data, interaction_design, interaction_probes, pooled,
                               rectangles, regressions, relations, sampling)
from experiments.audit.comparisons import TOL
from experiments.audit.registry import HERE, decode, read_csv

DEV = HERE / 'development'


class InteractionDesign(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = check_data.load(rectangles.PANEL)
        cls.clean = check_data.load(rectangles.EXAMPLE)
        cls.old = defaultdict(list)
        for row in read_csv(DEV / 'comparisons.csv'):
            if row['task'].startswith('Framingham-') and row['wrapper'] == 'accepted':
                p = adapters.entered(row['task'], decode(row['inputs']), decode(row['units']))
                cls.old[row['task']].append((row, p))

    def test_minima_from_independent_float_design_and_all_one_row_deletions(self):
        # Assemble the design independently using the recorded input values, not the certificates.
        for r in read_csv(DEV / 'interaction-minima.csv'):
            task = r['task']
            mids = {'age': 52, 'sbp': 145}
            mids.update({'bmi': 29.25} if task.endswith('BMI') else {'total_chol': 225, 'hdl_chol': 60})

            def products(p):
                x = [math.log(p[k]/mid) for k, mid in mids.items()]
                return [a*b for a, b in combinations(x, 2)]

            through = ['boundary', 'FHS cached', 'paper']
            sources = {'unit pair', *through[:through.index(r['through'])+1]}
            base = [products(p) for row, p in self.old[task] if row['source'] in sources and r['sex'] in ('both', str(p['sex']))]
            extra = [products(self.panel['requests'][k]['inputs']) for k in r['first_best'].split(';')]
            rank = np.linalg.matrix_rank(base, tol=1e-10)
            n = len(base[0])
            self.assertEqual((rank, len(extra)), (int(r['old_rank']), n-rank))
            self.assertEqual(np.linalg.matrix_rank(base+extra, tol=1e-10), n)
            for i in range(len(extra)):
                self.assertEqual(np.linalg.matrix_rank(base+extra[:i]+extra[i+1:], tol=1e-10), n-1)

    def test_omitting_a_required_direction_can_pass_every_other_check(self):
        centers = dict(age=52, sbp=145, total_chol=225, hdl_chol=60, bmi=29.25)
        for w in read_csv(DEV / 'interaction-menu.csv'):
            task, sex = w['task'], w['sex']
            with self.subTest(task=task, sex=sex, direction=w['direction'], precision=w['source_precision']):
                if w['lower_calls'] == '0':
                    self.assertEqual((w['direction'], w['upper_calls']), ('age+sbp', '0'))
                    continue
                beta = {k: float(v) for k, v in (x.split('=') for x in w['coefficients'].split(';'))}

                def shifted(p, y):
                    logs = {k: math.log(p[k]/mid) for k, mid in centers.items() if k in p}
                    dz = sum(v*logs[a]*logs[b] for k, v in beta.items() for a, b in [k.split('+')])
                    return 100*(1-(1-y/100)**math.exp(dz))

                for row, p in self.old[task]:
                    if sex not in ('both', str(p['sex'])):
                        continue
                    y = float(row['actual_pp'])
                    trial = shifted(p, y)
                    if w['source_precision'] == 'paper tenths' and row['source'] == 'paper':
                        self.assertLess(abs(trial-float(row['expected_pp'])), .05)
                    else:
                        self.assertLess(abs(trial-y), TOL)
                for k, rect in self.panel['rectangles'].items():
                    if rect['task'] != task or sex not in ('both', rect['sex']):
                        continue
                    delta = shifted(self.panel['requests'][k]['inputs'], self.clean[k])-self.clean[k]
                    if k == w['target']:
                        self.assertAlmostEqual(delta, float(w['shift_pp']), delta=1e-11)
                        self.assertGreater(abs(delta), TOL)
                    elif not k.endswith(':'+w['direction']):
                        self.assertLess(abs(delta), TOL)
                self.assertEqual(w['lower_calls'], w['upper_calls'])

    def test_retained_high_fraction_and_cross_sex_bounds_cover_both_ends(self):
        # Re-express a product shift as a power on survival, independent of the inversion code.
        for w in read_csv(DEV / 'interaction-menu.csv'):
            task, sex = w['task'], w['sex']
            for k, rect in self.panel['rectangles'].items():
                if (rect['task'] != task or sex not in ('both', rect['sex']) or k == w['selected']
                        or not k.endswith(':'+w['direction'])):
                    continue
                target = self.clean[k]
                if w['selected']:
                    sources = [self.clean[w['selected']]]
                    ratio = 1.
                else:
                    sources = [float(r['actual_pp']) for r, p in self.old[task]
                               if r['case'].endswith(':high_display') and sex in ('both', str(p['sex']))]
                    ratio = math.log(30/52)*math.log(90/145)/(math.log(74/52)*math.log(190/145))
                bounds = []
                for source in sources:
                    exponents = [math.log1p(-(source+s*TOL)/100)/math.log1p(-source/100) for s in (-1, 1)]
                    ends = [100*(1-(1-target/100)**(e**ratio)) for e in exponents]
                    bounds.append(max(abs(end-target) for end in ends)/TOL)
                self.assertLess(min(bounds), float(w['untested_upper_tau']))
                self.assertLessEqual(float(w['untested_upper_tau']), 1.)

    def test_small_nonzero_minor_is_not_a_proof_of_dependence(self):
        from decimal import Decimal
        self.assertEqual(interaction_design.minor([(Decimal(0),)], [0])[0], 'dependent')
        self.assertEqual(interaction_design.minor([(Decimal('1e-27'),)], [0])[0], 'inconclusive')

    def test_all_new_joint_controls_and_their_other_projection_are_reserved(self):
        seen = sampling.Seen()
        panel = interaction_probes.reserve(seen)
        for key in panel['rectangles']:
            r = panel['requests'][key]
            task = r['task']
            row = adapters.normalize(task, adapters.entered(task, r['inputs'], r['units']))
            self.assertFalse(seen.claim({task: row}))
            other, = (t for t in sampling.relatives(task) if t != task)
            other_p = dict(r['inputs'], bmi=22, total_chol=183, hdl_chol=51)
            other_p['sex'] = int(other_p['sex'] == 'male')
            vals = {k: other_p[k] for k in adapters.FIELDS[other]}
            self.assertFalse(seen.claim({other: adapters.normalize(other, vals)}))

    def test_joint_effects_are_detected_but_arbitrary_additive_terms_cancel(self):
        # Change the intercept and an age effect: scores differ but the interaction is still absent.
        altered = {k: relations._risk(relations._linear(y)+.2+.004*self.panel['requests'][k]['inputs']['age'])
                   for k, y in self.clean.items()}
        verdicts = rectangles.evaluate(self.panel, altered)
        self.assertEqual({r['status'] for r in verdicts.values()}, {'compatible'})
        hidden = rectangles.add_hidden_pair(self.panel, altered)
        alarms = {k for k, v in rectangles.evaluate(self.panel, hidden).items() if v['status'] == 'alarm'}
        self.assertEqual(alarms, {f'bmi:{s}:{field}+bmi' for s in (0, 1) for field in ('age', 'sbp')})
        for key in self.panel['rectangles']:
            rect = self.panel['rectangles'][key]
            delta = -.23*float(rect['product'])
            changed = altered | {key: relations._risk(relations._linear(altered[key])+delta)}
            verdict = rectangles.evaluate(self.panel, changed)[key]
            self.assertEqual(verdict['status'], 'alarm')
            self.assertTrue(verdict['lower'] <= -.23 <= verdict['upper'] < 0)

    def test_display_can_hide_a_combination_without_hiding_its_precise_shift(self):
        for step in ('0.1', '1'):
            shifted = self.clean.copy()
            for row in read_csv(DEV / 'rectangle-hidden.csv'):
                if row['step_pp'] == step:
                    k = row['pair']
                    dz = float(row['coefficient'])*float(self.panel['rectangles'][k]['product'])
                    shifted[k] = relations._risk(relations._linear(shifted[k])+dz)
            self.assertEqual({v['status'] for v in rectangles.evaluate(self.panel, shifted).values()}, {'alarm'})
            for k, original in self.clean.items():
                self.assertEqual(rectangles.display(original, step, False), rectangles.display(shifted[k], step, False))

    def test_closed_display_bins_censoring_and_refusal_are_not_exact_observations(self):
        key = 'bmi:0:age+sbp'
        constant = dict.fromkeys(self.clean, 5.)
        # A common latent 5.05 is allowed at a rounding tie for both displays.
        shown = constant | {key: 5.1}
        self.assertEqual(rectangles.evaluate(self.panel, shown, '0.1')[key]['status'], 'compatible')
        self.assertEqual(rectangles.evaluate(self.panel, shown)[key]['status'], 'alarm')
        censored = rectangles.evaluate(self.panel, constant | {key: '>30'}, '1', cap=True)[key]
        self.assertEqual(censored['status'], 'alarm')
        self.assertIsNone(censored['upper'])
        for value in (0, 100, '>30'):
            verdict = rectangles.evaluate(self.panel, dict.fromkeys(constant, value), '1', cap=value == '>30')
            self.assertEqual(verdict[key]['status'], 'unbounded')
        refused = rectangles.evaluate(self.panel, constant | {'bmi:0:center': 'refused'})
        self.assertEqual({k for k, v in refused.items() if v['status'] == 'blocked'},
                         {k for k in refused if k.startswith('bmi:0:')})
        for value in (None, float('nan'), False, -1, 101, 2.45, '>30'):
            with self.assertRaises(ValueError):
                rectangles.evaluate(self.panel, constant | {key: value}, '0.1')


class HistoricalStrategies(unittest.TestCase):
    def test_unscored_input_is_not_a_numerical_change_or_a_match(self):
        rows = {(r['outcome'], r['case']): r for r in read_csv(pooled.RECEIPT)}
        for outcome in pooled.OUTCOMES:
            for sex in ('0', '1'):
                for name in ('NULL', 'omitted'):
                    row = rows[outcome, sex+':'+name]
                    self.assertEqual((row['parent'], row['paired_change']), ('missing BMI error', ''))
                    if outcome == 'hf':
                        self.assertEqual((row['merge'], row['merge_vs_center']), ('missing BMI error', ''))
                    else:
                        self.assertEqual((row['merge'], row['merge_vs_center']), ('scored', '0'))
                na = rows[outcome, sex+':NA']
                self.assertEqual((na['parent'], na['merge'], na['paired_change']), ('NA result', 'NA result', ''))
                measured = rows[outcome, sex+':bmi:18.5:+0']
                self.assertEqual((measured['paired_change'], measured['merge_vs_center']), ('0', str(int(outcome == 'hf'))))
        with self.assertRaises(ValueError):
            pooled._score('NaN')

    def test_uniform_four_case_probability_counts_are_exact_even_with_repeated_branches(self):
        branches = dict(enumerate(regressions.BRANCHES*2))
        for flags in ({0, 1, 2, 4}, {1, 2, 3, 4, 5, 6}, set(), set(branches)):
            counts = Counter()
            for ids in combinations(branches, 4):
                groups = {branches[i] for i in ids if i in flags}
                counts['subsets'] += 1
                counts['any_alarm'] += bool(groups)
                counts['all_branches'] += len(groups) == 4
            self.assertEqual(regressions.uniform(branches, flags), dict(counts))

    def test_rounding_can_mask_or_create_a_visible_change(self):
        self.assertEqual(regressions.signal(5., 5.04, 5., 5.), 'internal')
        self.assertEqual(regressions.signal(5., 5.+TOL/2, 5., 5.1), 'public')
        self.assertEqual(regressions.signal(0., TOL, 0., 0.), 'quiet')

    def test_releases_keep_controls_separate_and_require_both_diabetes_states(self):
        for row in read_csv(DEV / 'release-tests.csv'):
            self.assertEqual(int(row['paired'])+int(row['both_refused']), int(row['calls']))
            affected = row['task'].endswith(('-HbA1c', '-full')) and row['comparison'] == 'correction'
            if not affected or row['strategy'] == 'absent':
                self.assertEqual(row['changes'], '0')
            elif row['strategy'] == 'measured' and row['resolution'] == 'internal':
                self.assertEqual((row['changes'], row['flagged_branches']), ('4', '4'))
            elif row['strategy'] == 'age extremes':
                self.assertLessEqual(int(row['flagged_branches']), 2)
