# SPDX-License-Identifier: MIT
from collections import defaultdict
import contextlib
from functools import partial
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from experiments.audit import adapters, bundle, controls, gates, preventr, recalculate, registry, smart_original, sources, versions, worked, workbook
from experiments.audit.__main__ import main
from experiments.audit.comparisons import compare, record
from experiments.audit.registry import HERE, TASKS, FIELDS, MARGINS, PROTOCOL, cleared, decode, read_csv, read_json


class Routing(unittest.TestCase):
    def test_inventory_and_all_routes(self):
        self.assertEqual(len(TASKS), 32)
        self.assertTrue(all(r['status'] == 'not established' for r in MARGINS.values()))
        records = [dict(task=t, **controls.control(t)) if FIELDS[t] else {'task': t} for t in TASKS]
        results = adapters.route(records + [records[0], {'task': 'qrisk3'}])
        self.assertEqual([x['task'] for x in results[:-2]], list(TASKS))
        self.assertEqual(results[0], results[-2])
        self.assertEqual(results[-1]['status'], 'unsupported_task')
        for r in results[:-2]:
            if r['task'] == 'SMART':
                self.assertEqual(r['status'], 'unavailable')
                self.assertIsNone(r['risk_percent'])
            else:
                self.assertEqual(r['status'], 'ok', r['task'])
                self.assertTrue(0 <= r['risk_percent'] <= 100)

    def test_zero_is_not_missing_and_inputs_are_strict(self):
        t = 'MESA-CHD-CAC'
        x = dict(task=t, **controls.control(t))
        x.pop('cac')
        zero, missing, null, absent, positive = adapters.route([
            dict(x, cac=0), x, dict(x, cac=None), dict(x, task='MESA-CHD'), dict(x, cac=260)])
        for rejected in (missing, null):
            self.assertEqual((rejected['status'], rejected['risk_percent']), ('invalid_input', None))
        self.assertTrue(all(r['status'] == 'ok' for r in (zero, absent, positive)))
        self.assertNotEqual(zero['risk_percent'], absent['risk_percent'])
        self.assertGreater(positive['risk_percent'], zero['risk_percent'])
        bad = [dict(x, cac=1, **change) for change in [dict(sex=True), dict(sex='1'), dict(race=0.),
               dict(units={'total_chol': 'mmol/L'}), dict(age=np.nan), dict(sbp=np.inf), dict(hdl_chol=200)]]
        del bad[-1]['age']
        for t, change in [('SMART2', dict.fromkeys(adapters.DISEASE, 0)), ('QRISK3', {'erectile_dysfunction': 1}),
                          ('SCORE2-Diabetes', {'age_at_diabetes_diagnosis': 65}), ('Reynolds-Men', {'diabetes': 1}),
                          ('Reynolds-Women', {'diabetes': 1, 'hba1c': None}), ('QRISK3', {'diabetes': 3})]:
            bad.append(dict(task=t, **(controls.control(t) | change)))
        self.assertTrue(all(x['status'] == 'invalid_input' and x['risk_percent'] is None for x in adapters.route(bad)))
        with self.assertRaises(ValueError):
            adapters.convert('total_chol', 4, 'mg/L', 'mg/dL')
        with self.assertRaises(ValueError):
            adapters.route([dict(x, cac=0)], lambda t, r: [float('nan')])

    def test_limits_and_displays(self):
        self.assertEqual(worked.interval(4.99, 5., .1, [5]), ('indeterminate', 0))
        self.assertEqual(worked.interval(5.05, 5., .1)[0], 'indeterminate')
        self.assertEqual(versions.rounded(4.95), 5)
        self.assertEqual(compare(5., None, 'full')[0], 'reference rejected')
        self.assertEqual(compare(None, 5., 'full')[0], 'implementation rejected')
        self.assertEqual(compare(None, None, 'full')[0], 'both rejected')
        self.assertEqual(gates.resolution(TASKS), [])


class Gates(unittest.TestCase):
    def test_a_shared_checkpoint_requires_compatible_terms_and_no_held_use(self):
        left, right = TASKS[:2]
        entry = dict(approved=True, reviewer='test fixture', date='2026-01-01', domain='test domain',
                     score_generation='local', synthetic_scores='numbers only', training='local labels',
                     trained_weights='parameters', release_terms='test terms', joint_terms='same terms')
        decisions = {left: entry, right: entry | {'joint_terms': 'incompatible terms'}}
        cfg = PROTOCOL | {'reference': PROTOCOL['reference'] | {'cleared_outputs': decisions}}
        with self.assertRaisesRegex(ValueError, 'inconsistent joint'):
            registry.check_decisions(cfg, MARGINS, registry.USE_STATUS)
        decisions[right] = entry
        for use in ('score_generation', 'synthetic_scores', 'training', 'trained_weights'):
            status = registry.USE_STATUS | {right: registry.USE_STATUS[right] | {use: 'hold'}}
            with self.subTest(use=use), self.assertRaisesRegex(ValueError, 'unresolved rights for '+use):
                registry.check_decisions(cfg, MARGINS, status)
        self.assertEqual([t for t in decisions if cleared(t, cfg)], [left, right])

    def test_partial_permissions_cannot_authorize_a_shared_fit(self):
        t = 'Framingham-CVD-labs'
        entry = dict(approved=True, reviewer='test reviewer', date='2026-01-01', domain='test domain',
                     score_generation='local numeric calculation', synthetic_scores='score basis',
                     training='training basis', trained_weights='model basis',
                     release_terms='test data and weights terms', joint_terms='same joint terms')
        cfg = PROTOCOL | {'reference': PROTOCOL['reference'] | {'cleared_outputs': {t: entry}}}
        self.assertTrue(cleared(t, cfg))
        self.assertFalse(cleared('Framingham-CVD-BMI', cfg))
        for bad in (None, {}, True, entry | {'approved': False}, entry | {'training': ' '},
                    entry | {'score_generation': ''}, entry | {'joint_terms': ' '},
                    entry | {'date': 'not a date'}, {k: v for k, v in entry.items() if k != 'trained_weights'}):
            cfg['reference']['cleared_outputs'][t] = bad
            with self.subTest(entry=bad), self.assertRaises(ValueError):
                cleared(t, cfg)

    def test_closed_before_drawing(self):
        with tempfile.TemporaryDirectory() as tmp, patch('experiments.audit.sampling.draw_partition', side_effect=AssertionError):
            root = Path(tmp)
            base = root / 'experiments/audit'
            base.mkdir(parents=True)
            bundle.write_json(base / 'protocol.json', PROTOCOL | {'status': 'draft', 'freeze_utc': None})
            dest = root / 'not-created'
            with patch.object(gates, 'check_protocol', partial(gates.check_protocol, root)):
                for cmd in ('references', 'run'):
                    args = [cmd, '--output', str(dest)] + (['--references', tmp] if cmd == 'run' else [])
                    with contextlib.redirect_stderr(io.StringIO()) as errors, self.assertRaises(SystemExit):
                        main(args)
                    self.assertIn('draft protocol', errors.getvalue())
                    self.assertFalse(dest.exists())
            frozen = PROTOCOL | {'status': 'frozen', 'freeze_utc': '2020-01-01T00:00:00Z'}
            bundle.write_json(base / 'protocol.json', frozen)
            with self.assertRaises(FileNotFoundError):
                gates.check_protocol(Path(tmp))
            bundle.write_json(base / 'protocol-lock.json', {'sha256': {}})
            with patch.object(gates, 'files', return_value={'a': 'digest'}), self.assertRaisesRegex(ValueError, 'stale'):
                gates.check_protocol(Path(tmp))
            lock = dict(tag=gates.TAG, freeze_utc=frozen['freeze_utc'], sha256={'a': 'digest'})
            bundle.write_json(base / 'protocol-lock.json', lock)
            with patch.object(gates, 'files', return_value=lock['sha256']), self.assertRaisesRegex(ValueError, 'predates'):
                gates.check_protocol(Path(tmp), embedded=gates.encoded(lock))

    def test_output_and_source_guards(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            f = base / 'cvd_risk/a.csv'
            f.parent.mkdir()
            f.write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                sources.check_installed(base, {'cvd_risk/a.csv': '0'*64})
            link = base / 'alias'
            link.symlink_to(f.parent)
            for dest in (link / 'nested', f.parent):
                with self.assertRaises(ValueError), bundle.stage(dest):
                    self.fail('accepted unsafe destination')
            with self.assertRaises(ValueError), bundle.stage(base / 'nested', base):
                self.fail('accepted overlapping destination')
            self.assertEqual(f.read_bytes(), b'changed')


class Development(unittest.TestCase):
    def test_equation_checks_cannot_waive_source_disagreements(self):
        root = HERE / 'development'
        checks = list(read_csv(root / 'reconciliation.csv'))
        self.assertEqual(sum(int(r['n']) for r in checks), 2680)
        self.assertTrue(all(int(r['over_tolerance']) == 0 and
                            float(r['max_abs_pp']) <= PROTOCOL['agreement']['tolerance_pp'] for r in checks))
        conflicts = {r['task'] for r in read_csv(root / 'coverage.csv') if r['status'] == 'conflicted'}
        self.assertEqual(conflicts, {r['task'] for r in checks} - {'MESA-CHD-CAC'})
        for task, misses, changed in [('SCORE2', (3, 7), 4), ('SCORE2-OP', (172, 172), 0)]:
            rows = [r for r in checks if r['task'] == task]
            self.assertEqual({r['scope'] for r in rows}, {'male', 'female'})
            self.assertEqual(tuple(sum(int(r[k]) for r in rows) for k in ('article_misses', 'guideline_misses')), misses)
            self.assertEqual(sum(int(r['different_cells']) for r in rows), changed)
            for r in rows:
                self.assertEqual(r['article_scales_only'], str(task == 'SCORE2'))
                self.assertEqual(r['article_scales_and_slopes'], 'True')
                self.assertEqual(r['guideline_scales_and_slopes'], str(task == 'SCORE2-OP'))

    def test_mesa_printed_equation_is_not_a_developer_response(self):
        root = HERE / 'development'
        by_task = {r['task']: r for r in read_csv(root / 'coverage.csv')}
        rows = [r for r in read_csv(root / 'comparisons.csv') if r['source'].startswith('MESA ')]
        for t, value, status, outcome in [('MESA-CHD', 8.613654195, 'conflicted', 'disagree'),
                                          ('MESA-CHD-CAC', 3.058977250, 'partial', 'compatible')]:
            observed = {(r['source'], r['case']): r for r in rows if r['task'] == t}
            fig = observed['MESA Figure 2', 'McClelland 2015 Figure 2']
            self.assertEqual((by_task[t]['status'], by_task[t]['strongest']), (status, 'published example'))
            self.assertEqual((fig['outcome'], fig['same_version']), (outcome, '1'))
            self.assertNotIn('MESA API', {source for source, _ in observed})
            self.assertAlmostEqual(float(fig['actual_pp']), value, places=7)
            p = decode(fig['inputs'])
            self.assertEqual(p.get('cac'), 0 if t.endswith('-CAC') else None)
            self.assertEqual(versions.rounded(worked.mesa(t, p, coarse=True)), float(fig['expected_pp']))
            if t == 'MESA-CHD':
                self.assertLess(worked.mesa(t, p, edge=1), float(fig['expected_pp'])-.05)
            age = observed['MESA age stress', '1']
            self.assertEqual((age['implementation'], age['reference']), ('rejected', 'not observed'))
            low = observed['MESA Table 2', '17']
            self.assertEqual((low['wrapper'], low['outcome']), ('rejected', 'agree'))
            self.assertTrue(low['inputs'].startswith('external:'))
            self.assertEqual(low['expected_pp'], '')

    def test_later_mesa_examples_refute_a_universal_four_decimal_rule(self):
        root = HERE / 'development'
        rows = {(r['task'], r['source']): r for r in read_csv(root / 'display-bounds.csv')}
        for t in ('MESA-CHD', 'MESA-CHD-CAC'):
            original, later = (rows[t, 'MESA Figure '+n] for n in ('2', '6'))
            self.assertEqual((original['four_decimal_survival_misses'], later['four_decimal_survival_misses']), ('0', '2'))
            self.assertEqual(later['within_precision'], 'True')
            if t == 'MESA-CHD':
                self.assertLess(float(original['joint_upper']), float(later['joint_lower']))
                self.assertEqual(later['nearest_misses'], '1')
            else:
                self.assertEqual(later['nearest_misses'], '0')
        positive, = [r for r in read_csv(root / 'comparisons.csv') if r['task'] == 'MESA-CHD-CAC'
                     and r['source'] == 'MESA Figure 6' and decode(r['inputs'])['cac'] == 260]
        self.assertEqual((positive['outcome'], positive['same_version']), ('compatible', '0'))
        self.assertAlmostEqual(float(positive['actual_pp']), 7.55203344, places=7)

    def test_archived_mesa_rejection_and_zero_are_not_calcium_evidence(self):
        root = HERE / 'development'
        bounds = {(r['task'], r['source']): r for r in read_csv(root / 'display-bounds.csv')}
        archive = 'MESA archived displays'
        records = {(r['task'], r['case']): r for r in read_csv(root / 'comparisons.csv') if r['source'] == archive}
        for t, misses in [('MESA-CHD', 6), ('MESA-CHD-CAC', 0)]:
            row = bounds[t, archive]
            self.assertEqual((row['n'], int(row['nearest_misses'])), ('11', misses))
            self.assertEqual(records[t, '9']['outcome'], 'implementation rejected')
            self.assertEqual(records[t, '9']['reference'], 'accepted')
            self.assertEqual(bounds[t, 'MESA Figure 2']['cac_slope_lower'], '')
        self.assertTrue(all(r['same_version'] == '0' and r['inputs'].startswith('external:')
                            and not r['expected_pp'] and not r['actual_pp'] for r in records.values()))
        t = 'MESA-CHD-CAC'
        high = records[t, '7']
        self.assertEqual((high['wrapper'], high['outcome']), ('rejected', 'compatible'))
        row = bounds[t, archive]
        self.assertEqual(row['positive_cac_n'], '8')
        self.assertAlmostEqual(float(row['cac_slope_lower']), .27410755, places=7)
        self.assertAlmostEqual(float(row['cac_slope_upper']), .27431223, places=7)
        self.assertLess(float(row['cac_slope_lower']), worked.CAC_SLOPE)
        self.assertGreater(float(row['cac_slope_upper']), worked.CAC_SLOPE)
        self.assertEqual(bounds[t, 'MESA Figure 6']['positive_cac_n'], '1')
        eligible = bounds[t, 'MESA archived displays (within wrapper)']
        self.assertEqual((eligible['n'], eligible['nearest_misses'], eligible['positive_cac_n']), ('10', '0', '7'))
        self.assertAlmostEqual(float(eligible['cac_slope_lower']), float(row['cac_slope_lower']))
        self.assertAlmostEqual(float(eligible['cac_slope_upper']), .27462410, places=7)
        self.assertGreater(float(eligible['cac_slope_upper']), float(row['cac_slope_upper']))

    def test_pce_workbook_and_estimator_are_not_the_printed_equation(self):
        root = HERE / 'development'
        rows = list(read_csv(root / 'pce-versions.csv'))
        self.assertEqual(sum(int(r['n']) for r in rows), 20000)
        self.assertEqual(sum(int(r['n']) for r in rows if r['age'] == 'fractional'), 15852)
        self.assertTrue(all(float(r['cook_max_abs_pp']) <= 1e-6 and r['cook_over_tolerance'] == '0' for r in rows))
        for basis, up, down in [('printed_to_plus', 0, 12), ('printed_to_omnibus', 0, 15), ('plus_to_omnibus', 1, 4)]:
            self.assertEqual(sum(int(r[basis+'_up']) for r in rows), up)
            self.assertEqual(sum(int(r[basis+'_down']) for r in rows), down)
        self.assertEqual({(r['sex'], r['race']) for r in rows if int(r['printed_to_plus_down'])},
                         {('female', 'african_american')})
        eligible = [r for r in rows if r['wrapper'] == 'accepted']
        self.assertEqual(sum(int(r['n']) for r in eligible), 4081)
        for basis in ('printed_to_plus', 'printed_to_omnibus'):
            self.assertEqual(sum(int(r[basis+'_down']) for r in eligible), 4)
        self.assertEqual({r['age'] for r in rows if int(r['plus_to_omnibus_up']) or int(r['plus_to_omnibus_down'])},
                         {'fractional'})
        replay, = [r for r in read_csv(recalculate.RECEIPT) if r['task'] == 'PCE-2013']
        self.assertEqual((replay['scored'], replay['prior_misses'], replay['current_misses'],
                          replay['matched_misses']), ('4', '1', '4', '0'))
        self.assertLess(float(replay['max_abs_matched_pp']), 1e-6)
        with tempfile.TemporaryDirectory() as tmp:
            changed = Path(tmp) / 'omnibus.xls'
            changed.write_bytes(b'wrong version')
            with self.assertRaisesRegex(ValueError, 'omnibus: workbook digest mismatch'):
                list(recalculate._omnibus(changed.parent, changed, []))

    def test_one_slope_must_account_for_every_reynolds_display(self):
        rows = {r['task']: r for r in read_csv(HERE / 'development/display-bounds.csv') if r['source'] == 'paper'}
        for t, slopes, missed in [('Reynolds-Men', {'sbp', 'total_chol'}, '0'),
                                  ('Reynolds-Women', {'age', 'sbp', 'total_chol', 'hdl_chol'}, '2')]:
            row = rows[t]
            self.assertGreater(float(row['joint_lower']), float(row['survival'])+float(row['half_last_digit']))
            self.assertLess(float(row['joint_lower']), float(row['joint_upper']))
            self.assertEqual(set(row['compatible_single_slopes'].split(';')), slopes)
            self.assertEqual(row['truncation_misses'], missed)
        self.assertEqual({r['center_only'] for r in rows.values()}, {'False'})
        self.assertEqual(rows['Reynolds-Men']['survival_and_center'], 'False')
        self.assertEqual(rows['Reynolds-Women']['survival_and_center'], 'True')

    def test_chart_precision_and_display_rule_do_not_generalize(self):
        rows = {(r['task'], r['target'], r['parameters']): r for r in read_csv(HERE / 'development/score2-versions.csv')}
        self.assertEqual(rows['SCORE2', 'article', 'source']['misses'], '0')
        self.assertEqual(rows['SCORE2', 'guideline', 'source']['missed_cases'], '421;997;1609;1857')
        op = rows['SCORE2-OP', 'article', 'source']
        self.assertEqual((op['missed_cases'], op['higher_than_printed'], op['lower_than_printed']), ('686', '113', '892'))
        self.assertEqual([rows['SCORE2-OP', 'article', m]['misses'] for m in
                          ('printed', 'scales only', 'predictor only', 'source')], ['172', '132', '98', '1'])
        t = 'SCORE2-Diabetes'
        form = rows[t, 'U-Prevent Diabetes', 'source']
        self.assertEqual((form['n'], form['missed_cases'], form['two_stage_misses']), ('22', '4;17', '0'))
        self.assertEqual(rows[t, 'U-Prevent Diabetes', 'scales only']['two_stage_misses'], '0')
        self.assertEqual(rows[t, 'graphical abstract', 'source']['two_stage_cases'], '13;14')
        self.assertEqual(rows[t, 'Appendix 2 recalculated', 'source']['misses'], '39')
        self.assertEqual(rows[t, 'paper', 'source']['missed_cases'], '2')

    def test_chart_labels_and_continuous_score_changes_are_distinct(self):
        rows = list(read_csv(HERE / 'development/score2-chart-cases.csv'))
        def by_kind(k):
            return {r['case']: int(r[k]) for r in rows if int(r[k])}
        self.assertEqual(by_kind('guideline_minus_article_bands'), {'1857': -1})
        self.assertEqual(by_kind('source_minus_printed_bands'), {'113': 1, '892': -1})
        residual, = [r for r in rows if r['case'] == '686']
        self.assertEqual(residual['article_percent'], '48')
        self.assertGreater(float(residual['source_pp']), 48.5)
        self.assertLess(float(residual['source_pp']), 48.50002)

    def test_smart_rejects_unverified_slide_before_extraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            changed = Path(tmp) / 'changed.pdf'
            changed.write_bytes(b'unknown cases')
            with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                smart_original.verify(changed)

    def test_reynolds_precision_is_not_a_baseline_correction(self):
        rows = list(read_csv(HERE / 'development/versions.csv'))

        def misses(task, source):
            return {r['case'] for r in rows if r['task'] == task and r['source'] == source
                    and r['residual_over_tolerance'] == '1'}

        self.assertEqual(misses('Reynolds-Men', 'Model B'), {'16'})
        self.assertEqual(misses('Reynolds-Men', 'Cook statements'), {'16'})
        self.assertEqual(misses('Reynolds-Women', 'Model B'), {'7', '9'})
        self.assertEqual(misses('Reynolds-Women', 'Cook statements'), {str(i) for i in range(16)})
        hybrid = [r for r in rows if r['source'] == 'Cook slopes and center']
        self.assertEqual({r['case'] for r in hybrid if r['residual_over_tolerance'] == '0'}, {str(i) for i in range(16)})
        extrapolated = [r for r in rows if r['source'] == 'Cook 8-to-10-year extrapolation']
        self.assertEqual({r['case'] for r in extrapolated if r['residual_over_tolerance'] == '0'},
                         {str(i) for i in range(16)})
        examples = {r['case']: decode(r['inputs']) for r in read_csv(HERE / 'development/comparisons.csv')
                    if r['task'] == 'Reynolds-Women' and r['source'] == 'paper'}
        for row in extrapolated:
            printed, cook, _ = worked.reynolds(examples[row['case']])
            extended = 100*(1-(1-cook/100)**1.25)
            self.assertLess(extended, printed-1e-6)
            self.assertEqual(row['alternative_vs_implementation'], 'below')
        self.assertEqual({r['case'] for r in rows if r['source'] == 'Methods Table 3'
                          and r['residual_over_tolerance'] == '0'}, {'0', '1'})

    def test_workbook_graphic_and_form_are_distinct_observations(self):
        root = HERE / 'development'
        rows = {(r['source'], r['case']): r for r in read_csv(root / 'comparisons.csv')
                if r['task'] == 'SCORE2-Diabetes' and r['origin'] == 'known'}
        prose, graphic, book = (rows[k] for k in [('paper', '2'), ('graphical abstract', '3'),
                                                    ('Appendix 2 recalculated', 'figure:3')])
        self.assertEqual(prose['inputs'], graphic['inputs'])
        self.assertEqual(graphic['inputs'], book['inputs'])
        self.assertEqual((prose['outcome'], graphic['outcome'], book['outcome']), ('disagree', 'compatible', 'agree'))
        self.assertEqual(book['expected_pp'], '')
        control, = [r for r in read_csv(HERE / 'fixtures/diabetes-workbook.csv') if r['case'] == book['case']]
        self.assertAlmostEqual(float(control['percent']), 7.58818593, places=7)
        self.assertAlmostEqual(float(book['actual_pp']), float(control['percent']), delta=1e-6)
        observed = [r for (src, _), r in rows.items() if src == 'Appendix 2 recalculated']
        self.assertEqual(len({r['inputs'] for r in observed if r['outcome'] == 'agree'}), 39)
        form = [r for (src, _), r in rows.items() if src == 'U-Prevent Diabetes']
        self.assertEqual({r['case'] for r in form if r['outcome'] == 'disagree'}, {'4', '17', '23'})
        rejected = [r for r in form if r['outcome'] == 'reference rejected']
        self.assertEqual(len(rejected), 10)
        self.assertEqual(sum(r['wrapper'] == 'accepted' for r in rejected), 7)
        self.assertFalse(any(('Appendix 2 recalculated', 'form:'+r['case']) in rows for r in rejected))
        two_step = [r['case'] for r in read_csv(root / 'versions.csv')
                    if r['source'] == 'U-Prevent Diabetes' and r['residual_over_tolerance'] == '1']
        self.assertEqual(two_step, ['17'])
        with tempfile.TemporaryDirectory() as tmp:
            changed = Path(tmp) / 'changed.xlsx'
            changed.write_bytes(b'not the pinned workbook')
            with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                workbook.verify(changed)

    def test_historical_replay_does_not_promote_a_changed_score(self):
        t = 'PREVENT-ASCVD-full'
        case, p, units, norm = next(x for x in controls.probes(t) if x[0] == '0:addon:0:4')
        current = adapters.exact(t, [norm])[0]
        row = record(t, 'boundary', case, 'none', 'full', False, p, units, current, None,
                     unavailable='separate replay', origin='constructed')
        summary = recalculate.Summary(t, 'measured controls')
        summary.add(row, .101205771826251)
        self.assertEqual((summary.current_misses, summary.matched_misses), (1, 0))
        self.assertEqual(summary.down, ['0:addon:0:4@10'])
        self.assertFalse(summary.up)
        self.assertEqual(row['reference'], 'not observed')

    def test_replay_distinguishes_missing_scores_and_wrong_year(self):
        t = 'Globorisk-lab'
        row = record(t, 'Globorisk R 1.0.2', 17, 'developer code', 'full', True,
                     {'age': 80.25, 'country': 'SSD', 'year': 2015}, {}, None, None)
        bindings = recalculate.Bindings()
        key = bindings.add(row)
        summary = recalculate.Summary(*key)
        summary.add(row, None)
        self.assertEqual((summary.scored, summary.both, summary.one), (0, 1, 0))
        with tempfile.TemporaryDirectory() as tmp:
            receipt = Path(tmp) / 'receipt.csv'
            bundle.write_csv(receipt, [summary.result(bindings)])
            changed = recalculate.Bindings()
            changed.add(row | {'inputs': row['inputs'].replace('2015', '2016')})
            with self.assertRaisesRegex(ValueError, 'cases changed'):
                changed.verify(receipt)
        summary.add(row, .1)
        self.assertEqual((summary.one, summary.prior_misses), (1, 1))
        with self.assertRaisesRegex(ValueError, 'invalid reference fraction'):
            summary.add(row, float('nan'))

    def test_display_can_create_or_hide_an_ascvd_crossing(self):
        events = defaultdict(list)
        preventr._crossings(events, 'female', [3, 5, 10], [9.63894, 9.98674], [9.6, 10.])
        self.assertEqual(dict(events), {'created_up': ['female@10']})
        events.clear()
        preventr._crossings(events, 'edge', [5], [5., 4.99], [5., 5.])
        self.assertEqual(dict(events), {'down': ['edge@5'], 'hidden': ['edge@5']})

    def test_preventr_omission_is_not_a_paired_score(self):
        rows = list(read_csv(HERE / 'fixtures/preventr.csv'))
        accepted = {r['task']: r for r in rows if r['scope'] == 'accepted'}
        self.assertEqual(set(accepted), set(TASKS[7:22]))
        for r in rows:
            self.assertEqual(int(r['n']), sum(int(r[k]) for k in ('paired', 'port_only', 'r_only', 'both_rejected')))
        full = accepted['PREVENT-ASCVD-full']
        self.assertEqual(full['created_up'], 'S12 old labels:female@10')
        self.assertNotIn('S12 old labels:female@10', full['up'])
        self.assertIn('hba1c:4', full['port_only_fields'])
        self.assertEqual(int(full['default_omissions_2']), 4)
        self.assertEqual(int(accepted['PREVENT-ASCVD']['version_changes']), 0)
        stress = next(r for r in rows if r['task'] == 'PREVENT-ASCVD-full' and r['scope'] == 'rejected')
        self.assertIn('0:hdl_chol:100:+0', stress['r_only_cases'])
        self.assertEqual(int(stress['unmapped_early_sdi']), 4)

    def test_who_chart_fill_is_not_a_continuous_reference(self):
        rows = list(read_csv(HERE / 'fixtures/who.csv'))
        charts = {r['task']: r for r in rows if r['scope'] == 'chart'}
        self.assertEqual(set(charts), set(TASKS[-2:]))
        self.assertEqual(charts['WHO-2019-nonlab']['closest_crossing'], '31414@5')
        for r in charts.values():
            self.assertEqual(int(r['color_vs_label_misses']), 0)
            self.assertEqual(int(r['rounded_misses']), 0)
            self.assertGreater(int(r['up_5']), 0)
            self.assertGreater(int(r['float_over_tolerance']), 0)
            self.assertEqual(int(r['float_band_changes']), 0)
        self.assertTrue(all(r['up_5'] == '' for r in rows if r['scope'] == 'controls'))

    def test_archived_answers_are_not_republished_as_pairs_or_residuals(self):
        dev = HERE / 'development'
        omitted = defaultdict(int)
        fixed = set(PROTOCOL['archived_answers']['fixed_controls'])
        local = []
        for row in read_csv(dev / 'comparisons.csv'):
            src = row['source']
            if src not in fixed and src not in PROTOCOL['archived_answers']['sources']:
                continue
            self.assertFalse(any(row[k] for k in ('expected_pp', 'signed_pp', 'outside_interval_pp')))
            if src not in fixed and row['actual_pp']:
                self.assertEqual(src, 'AHA ZIP blank')
                self.assertTrue(row['task'].endswith(('-HbA1c', '-full')))
                local.append((row['task'], row['case']))
            if row['reference'] == 'rejected':
                self.assertEqual(row['outcome'], 'reference rejected')
            else:
                omitted[src] += 1
        self.assertEqual(len(set(local)), 30)
        self.assertEqual(dict(omitted), {'AHA ZIP blank': 102, 'U-Prevent Diabetes': 22,
                         'U-Prevent 1': 30, 'U-Prevent 2': 22, 'S12 old labels': 30, 'Cook SAS': 17,
                         'FHS cached': 8, 'ClinRisk 2017 C': 107, 'Appendix 2 cached': 1, 'Appendix 2 recalculated': 39})
        records = list(read_csv(dev / 'versions.csv'))
        for r in records:
            values = [r[k] for k in ('implementation_pp', 'alternative_pp', 'alternative_minus_implementation_pp')]
            if r['source'] in ('sensitivity', 'one change'):
                a, b, delta = map(float, values)
                self.assertAlmostEqual(b-a, delta)
            else:
                self.assertFalse(any(values), (r['source'], r['case']))
            if r['source'] == 'ESC chart':
                self.assertNotIn('%', r['interpretation'])
        crossings = [r for r in records if r['source'] == 'ACC constants' and r['case'] != 'all']
        total, = [r for r in records if r['source'] == 'ACC constants' and r['case'] == 'all']
        for field in ('up', 'down'):
            self.assertEqual(sum(int(r[field]) for r in crossings), int(total[field]))
        for r in crossings:
            self.assertFalse(r['alternative_pp'] or r['alternative_minus_implementation_pp'])
            self.assertEqual(int(r['up']) + int(r['down']), 1)
        for r in records:
            if r['source'] == 'U-Prevent Diabetes':
                self.assertNotIn('%', r['interpretation'])

    def test_coverage_is_not_confirmation(self):
        root = HERE / 'development'
        manifest = read_json(root / 'manifest.json')
        self.assertEqual(manifest['phase'], 'develop')
        self.assertEqual(manifest['files'], bundle.hashes(root, ['manifest.json']))
        coverage = list(read_csv(root / 'coverage.csv'))
        self.assertEqual([r['task'] for r in coverage], list(TASKS))
        self.assertFalse(any(r['status'] == 'pass' for r in coverage))
        self.assertEqual(sum(s.startswith('| clinical-v') for s in (root / 'legacy.md').read_text().splitlines()), 64)
        sm = list(read_csv(root / 'smart2.csv'))
        self.assertEqual([int(r['compatible']) for r in sm], [0]*6 + [30, 20])
        self.assertTrue(all(r['both_rounds_predictors_unique'] == '41' and r['both_rounds_entered_unique'] == '49' for r in sm))
        self.assertIn('120;121', sm[-1]['excluded'])
        versions_table = list(read_csv(root / 'versions.csv'))
        for r in versions_table:
            if r['source'] == 'S12 old labels':
                self.assertEqual(r['residual_over_tolerance'], '0')
                if 'HbA1c' not in r['task'] and 'full' not in r['task']:
                    self.assertEqual(r['alternative_vs_implementation'], 'within tolerance')
                else:
                    self.assertIn(r['alternative_vs_implementation'], ('above', 'below'))
        acc = next(r for r in versions_table if r['source'] == 'ACC constants' and r['case'] == 'all')
        self.assertEqual(int(acc['up']) + int(acc['down']), 12)
        self.assertTrue(any('low female smoker=1 age 55–59 SBP 120–139 non-HDL 4.0–4.9' in r['interpretation'] for r in versions_table))
        self.assertGreater(int(next(x for x in coverage if x['task'] == 'SCORE2-Diabetes')['reference_rejected']), 0)
        controls = read_json(root / 'port-controls.json')['tasks']['QRISK3']['controls']
        found = set()
        for r in read_csv(root / 'comparisons.csv'):
            if r['source'] == 'ClinRisk 2017 C' and r['case'].endswith(':interior'):
                self.assertAlmostEqual(float(r['actual_pp']), controls[r['case']][2], delta=1e-6)
                self.assertEqual(r['outcome'], 'agree')
                found.add(r['case'][0])
            if r['source'] == 'U-Prevent 1' and r['case'] == '21':
                self.assertIn('original 1.5, entered 1.6', r['reason'])
                found.add('clamp')
        self.assertEqual(found, {'0', '1', 'clamp'})
