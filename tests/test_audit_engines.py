# SPDX-License-Identifier: MIT
from io import BytesIO
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

import numpy as np

from experiments.audit import (adapters, bundle, controls, diagnostics, engines, known, prospective, publication,
                               readiness, registry, sampling, sources, study)
from experiments.audit.comparisons import Adjudicator, TOL, record
from experiments.audit.registry import (FIELDS, HERE, PROTOCOL, TASKS, decode, executable_tasks, manual_tasks,
                                        read_csv)


class Authorization(unittest.TestCase):
    def test_candidate_is_not_approval_and_wrong_source_is_rejected(self):
        unapproved = PROTOCOL['reference'] | {'executable_authorizations': {}}
        self.assertEqual(executable_tasks(PROTOCOL | {'reference': unapproved}), [])
        self.assertEqual(manual_tasks(PROTOCOL), [])
        task = 'Globorisk-lab'
        entry = dict(approved=True, source=engines.NAMES[task], permission='illustrative test basis',
                     score_generation='local numeric calculation', reference_pairs='numeric pair release',
                     release_terms='test only', reviewer='test fixture', date='2026-01-01')
        plan = PROTOCOL['reference'] | {'executable_authorizations': {task: entry}, 'panel_exclusions': {}}
        cfg = PROTOCOL | {'reference': plan}
        self.assertEqual(executable_tasks(cfg), [task])
        for bad in (entry | {'source': engines.NAMES['Globorisk-office']}, entry | {'permission': ' '},
                    entry | {'score_generation': ''}, entry | {'reference_pairs': ' '},
                    entry | {'release_terms': ''}, entry | {'approved': 1}, entry | {'date': 'later'}):
            plan['executable_authorizations'] = {task: bad}
            with self.assertRaises(ValueError):
                executable_tasks(cfg)
        plan['executable_authorizations'] = {'SMART2': entry}
        with self.assertRaises(ValueError):
            executable_tasks(cfg)
        display = dict(permission='example', version='example', authority='example', precision='0.1')
        for name, increment in (('QRISK3', '0.1'), ('SMART', '0.1'), ('MESA-CHD', 'full'), ('SMART2', '0')):
            plan['manual_authorizations'] = {name: display | {'precision': increment}}
            with self.assertRaises(ValueError):
                manual_tasks(cfg)

    def test_panel_exclusion_blocks_reference_and_model_even_if_all_uses_supported(self):
        task = 'Globorisk-office'
        reference = dict(approved=True, reviewer='test fixture', date='2026-01-01',
                         source=engines.NAMES[task], permission='local', score_generation='local',
                         reference_pairs='numeric', release_terms='test only')
        model = dict(approved=True, reviewer='test fixture', date='2026-01-01', domain='test',
                     score_generation='local', synthetic_scores='numeric', training='labels',
                     trained_weights='numeric', release_terms='test only', joint_terms='test only')
        status = registry.USE_STATUS | {task: dict.fromkeys(registry.USES, 'supported')}
        for key, entry in [('executable_authorizations', reference), ('cleared_outputs', model)]:
            plan = PROTOCOL['reference'] | {'panel_exclusions': {task: 'excluded by author'}, key: {task: entry}}
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, 'excluded from new panels'):
                registry.check_decisions(PROTOCOL | {'reference': plan}, registry.MARGINS, status)

    def test_a_source_license_cannot_override_a_hold_on_pairs_or_generation(self):
        task = 'Framingham-CVD-labs'
        entry = dict(approved=True, source=engines.NAMES[task], permission='test execution',
                     score_generation='local numeric calculation', reference_pairs='numeric pair release',
                     release_terms='test only', reviewer='test fixture', date='2026-01-01')
        plan = PROTOCOL['reference'] | {'executable_authorizations': {task: entry}}
        cfg = PROTOCOL | {'reference': plan}
        for use in ('reference_execution', 'reference_pairs', 'score_generation'):
            status = registry.USE_STATUS | {task: registry.USE_STATUS[task] | {use: 'hold'}}
            with self.subTest(use=use), self.assertRaisesRegex(ValueError, 'unresolved rights for '+use):
                registry.check_decisions(cfg, registry.MARGINS, status)

    def test_no_manual_or_clinical_decisions_in_the_independent_study(self):
        display = dict(permission='example', version='example', precision='0.1', authority='example')
        plan = PROTOCOL['reference'] | {'manual_authorizations': {'MESA-CHD': display}}
        with self.assertRaisesRegex(ValueError, 'manual collection'):
            registry.check_decisions(PROTOCOL | {'reference': plan}, registry.MARGINS, registry.USE_STATUS)
        limits = registry.MARGINS | {'QRISK3': {'status': 'established'}}
        with self.assertRaisesRegex(ValueError, 'clinical decisions'):
            registry.check_decisions(PROTOCOL, limits, registry.USE_STATUS)

    def test_edited_warning_invalidates_reference_material_before_observations(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'ClinRisk.md').write_text('warning replaced')
            with self.assertRaisesRegex(ValueError, 'ClinRisk score disclaimer'):
                prospective.verify(root, Adjudicator())

    def test_replaced_appendix_notice_blocks_offline_acceptance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sources.write_notices(root)
            (root / 'SCORE2-Diabetes.md').write_text('credit removed')
            with self.assertRaisesRegex(ValueError, 'SCORE2-Diabetes score disclaimer'):
                prospective.verify(root, Adjudicator())

    def test_replaced_framingham_or_verification_terms_block_reference_acceptance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ('Framingham', 'Verification'):
                with self.subTest(name=name):
                    sources.write_notices(root)
                    (root / (name+'.md')).write_text('credit removed')
                    with self.assertRaisesRegex(ValueError, name+' score disclaimer'):
                        prospective.verify(root, Adjudicator())

    def test_control_replay_requires_all_originals(self):
        with self.assertRaisesRegex(ValueError, 'all selected workbook originals'):
            readiness.preflight(check_workbooks=True)

    def test_control_replay_rejects_replaced_answers_and_omitted_workbooks(self):
        tasks = dict.fromkeys((*engines.FHS, engines.DIABETES))
        rows = [r for r in read_csv(readiness.RECEIPT) if r['task'] in tasks]
        with self.assertRaisesRegex(ValueError, 'incomplete workbook control replay'):
            readiness._check_replay(tasks, rows[:-1])
        # Counts, input fingerprints and maximum errors still look correct.
        rows[0]['observed_sha256'] = rows[1]['observed_sha256']
        with self.assertRaisesRegex(ValueError, 'recalculated controls differ'):
            readiness._check_replay(tasks, rows)

    def test_changed_development_artifact_and_unpinned_original_block_preflight(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            wrong = root / 'unrelated.xls'
            wrong.write_text('a different workbook')
            with self.assertRaisesRegex(ValueError, 'pinned original'):
                readiness.preflight(framingham=[wrong, wrong])
            folder = root / 'development'
            folder.mkdir()
            (folder / 'manifest.json').write_bytes((HERE / 'development/manifest.json').read_bytes())
            with patch.object(readiness, 'HERE', root), self.assertRaisesRegex(ValueError, 'development evidence differs'):
                readiness.preflight()

    def test_known_supplement_cannot_be_substituted_in_a_reviewed_bundle(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sources.write_notices(root)
            (root / 'versions.csv').write_text('different version findings')
            with self.assertRaisesRegex(ValueError, 'versions.csv'):
                prospective.verify(root, Adjudicator())

    def test_local_use_is_not_reference_evidence(self):
        for task in ('MESA-CHD-CAC', 'PCE-2013'):
            audit = Adjudicator()
            coverage = [dict(task=task, phase='references', status='partial')]
            for authority, precision, same, cac in (
                    ('independent port', 'full', True, 260), ('paper', '0.1', True, 260),
                    ('developer code', 'full', False, 260), ('display', '0.1', True, 260),
                    ('workbook', 'full', True, 0)):
                if task == 'PCE-2013' and not cac:
                    continue
                p = {'cac': cac} if task == 'MESA-CHD-CAC' else {}
                audit.add(record(task, authority, 1, authority, precision, same, p, {}, 5., 5.))
                self.assertIn('unrounded', audit.eligibility(coverage)['exclusions'][task])
            p = {'cac': 260} if task == 'MESA-CHD-CAC' else {}
            audit.add(record(task, 'independent fixture', 2, 'developer code', 'full', True, p, {}, 5., 5.))
            self.assertEqual(audit.eligibility(coverage)['roster'], [task])

    def test_no_implicit_workbook_or_engine_access(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaisesRegex(ValueError, 'external FHS'):
                engines.Engines(root, [TASKS[0]])
            with self.assertRaisesRegex(ValueError, 'unselected'):
                engines.Engines(root, ()).scores('Globorisk-lab', [])
            invalid = root / 'not-an-original.xls'
            invalid.write_bytes(b'changed source')
            with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                engines.Engines(root, [TASKS[1]], framingham=[invalid, invalid])
            with self.assertRaisesRegex(ValueError, '--score2-diabetes'):
                engines.Engines(root, [engines.DIABETES])
            with self.assertRaisesRegex(ValueError, 'diabook: workbook digest mismatch'):
                engines.Engines(root, [engines.DIABETES], score2_diabetes=invalid)


class ExternalControls(unittest.TestCase):
    def test_country_intersection_is_scorable_rejections_remain_probes(self):
        engines.calibration()
        for t in engines.GLOBO:
            flags, valid = {}, set()
            for name, p, _, row in controls.probes(t):
                if ':country:' in name and not name.endswith(':required') and row is None:
                    flags.setdefault(p['country'], set()).add(p['sex'])
                if row is not None:
                    valid.add(p['country'])
            self.assertEqual(set(flags), {'AND', 'DMA', 'MHL', 'PSE', 'TWN', 'SSD'})
            self.assertTrue(all(x == {'female', 'male'} for x in flags.values()))
            self.assertEqual(len(valid), 182)
            self.assertEqual(sorted(valid), FIELDS[t]['country']['labels'])
            self.assertTrue(all(v is None for v in adapters.probe(t, [adapters.labelled(t, adapters.normalize(t,
                controls.control(t))) | {'country': code} for code in flags], controls.units(t))))

    def test_controls_bind_actual_inputs_and_both_visible_routes(self):
        audit = Adjudicator()
        readiness.verify_controls(audit)
        results = {r['task']: r for r in read_csv(readiness.RECEIPT)}
        for task, r in results.items():
            self.assertEqual(r['paired'], r['n'])
            self.assertLessEqual(float(r['max_abs_pp']), TOL)
            self.assertNotIn(task, audit.conflicts)
            if task in engines.FHS:
                self.assertGreater(int(r['text_above_30']), 0)
        inventory = list(read_csv(HERE / 'development/readiness.csv'))
        self.assertEqual([r['task'] for r in inventory], list(TASKS))

    def test_paired_controls_need_a_finite_absolute_difference(self):
        rows = list(read_csv(readiness.RECEIPT))
        with tempfile.TemporaryDirectory() as tmp:
            receipt = Path(tmp) / 'controls.csv'
            for bad in ('', 'nan', '-0.01'):
                rows[0]['max_abs_pp'] = bad
                bundle.write_csv(receipt, rows)
                with self.subTest(value=bad), patch.object(readiness, 'RECEIPT', receipt), \
                        self.assertRaisesRegex(ValueError, 'executable controls changed'):
                    readiness.verify_controls(Adjudicator())

    def test_fhs_strict_cap_preserves_the_raw_score(self):
        def read(raw, display):
            def cell(address, value):
                kind = 'n' if isinstance(value, float) else 'str'
                return f'<c r="{address}" t="{kind}"><f>formula</f><v>{value}</v></c>'
            data = BytesIO()
            with zipfile.ZipFile(data, 'w') as archive:
                archive.writestr('xl/worksheets/sheet2.xml', '<s>'+cell('C14', display)+'</s>')
                archive.writestr('xl/worksheets/sheet3.xml', '<s>'+cell('D31', raw)+cell('E31', display)+'</s>')
            with zipfile.ZipFile(data) as archive:
                return engines.fhs_fraction(archive, 'lab')
        self.assertEqual(read(.30, .30), .30)
        self.assertEqual(read(.61, 'risk>30%'), .61)
        for raw, display in ((.3, 'risk>30%'), (.31, .3), (.31, 'error'), (.2, .21), (1.01, 'risk>30%')):
            with self.assertRaises(ValueError):
                read(raw, display)


class Pairing(unittest.TestCase):
    def test_appendix_pair_preserves_units_percent_and_conflicts(self):
        t = engines.DIABETES
        profile = controls.control(t, sex=1) | dict(age=58, age_at_diabetes_diagnosis=41, region=3,
                                                   total_chol=200., hdl_chol=50., hba1c=56.)
        row = adapters.normalize(t, profile)
        panel = SimpleNamespace(task=t, partition='reference', ids=[17], rows=[row], labels=adapters.exact(t, [row]))
        pair = prospective.observation(panel, 0, float(panel.labels[0]))
        p, units = decode(pair['inputs']), decode(pair['units'])
        self.assertEqual((pair['authority'], pair['precision'], pair['outcome']), ('workbook', 'full', 'agree'))
        self.assertAlmostEqual(p['total_chol'], 5.172)
        self.assertAlmostEqual(p['hdl_chol'], 1.293)
        self.assertEqual((units['total_chol'], units['hdl_chol'], units['hba1c']), ('mmol/L', 'mmol/L', 'mmol/mol'))
        self.assertEqual((p['region'], p['sex'], p['hba1c'], p['age_at_diabetes_diagnosis']), ('very_high', 'male', 56., 41))
        audit = Adjudicator()
        audit.known.update(known.REQUIRED)
        audit.add(pair)
        with patch.dict(PROTOCOL['reference'], n=1):
            def result():
                return next(r for r in audit.coverage('references') if r['task'] == t)
            self.assertEqual(result()['status'], 'pass')
            audit.add(record(t, 'conflicting prose', 0, 'paper', '0.1', True, p, units,
                             7.6, 7.9, origin='constructed'))
            row = result()
            self.assertEqual((row['fresh_result'], row['fresh_max_abs_pp'], row['status']),
                             ('all matched', 0., 'conflicted'))
            self.assertNotIn(t, audit.eligibility([row])['roster'])
        self.assertFalse(registry.cleared(t, PROTOCOL))

    def test_incomplete_panel_and_failed_units_cannot_pass(self):
        t = TASKS[1]
        audit = Adjudicator()
        audit.known.update(known.REQUIRED)
        def panel():
            return next(r for r in audit.coverage('references') if r['task'] == t)
        with patch.dict(PROTOCOL['reference'], n=2):
            for i in range(2):
                audit.add(record(t, engines.NAMES[t], i, 'workbook', 'full', True, {}, {},
                                 0., TOL, origin='prospective'))
                if i == 0:
                    row = panel()
                    self.assertEqual((row['fresh_result'], row['status']), ('incomplete', 'partial'))
            self.assertEqual(panel()['status'], 'pass')
            audit.add(record(t, 'unit pair', 'equivalent', 'internal', 'full', False, {}, {},
                             5., 8., origin='constructed'))
            row = panel()
            self.assertEqual((row['fresh_max_abs_pp'], row['unit_failures'], row['disagreement']), (TOL, 1, 0))
            self.assertEqual((row['fresh_result'], row['status']), ('all matched', 'conflicted'))
            self.assertFalse(audit.eligibility([row])['roster'])

    def test_new_difference_survives_summary_even_on_complete_panel(self):
        t = 'QRISK3'
        audit = Adjudicator()
        audit.known.update(known.REQUIRED)
        audit.add(record(t, engines.NAMES[t], 3, 'developer code', 'full', True, {}, {},
                         4.875, 5., origin='prospective'))
        with patch.dict(PROTOCOL['reference'], n=1):
            row = next(r for r in audit.coverage('references') if r['task'] == t)
        self.assertEqual((row['fresh_result'], row['fresh_max_abs_pp'], row['status']),
                         ('not all matched', .125, 'conflicted'))

    def test_an_observed_display_straddling_a_cut_is_not_a_determinate_pair(self):
        audit = Adjudicator()
        audit.known.update(known.REQUIRED)
        t = 'QRISK3'
        audit.add(record(t, 'illustrative display', 0, 'display', '0.1', True, {'age': 60}, {},
                         9.99, 10., origin='prospective'))
        with patch.dict(PROTOCOL['reference'], n=1):
            row = next(r for r in audit.coverage('references') if r['task'] == t)
        self.assertEqual((row['fresh_attempted'], row['fresh_comparable'], row['fresh_indeterminate'],
                          row['fresh_disagreement'], row['fresh_result']), (1, 0, 1, 0, 'incomplete'))

    def test_new_denominator_keeps_mismatches_but_excludes_rejections(self):
        # Three outcomes for the same development control, not new reference observations.
        t = 'Globorisk-lab'
        row = adapters.normalize(t, controls.control(t))
        score = float(adapters.exact(t, [row])[0])
        cases = SimpleNamespace(task=t, partition='reference', ids=[7, 8, 9], rows=[row]*3, labels=[score]*3)
        audit = Adjudicator()
        for i, expected in enumerate((score, score+.01, None)):
            audit.add(prospective.observation(cases, i, expected))
        audit.known.update(known.REQUIRED)
        result = next(r for r in audit.coverage('references') if r['task'] == t)
        self.assertEqual((result['fresh_attempted'], result['fresh_comparable'], result['fresh_matched'],
                          result['fresh_disagreement'], result['fresh_rejected']), (3, 2, 1, 1, 1))
        self.assertEqual(result['status'], 'conflicted')

    def test_edited_case_source_units_or_score_do_not_replay(self):
        # An existing development control, not a draw or an entry in the locked study.
        t = 'Globorisk-lab'
        row = adapters.normalize(t, controls.control(t))
        cases = SimpleNamespace(task=t, partition='reference', ids=[17], rows=[row], labels=adapters.exact(t, [row]))
        pair = prospective.observation(cases, 0, float(cases.labels[0]))
        self.assertEqual(decode(pair['inputs'])['year'], 2015)
        self.assertEqual(decode(pair['units'])['total_chol'], 'mmol/L')
        self.assertAlmostEqual(decode(pair['inputs'])['total_chol'], 225*.02586)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'observations').mkdir()
            dest = root / 'observations' / (t+'.csv')
            bundle.write_csv(dest, [pair])
            audit = Adjudicator()
            prospective._verify_panel(root, cases, audit)
            self.assertEqual(audit.fresh[t]['full precision'], 1)
            for field, value in [('case', '18'), ('authority', 'workbook'), ('inputs', '{}'), ('units', '{}'),
                                 ('precision', '0.1'), ('actual_pp', 0), ('expected_pp', 0), ('origin', 'known')]:
                bundle.write_csv(dest, [pair | {field: value}])
                with self.subTest(field=field), self.assertRaisesRegex(ValueError, 'inconsistent'):
                    prospective._verify_panel(root, cases, Adjudicator())
            bundle.write_csv(dest, [pair, pair])
            with self.assertRaises(ValueError):
                prospective._verify_panel(root, cases, Adjudicator())

    def test_reserved_profiles_cannot_replace_known_or_omit_fresh(self):
        import hashlib
        task = 'Framingham-CVD-BMI'
        seen = sampling.Seen()
        old, fresh = b'a'*16, b'b'*16
        seen.shared[sampling.stratum(task)].add(fresh)
        expected = {task: hashlib.sha256(old).hexdigest()}
        for bad in (old, fresh, fresh+fresh, old+fresh+old):
            with self.assertRaisesRegex(ValueError, 'reused or unreserved'):
                prospective._check_exclusions({task: np.frombuffer(bad, 'u1').reshape(-1, 16)}, seen, expected)

    def test_rejection_is_not_zero_and_does_not_remove_a_model_error(self):
        t = 'Globorisk-office'
        ids = np.array([4, 5, 6])
        rows = [adapters.normalize(t, controls.control(t) | {'age': int(45+i)}) for i in range(3)]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src, dst = root / 'source', root / 'replay'
            path = src / 'comparators' / t / 'broad.npz'
            arrays = dict(row_id=ids, percent=np.array([0., 0., 12.]), accepted=np.array([True, False, True]),
                          fingerprint=np.frombuffer(b''.join(sampling.fingerprint(r) for r in rows), '<u8').reshape(-1, 2),
                          source_sha256=np.frombuffer(bytes.fromhex(engines.source_hash(t)), 'u1'))
            bundle.save(path, **arrays)
            actual = study._developer_scores(dst, t, 'broad', ids, rows, None, src)
            np.testing.assert_equal(actual, [0., np.nan, 12.])
            for bad in ({'percent': np.array([0., 7., 12.])}, {'row_id': ids[::-1]},
                        {'source_sha256': np.zeros(32, dtype='u1')}, {'accepted': np.array([1, 0, 1])}):
                bundle.save(path, **(arrays | bad))
                with self.assertRaisesRegex(ValueError, 'held-out'):
                    study._developer_scores(dst, t, 'broad', ids, rows, None, src)
        p = sampling.Panel(t, 'broad', ids, rows, np.array([0., 8., 10.]), np.zeros(3), np.ones(3, bool), np.zeros(3))
        analysis = diagnostics.Analysis([t], {'fit_seeds': [1]}, 'smoke')
        pred = np.array([.5, 18., 11.])
        analysis.compare(p, {(1, 'shared_update'): (pred, pred)}, actual)
        pair, = analysis.tables['decomposition']
        self.assertEqual((pair['attempted'], pair['n'], pair['reference_rejected'], pair['implementation_disagreements']), (3, 2, 1, 1))
        self.assertEqual(pair['network_minus_developer_pp'], -.25)
        self.assertEqual(pair['implementation_minus_developer_pp'], -1.)
        self.assertEqual(pair['network_minus_implementation_pp'], .75)
        self.assertEqual(analysis.errors[t, 1, 'shared_update'].tolist(), [.5, 10., 1.])
        contrast = dict(arm='shared_update', weight='family', seed='paired mean', minus_independent_mae_pp=0,
                        conditional_low=-1, conditional_high=1)
        text = publication.headline({}, dict(roster=[t, TASKS[0]]), [], [contrast], [pair])
        self.assertIn(t, text)
        self.assertNotIn('ClinRisk', text)
