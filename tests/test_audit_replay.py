# SPDX-License-Identifier: MIT
from contextlib import redirect_stderr
import io
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from experiments.audit import (baselines, bundle, diagnostics, gates, learners, panels, publication, report, sampling, study)
from experiments.audit.__main__ import main
from experiments.audit.registry import HERE, PROTOCOL, TASKS, decode, read_csv, read_json

BASE = 'PREVENT-ASCVD'
FULL = BASE+'-full'


def miniature():
    return dict(n=dict(train=256, broad=16, near=20, parity=6), epochs=1, fit_seeds=[921, 922], draws=12,
                seeds=dict(train=821, broad=822, near=823, parity=824, timing=825, bootstrap=826), roster=[BASE, FULL],
                benchmark=dict(processes=1, warmups=1, rounds=3, workloads=[['named', 1], ['mixed', 4]]))


class Verification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        cls.tmp = Path(work.name)
        options = patch.dict(PROTOCOL['smoke'], miniature(), clear=True)
        options.start()
        cls.addClassCleanup(options.stop)
        cls.src = cls.tmp / 'miniature'
        cls.src.mkdir()
        study.run(cls.src, 'smoke', {'base_revision': 'invented test inputs'}, None)

    def test_fit_free_replay_and_refused_tables(self):
        replay = self.tmp / 'replay'
        replay.mkdir()
        with (patch.object(learners, 'fit', side_effect=AssertionError),
              patch.object(baselines, '_fit', side_effect=AssertionError),
              patch.object(sampling, 'draw_partition', side_effect=AssertionError)):
            bundle.replay(self.src, replay)
            got = bundle.verify(replay)
        self.assertEqual(got['replay_of'], bundle.digest(self.src / 'manifest.json'))
        self.assertEqual(got['files'], read_json(self.src / 'manifest.json')['files'])
        for path in (self.src, replay):
            dest = self.tmp / 'article'
            with redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                main(['tables', '--bundle', str(path), '--output', str(dest)])
            self.assertIn('smoke cannot supply', err.getvalue())
            self.assertFalse(dest.exists())

    def test_changed_known_case_cannot_reuse_old_development_outputs(self):
        before = gates.files(include_manifest=False)
        changed = before | {'experiments/audit/fixtures/mesa.json': 'different input digest'}
        with tempfile.TemporaryDirectory() as tmp, patch.object(gates, 'files', return_value=changed):
            with self.assertRaisesRegex(ValueError, 'stale development inputs'):
                study._references(Path(tmp), 'smoke', None)

    def test_tampering_even_with_new_receipts(self):
        for i, member in enumerate(('predictions/921/independent/PREVENT-ASCVD.npz', 'fits/921/shared_update.npz',
                                    'fidelity.csv', 'timing.csv', 'inputs/PREVENT-ASCVD/broad.npz', 'training.csv')):
            with self.subTest(member=member):
                root = self.tmp / str(i)
                shutil.copytree(self.src, root)
                path = root / member
                if path.suffix == '.npz':
                    arrays = bundle.read_arrays(path)
                    if member.startswith('predictions'):
                        arrays['broad_raw'][0] += 1.
                        arrays['broad_clipped'][0] = np.clip(arrays['broad_raw'][0], 0, 100)
                    elif member.startswith('inputs'):
                        arrays['label'][0] += .2
                    else:
                        arrays['shared_b2'][0] += .1
                    bundle.save(path, **arrays)
                elif member == 'fidelity.csv':
                    path.write_bytes(path.read_bytes().replace(b'rounded', b'exact', 1))
                else:
                    records = list(read_csv(path))
                    records[0]['order' if member == 'timing.csv' else 'steps'] = '8'
                    bundle.write_csv(path, records)
                with self.assertRaisesRegex(ValueError, 'modified'):
                    bundle.verify(root)
                m = read_json(root / 'manifest.json')
                bundle.write_json(root / 'manifest.json', bundle.receipt(root, 'smoke', m['roster'], m['environment']))
                with self.assertRaisesRegex(ValueError, 'inference|parity|derived|rotation|labels|exposures'):
                    bundle.verify(root)

    def test_secondary_records_cannot_be_repaired_by_rehashing(self):
        members = ('secondary/prefix-64/predictions/921/shared_update/PREVENT-ASCVD.npz',
                   'secondary/ridge-128/fits/PREVENT-ASCVD/linear_ridge.npz',
                   'secondary/ridge-64/fits/PREVENT-ASCVD/sex_curvature_ridge.npz',
                   'secondary/ridge-256/predictions/fixed/quadratic_ridge/PREVENT-ASCVD.npz',
                   'secondary/prefix-128/training.csv', 'interference.csv', 'age-sweeps.csv',
                   'learning-efficiency.csv',
                   'secondary/train-2/secondary/ridge-128/fits/PREVENT-ASCVD/equation_ridge.npz',
                   'secondary/train-3/secondary/ridge-256/predictions/fixed/spline_ridge/PREVENT-ASCVD.npz',
                   'secondary/train-2/predictions/921/shared_batch/PREVENT-ASCVD.npz',
                   'sample-grid.csv', 'sample-variation.csv')
        for index, name in enumerate(members):
            with self.subTest(member=name):
                root = self.tmp / f'changed-{index}'
                shutil.copytree(self.src, root)
                path = root / name
                if path.suffix == '.npz':
                    arrays = bundle.read_arrays(path)
                    if 'coef' in arrays:
                        arrays['intercept'][0] += .01
                    else:
                        arrays['broad_raw'][0] -= 2.
                        arrays['broad_clipped'][0] = np.clip(arrays['broad_raw'][0], 0, 100)
                    bundle.save(path, **arrays)
                else:
                    rows = list(read_csv(path))
                    if path.name == 'training.csv':
                        rows[0]['per_task'] = '64'
                    else:
                        rows.pop()
                    bundle.write_csv(path, rows)
                old = read_json(root / 'manifest.json')
                bundle.write_json(root / 'manifest.json', bundle.receipt(root, 'smoke', old['roster'], old['environment']))
                with self.assertRaisesRegex(ValueError, 'inference|normal equations|derived|exposures'):
                    bundle.verify(root)

    def test_new_sample_cannot_reuse_a_profile_even_with_new_ids(self):
        seen = sampling.Seen()
        cfg = miniature()
        roster = [BASE, FULL]
        old = next(panels.verify_partition(self.src, roster, 'train', cfg, seen, small=True))
        path = panels.path(BASE, 'train-2')
        fresh = bundle.read_arrays(self.src / path)
        rows = panels.rows(BASE, fresh)
        rows[0] = old.rows[0]
        duplicate = sampling.make_panel(BASE, 'train-2', fresh['draws'], rows)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle.save(root / path, **duplicate.arrays())
            cfg['n']['train-2'] = len(rows)
            with self.assertRaisesRegex(ValueError, 'profile reused'):
                next(panels.verify_partition(root, roster, 'train-2', cfg, seen, small=True))

    def test_crossed_errors_are_paired_on_original_broad_ids(self):
        broad = bundle.read_arrays(self.src / panels.path(FULL, 'broad'))
        selected = [r for r in read_csv(self.src / 'sample-grid.csv') if r['weight'] == 'individual'
                    and r['task'] == FULL and r['distinct_train'] == '128' and r['arm'] == 'equation_ridge']
        for part in ('train', 'train-2', 'train-3'):
            root = self.src if part == 'train' else self.src / 'secondary' / part
            def error(name):
                predictions = bundle.read_arrays(root / 'secondary' / name / (FULL+'.npz'))
                np.testing.assert_array_equal(predictions['broad_id'], broad['row_id'])
                return abs(predictions['broad_clipped']-broad['label'])
            fixed = error('ridge-128/predictions/fixed/equation_ridge')
            records = [r for r in selected if r['partition'] == part]
            single, = [r for r in records if r['metric'] == 'mae']
            self.assertEqual(single['seed'], '')
            self.assertAlmostEqual(float(single['value_pp']), fixed.mean())
            for seed in miniature()['fit_seeds']:
                network = error(f'prefix-128/predictions/{seed}/shared_update')
                diff, = [r for r in records if r['reference_arm'] == 'shared_update' and r['seed'] == str(seed)]
                self.assertAlmostEqual(float(diff['value_pp']), np.mean(fixed-network))

    def test_non_numeric_unsafe_and_duplicate_members(self):
        with self.assertRaises(ValueError):
            decode('{"raw":1,"raw":2}')
        for name in ('/absolute', '../file', 'a//file', 'a/../file', 'a\\file'):
            with self.assertRaises(ValueError):
                bundle.member(self.tmp, name)
        f = self.tmp / 'object.npz'
        np.savez(f, x=np.array([None], dtype=object))
        with self.assertRaises(ValueError):
            bundle.read_arrays(f)
        with self.assertRaises(ValueError):
            bundle.save(f, raw=[np.nan])

    def test_repeated_training_profile_and_mismatched_selection(self):
        seen = sampling.Seen()
        roster = [BASE, FULL]
        cfg = miniature()
        next(panels.verify_partition(self.src, roster, 'train', cfg, seen, small=True))
        with self.assertRaisesRegex(ValueError, 'reused'):
            next(panels.verify_partition(self.src, roster, 'train', cfg, seen, small=True))
        a = bundle.read_arrays(self.src / panels.path(BASE, 'near'))
        a['selected'][0] = not a['selected'][0]
        with self.assertRaisesRegex(ValueError, 'selection'):
            panels.restore(BASE, 'near', a, 20, True)


def untested(task, status='partial'):
    return dict(task=task, status=status, strongest='none', fresh_planned=0, fresh_attempted=0,
                fresh_comparable=0, fresh_matched=0, fresh_disagreement=0, fresh_rejected=0,
                fresh_indeterminate=0, fresh_max_abs_pp='', fresh_result='not planned')


class Article(unittest.TestCase):
    def test_individual_scores_require_their_unmodified_source_notices(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src, target = root / 'invented', root / 'article'
            src.mkdir()
            target.mkdir()
            roster = [TASKS[0], 'QRISK3']
            data = dict(roster=roster, exclusions={t: 'invented' for t in TASKS if t not in roster})
            bundle.write_csv(src / 'reference-coverage.csv',
                             [untested(t) for t in TASKS])
            bundle.write_csv(src / 'fidelity.csv', [dict(task=t, arm='shared_update', panel='broad', n=1,
                seed=1, worst_row_id=1, mean_signed_error_pp=.1, mae_pp=.1, p99_pp=.1, max_pp=.1,
                signed_worst_pp=.1) for t in roster])
            bundle.write_csv(src / 'contrasts.csv', [dict(arm='shared_update', weight='family', seed='paired mean',
                minus_independent_mae_pp=.4, conditional_low=.2, conditional_high=.6)])
            bundle.write_csv(src / 'worst-cases.csv', [dict(task='QRISK3', developer_pp=4.5)])
            with self.assertRaises(FileNotFoundError):
                publication.publish_folder(src, target, data)
            self.assertFalse((target / 'worst-cases.csv').exists())
            shutil.copyfile(HERE / 'development/ClinRisk.md', src / 'ClinRisk.md')
            (src / 'Framingham.md').write_text('unauthorized endorsement')
            with self.assertRaisesRegex(ValueError, 'Framingham.md'):
                publication.publish_folder(src, target, data)
            self.assertFalse((target / 'worst-cases.csv').exists())
            shutil.copyfile(HERE / 'development/Framingham.md', src / 'Framingham.md')
            publication.publish_folder(src, target, data)
            self.assertEqual(next(read_csv(target / 'worst-cases.csv'))['developer_pp'], '4.5')
            receipt = read_json(target / 'table_manifest.json')
            self.assertEqual(receipt['fragments']['ClinRisk.md'], bundle.digest(src / 'ClinRisk.md'))
            self.assertEqual(receipt['fragments']['Framingham.md'], bundle.digest(src / 'Framingham.md'))
            self.assertIn('Inaccurate implementations', (target / 'ClinRisk.md').read_text())
            self.assertIn('does not endorse', (target / 'Framingham.md').read_text())

    def test_distribution_amendment_does_not_authorize_another_revision(self):
        name = 'development/comparisons.csv'
        change = gates.PROTOCOL['distribution_amendment']['replacements'][name]
        self.assertEqual(gates.design_identity(name, change['current']), change['previous'])
        for wrong in (change['previous'], gates.PROTOCOL['archived_answers']['ledger_sha256'], '0'*64):
            with self.assertRaisesRegex(ValueError, 'baseline differs'):
                gates.design_identity(name, wrong)
        self.assertEqual(gates.design_identity('unrelated.csv', change['current']), change['current'])

    def test_untested_tasks_are_not_false_disagreements(self):
        coverage = {t: untested(t) for t in TASKS}
        for t, status in [(TASKS[0], 'pass'), ('SCORE2-Diabetes', 'conflicted')]:
            coverage[t].update(status=status, fresh_planned='2', fresh_attempted='2', fresh_comparable='2',
                               fresh_matched='2', fresh_result='all matched')
        coverage['QRISK3'].update(fresh_planned='2', fresh_attempted='2', fresh_rejected='2', fresh_result='incomplete')
        text = publication.headline(coverage, {'roster': []}, [], [], [])
        self.assertIn('3 were tested and 2 yielded comparable pairs', text)
        self.assertIn('All planned pairs matched in 2 of 3 panels', text)
        self.assertIn('Incomplete or pending panels: 1', text)
        self.assertIn('remain in the denominator, not as numerical failures', text)
        self.assertIn('1 of 32 met the combined criterion', text)
        self.assertIn('despite agreement on all new pairs: SCORE2-Diabetes', text)
        self.assertIn('30 had partial evidence', text)
        table = publication._reference_panels(coverage)
        self.assertIn('| QRISK3 | 2/2 | 0 | 0 | 0 | 2 | 0 | – | partial |', table)

    def test_incomplete_panel_keeps_miss_but_has_no_complete_panel_rate(self):
        r = untested('QRISK3', 'conflicted')
        r.update(fresh_planned=3, fresh_attempted=3, fresh_comparable=1, fresh_disagreement=1,
                 fresh_rejected=1, fresh_indeterminate=1, fresh_result='incomplete', fresh_max_abs_pp=.4)
        table = publication._reference_panels({'QRISK3': r})
        self.assertIn('| QRISK3 | 3/3 | 1 | 0 | 1 | 1 | 1 | 0.4 | conflicted |', table)

    def test_a_near_tolerance_miss_cannot_print_as_the_limit(self):
        tolerance = PROTOCOL['agreement']['tolerance_pp']
        above = np.nextafter(tolerance, np.inf)
        r = untested('QRISK3', 'conflicted')
        r.update(fresh_planned=1, fresh_attempted=1, fresh_comparable=1, fresh_disagreement=1,
                 fresh_result='not all matched', fresh_max_abs_pp=str(above))
        table = publication._reference_panels({'QRISK3': r})
        data = next(s for s in table.splitlines() if s.startswith('| QRISK3 |'))
        self.assertGreater(float(data.split('|')[-3]), tolerance)

    def test_same_combined_count_keeps_opposite_workbook_results_visible(self):
        rows = {t: untested(t) for t in TASKS}
        for t in (*TASKS[:2], 'QRISK3', 'SCORE2-Diabetes'):
            rows[t].update(fresh_planned=2, fresh_attempted=2, fresh_comparable=2, fresh_matched=2,
                           fresh_result='all matched', fresh_max_abs_pp=0, status='pass')
        dm = rows['SCORE2-Diabetes']
        dm['status'] = 'conflicted'
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = dict(roster=[], exclusions=dict.fromkeys(TASKS, 'invented'))
            for misses, fully_matched in ((0, 4), (2, 3)):
                out = root / str(misses)
                out.mkdir()
                if misses:
                    dm.update(fresh_disagreement=2, fresh_matched=0, fresh_max_abs_pp=.125,
                              fresh_result='not all matched')
                bundle.write_csv(root / 'reference-coverage.csv', list(rows.values()))
                publication.publish_folder(root, out, data)
                text = (out / 'headline.md').read_text()
                self.assertIn('3 of 32 met the combined criterion', text)
                self.assertIn(f'All planned pairs matched in {fully_matched} of 4 panels', text)
                self.assertEqual('No mismatch was observed' in text, misses == 0)
                if not misses:
                    self.assertIn('does not establish equivalence', text)
                panels = (out / 'reference-panels.md').read_text()
                self.assertIn(f'| SCORE2-Diabetes | 2/2 | 2 | {2-misses} | {misses}/2 | 0 | 0 | '
                              f'{"0.125" if misses else "0"} | conflicted |', panels)
                self.assertNotIn('Globorisk', panels)
                self.assertIn('reference-panels.md', read_json(out / 'table_manifest.json')['fragments'])

    def test_invented_reference_only_and_figure_export(self):
        # Hand-built cases and scores, not produced by smoke, fitting or any study generator.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src = root / 'invented'
            src.mkdir()
            coverage = [untested(t, 'unavailable') for t in TASKS]
            bundle.write_csv(src / 'reference-coverage.csv', coverage)
            data = dict(roster=[], exclusions=dict.fromkeys(TASKS, 'invented'))
            for i, roster in enumerate(([], [BASE])):
                empty = root / str(i)
                empty.mkdir()
                study._study(empty, 'smoke', roster)
                self.assertEqual(list(empty.iterdir()), [])
                publication.publish_folder(src, empty, data | dict(roster=roster))
                self.assertEqual({p.name for p in empty.iterdir()}, {'table1.md', 'reference-coverage.csv', 'headline.md', 'table_manifest.json'})
                table = (empty / 'table1.md').read_text()
                self.assertEqual(table.count('not planned | unavailable'), 32)
                self.assertNotIn('MAE', table)
                self.assertIn('No models', (empty / 'headline.md').read_text())
            roster = [BASE, FULL]
            target = root / 'article'
            target.mkdir()
            for row in coverage:
                if row['task'] in roster:
                    row.update(status='partial', strongest='published example')
            bundle.write_csv(src / 'reference-coverage.csv', coverage)
            summary, cells, thresholds = [], [], []
            for t in roster:
                for part in ('broad', 'near'):
                    a = np.array([4.99, 5., 5.01])
                    p = sampling.Panel(t, part, np.arange(3), [(44,)]*3, a, np.full(3, 5.), np.ones(3, bool), np.zeros(3, np.uint8))
                    if t == BASE:
                        cells.extend(diagnostics.figure_cells(p, {'implementation': a, 'rounded': np.full(3, 5.),
                                    'independent': a+.3, 'shared_update': a-.1}))
                    for seed, delta in [(905, .5), (904, -.5)]:
                        b = a+delta
                        summary.append(report.fidelity(p, b, 'shared_update', seed, b))
                        thresholds.extend(report.thresholds(p, b, 'shared_update', seed, np.round(a, 1), np.round(b, 1)))
            bundle.write_csv(src / 'figure.csv', cells)
            bundle.write_csv(src / 'interference.csv', [
                dict(task=BASE, effect='allocated', partner=FULL, delta_mae_pp=-.33)])
            bundle.write_csv(src / 'fidelity.csv', summary)
            bundle.write_csv(src / 'thresholds.csv', thresholds)
            bundle.write_csv(src / 'contrasts.csv', [dict(arm='shared_update', weight='family', seed='paired mean',
                minus_independent_mae_pp=.4, conditional_low=.2, conditional_high=.6)])
            publication.publish_folder(src, target, data | dict(roster=roster))
            table = (target / 'table1.md').read_text()
            self.assertEqual(next(read_csv(target / 'interference.csv'))['delta_mae_pp'], '-0.33')
            self.assertEqual(table.count('[@'), 32)
            self.assertIn('3 | +0.000 | 0.500 | 0.500 | -0.500', table)
            self.assertIn('at or above', (target / 'table2.md').read_text())
            receipt = read_json(target / 'table_manifest.json')
            self.assertEqual(len(receipt['figures']), 3)
            for k, sha in receipt['figures'].items():
                self.assertEqual(bundle.digest(target / Path(k).name), sha)
            with patch.dict('os.environ', {'AUDIT_PAPER_PYTHON': ''}), self.assertRaisesRegex(ValueError, 'paper interpreter'):
                publication.publish_folder(src, target, data | dict(roster=roster))
