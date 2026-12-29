# SPDX-License-Identifier: MIT
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import subprocess
import sys
import unittest

from experiments.audit import adapters, framingham_example, port_cases, port_results
from experiments.audit.registry import ROOT, SPECS, TASKS

LAB = 'Framingham-CVD-labs'
BMI = 'Framingham-CVD-BMI'


def command(*args, stdin=''):
    return subprocess.run([sys.executable, '-S', '-B', '-m', 'experiments.audit.portcheck', *args],
                          cwd=ROOT, input=stdin, text=True, capture_output=True, timeout=15)


def port_scores(task, requests):
    """Independent route through the actual study parser, validator and pinned package."""
    answers, accepted = {}, {}
    for key, r in requests.items():
        p, u = r['inputs'].copy(), r['units'].copy()
        for field in SPECS[task]['optional']:
            if field not in p:
                p[field], u[field] = None, adapters.UNITS[task][field]
        try:
            row = adapters.normalize(task, adapters.entered(task, p, u))
        except ValueError:
            row = None
        if row is None:
            answers[key] = 'refused'
        else:
            accepted[key] = row
    scores = adapters.exact(task, list(accepted.values()))
    answers.update(zip(accepted, map(float, scores), strict=True))
    return answers


class PortChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank = port_cases.bank()

    def suite(self, task, **options):
        return port_cases.Suite(self.bank, task, **options)

    def test_wrapper_and_port_on_every_runnable_variant(self):
        self.assertEqual(self.bank['tasks'].keys(), set(TASKS))
        with self.assertRaisesRegex(ValueError, 'unavailable'):
            self.suite('SMART')
        for task in TASKS:
            if not SPECS[task]['implementation']:
                continue
            with self.subTest(task=task):
                suite = self.suite(task)
                report = port_results.report(suite, port_scores(task, suite.requests))
                self.assertTrue(report['ok'], [(k, v) for k, v in report['checks'].items() if v['status'] != 'match'][:3])
                self.assertTrue(report['summary']['numeric']['n'])
                self.assertEqual(bool(report['summary']['bands']['unchanged']), bool(SPECS[task]['bands']))
                self.assertFalse(any('expected' in r for r in suite.batch()['requests'].values()))

    def test_intake_is_not_calculator_acceptance(self):
        for task in TASKS:
            if task == 'SMART':
                continue
            suite = self.suite(task, intake=True)
            self.assertEqual(suite.expected[task+'/intake:complete'], 'eligible')
            self.assertEqual(suite.expected[task+'/intake:unknown'], 'unknown')
            self.assertIn('ineligible', suite.expected.values())
        s = self.suite('QRISK3', intake=True)
        self.assertIn('ClinRisk Ltd.', s.batch()['notice'])
        self.assertIn('numeric/0:diabetes:type1', s.checks)
        self.assertNotIn('bands/0:diabetes:type1', s.checks)
        self.assertEqual(s.expected['QRISK3/intake:diabetes:type1'], 'ineligible')
        self.assertEqual(s.expected['QRISK3/intake:egfr:omitted'], 'unknown')
        renal = self.suite('SCORE2-Diabetes', only='intake/egfr:59:uacr:30')
        report = port_results.report(renal, {next(iter(renal.requests)): 'eligible'})
        self.assertFalse(report['ok'])
        self.assertEqual(report['checks']['intake/egfr:59:uacr:30']['rules']['albuminuria'], 'fail')
        self.assertIn('Noncommercial', report['batch']['notice'])

    def test_null_omitted_and_zero_calcium_are_separate(self):
        t = 'MESA-CHD-CAC'
        s = self.suite(t)
        zero, missing, omitted = [t+'/'+k for k in ('0:cac:0:+0', '0:cac:required', 'omitted:cac')]
        raw = port_scores(t, s.requests)
        self.assertEqual(s.requests[zero]['inputs']['cac'], 0)
        self.assertIsNone(s.requests[missing]['inputs']['cac'])
        self.assertNotIn('cac', s.requests[omitted]['inputs'])
        r = port_results.report(s, raw | {missing: raw[zero], omitted: raw[zero]})
        self.assertEqual(r['summary']['unexpected_acceptances'], 2)
        self.assertEqual(r['summary']['by_kind']['missing']['different'], 2)
        self.assertEqual(r['checks']['numeric/0:cac:0:+0']['status'], 'match')

    def test_optional_field_can_be_accepted_but_scored_on_the_wrong_branch(self):
        t = 'PREVENT-ASCVD-full'
        s = self.suite(t)
        raw = port_scores(t, s.requests)
        bad = {t+'/omitted:uacr': raw[t+'/0:interior'], t+'/0:uacr:missing': 'refused'}
        result = port_results.report(s, raw | bad)
        self.assertEqual(result['summary']['unexpected_refusals'], 1)
        self.assertEqual(result['checks']['missing/omitted:uacr']['status'], 'different')
        self.assertEqual(result['checks']['numeric/0:uacr:missing']['status'], 'blocked')
        self.assertEqual(result['checks']['bands/0:uacr:missing']['status'], 'blocked')
        self.assertEqual(result['checks']['bands/omitted:uacr']['crossed'], [3, 5])
        self.assertEqual(result['summary']['bands']['up'], 1)
        w = self.suite('Reynolds-Women')
        self.assertEqual(w.expected['Reynolds-Women/diabetic:omitted:hba1c'], 'refused')
        self.assertNotEqual(w.expected['Reynolds-Women/omitted:hba1c'], 'refused')

    def test_units_detect_asymmetric_conversion_not_common_calibration(self):
        s = self.suite(LAB, only='units/0:equivalent:hdl_chol')
        before, other = s.requests.values()
        self.assertEqual(before['units']['hdl_chol'], 'mg/dL')
        self.assertEqual(other['units']['hdl_chol'], 'mmol/L')
        self.assertAlmostEqual(before['inputs']['hdl_chol']*.02586, other['inputs']['hdl_chol'])
        correct = framingham_example.respond(s.batch())
        self.assertTrue(port_results.report(s, {k: v/100 for k, v in correct.items()})['ok'])
        key = LAB+'/0:equivalent:hdl_chol'
        for bad in (correct[key]/100, 'refused'):
            self.assertFalse(port_results.report(s, correct | {key: bad})['ok'])
        s = self.suite(LAB)
        changed = {k: v/100 if type(v) is float else v for k, v in framingham_example.respond(s.batch()).items()}
        r = port_results.report(s, changed)
        self.assertEqual(r['summary']['by_kind']['units']['different'], 0)
        self.assertEqual(r['summary']['by_kind']['numeric']['different'], r['summary']['numeric']['n'])

    def test_combined_change_needs_all_four_responses(self):
        key = 'interaction/bmi:0:sbp+bmi'
        s = self.suite(BMI, only=key)
        correct = framingham_example.respond(s.batch())
        center, a, b, joint = [r['inputs'] for r in s.requests.values()]
        self.assertEqual((center['sbp'], center['bmi']), (145., 29.25))
        self.assertEqual((a['sbp'], b['bmi']), (90, 18.5))
        self.assertEqual((joint['sbp'], joint['bmi']), (90, 18.5))
        self.assertTrue(port_results.report(s, correct)['ok'])
        last = next(reversed(correct))
        for answer, state in ((correct[last]+.5, 'different'), ('refused', 'blocked')):
            result = port_results.report(s, correct | {last: answer})
            self.assertEqual(result['checks'][key]['status'], state)
        at_floor = port_results.report(s, dict.fromkeys(correct, 0))
        self.assertEqual(at_floor['checks'][key]['status'], 'indeterminate')
        with self.assertRaisesRegex(ValueError, 'missing 1'):
            port_results.report(s, {k: v for k, v in correct.items() if k != last})

    def test_mixed_effect_cancels_a_common_bias_but_exposes_joint_change(self):
        s = self.suite('SCORE2', only='interaction/1:smoker:flip')
        correct = port_scores(s.task, s.requests)
        self.assertTrue(port_results.report(s, {k: v+.4 for k, v in correct.items()})['ok'])
        last = next(reversed(correct))
        changed = correct | {last: correct[last]+.1}
        self.assertFalse(port_results.report(s, changed)['ok'])
        shown = {k: float(Decimal(str(v)).quantize(Decimal('.1'), ROUND_HALF_UP)) for k, v in correct.items()}
        self.assertTrue(port_results.report(s, shown, '0.1')['ok'])
        self.assertFalse(port_results.report(s, shown | {last: round(shown[last]+1, 1)}, '0.1')['ok'])

    def test_band_crossing_is_separate_from_tolerance_and_display_compatibility(self):
        task = 'PREVENT-ASCVD'
        def assess(kind, left, right, step=''):
            key = kind+'/0:interior'
            s = self.suite(task, only=key)
            rid, = s.requests
            s.expected[rid] = left  # Invented near-cut pairs, not development observations.
            return port_results.report(s, {rid: right}, step)
        self.assertTrue(assess('numeric', 4.999999, 5)['ok'])
        self.assertFalse(assess('numeric', 4.9999989, 5)['ok'])
        up = assess('bands', 4.999999, 5)['summary']['bands']
        self.assertEqual((up['up'], up['hidden']), (1, 1))
        down = assess('bands', 10, 2.9)
        self.assertEqual(down['summary']['bands']['down'], 1)
        self.assertEqual(down['checks']['bands/0:interior']['crossed'], [3, 5, 10])
        self.assertEqual(assess('bands', 4.94, 4.95)['summary']['bands']['created'], 1)
        self.assertTrue(assess('numeric', 4.99, 5, '0.1')['ok'])
        self.assertEqual(assess('numeric', 4.95, 5, '0.1')['checks']['numeric/0:interior']['status'], 'indeterminate')
        ambiguous = assess('bands', 4.99, 5, '0.1')
        self.assertEqual(ambiguous['checks']['bands/0:interior']['status'], 'indeterminate')
        self.assertIsNone(ambiguous['summary']['numeric'])
        self.assertEqual(assess('bands', 4.99, 5.1, '0.1')['summary']['bands']['up'], 1)
        with self.assertRaisesRegex(ValueError, 'multiple'):
            assess('numeric', 5, 5.01, '0.1')

    def test_age_bands_and_unassigned_endpoints(self):
        s = self.suite('SCORE2')
        self.assertEqual(s.checks['bands/0:age:40:+0'].detail['cuts'], [2.5, 7.5])
        self.assertEqual(s.checks['bands/0:age:69:+0'].detail['cuts'], [5, 10])
        self.assertFalse(any(c.kind == 'bands' for c in self.suite('PREVENT-HF').checks.values()))
        self.assertFalse(any(c.kind == 'bands' for c in self.suite('SCORE2-Diabetes').checks.values()))

    def test_adapter_runs_out_of_process_and_saved_answers_replay(self):
        script = Path(framingham_example.__file__)
        for t in (LAB, BMI):
            result = command(t, '--intake', '--json', '--run', sys.executable, '-I', '-S', script)
            self.assertEqual(result.returncode, 0, result.stderr or result.stdout[:1000])
            checked = json.loads(result.stdout)
            self.assertLess(checked['summary']['numeric']['max_abs_pp'], 1e-6)
            self.assertTrue(checked['summary']['by_kind']['intake']['match'])
            rerun = command(t, '--intake', '--json', '--check', stdin=json.dumps(checked['observed']))
            self.assertEqual(rerun.returncode, 0, rerun.stderr)
            self.assertEqual(json.loads(rerun.stdout), checked)

    def test_one_request_can_reproduce_a_failure_without_exposing_other_answers(self):
        mode = ('MESA-CHD-CAC', '--only', 'missing/omitted:cac')
        single = json.loads(command(*mode).stdout)
        key, = single['requests']
        self.assertNotIn('cac', single['requests'][key]['inputs'])
        bad = command(*mode, '--json', '--check', stdin=json.dumps({key: 0}))
        self.assertEqual(bad.returncode, 1, bad.stderr)
        report = json.loads(bad.stdout)
        self.assertEqual(report['batch'], single)
        self.assertEqual(report['summary']['unexpected_acceptances'], 1)
        self.assertEqual(report['expected'][key], 'refused')

    def test_invalid_wire_data_and_adapter_failures_are_not_refusals(self):
        key = 'QRISK3/0:interior'
        for raw in ('[]', '{}', '{"x":0}', f'{{"{key}":1,"{key}":2}}',
                    *(f'{{"{key}":{x}}}' for x in ('true', 'null', 'NaN', '1e500', '-1', '101', '"7%"'))):
            bad = command('QRISK3', '--only', 'numeric/0:interior', '--check', stdin=raw)
            self.assertEqual((bad.returncode, bad.stdout), (2, ''), raw)
        crashed = command(LAB, '--run', sys.executable, '-c', 'raise SystemExit(7)')
        self.assertEqual(crashed.returncode, 2)
        self.assertIn('status 7', crashed.stderr)
        self.assertEqual(command(LAB, '--only', 'bands/0:interior').returncode, 2)
