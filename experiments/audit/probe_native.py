# SPDX-License-Identifier: MIT
"""Local execution of reviewed, hash-checked files in disposable source directories."""

import json
import sys

from . import probe_banks, probe_check, repair_sources
from .registry import decode

PYTHON = r'''
import json, runpy, sys
entry, stage = sys.argv[1:]
if entry == 'table':
    sys.path.insert(0, 'src')
    from medimetry import Gender
    from medimetry.cardiovasc import framingham_risk_score
else:
    module = runpy.run_path('framingham.py')

def score(p):
    if entry == 'frs-class':
        return module['risk_category'](p['risk'])
    if entry == 'table':
        p['gender'] = Gender[p['gender']]
        try:
            return framingham_risk_score(**p)[1]
        except ValueError as exc:
            if str(exc) not in ('HDL cholesterol must be lower than total cholesterol',
                    'Age must be between 30 and 79 years', 'Total cholesterol must be non-negative',
                    'HDL cholesterol must be non-negative', 'Systolic BP must be non-negative'):
                raise
            return None
    try:
        result = module['calculate_framingham'](**p)
    except ValueError as exc:
        if stage != 'fixed' or str(exc) not in ('age must be an integer from 30 to 74',
                'total_cholesterol must be finite and positive', 'hdl_cholesterol must be finite and positive',
                'systolic_bp must be finite and positive'):
            raise
        return None
    key = 'point_risk_percent' if entry == 'points' and stage == 'fixed' else 'risk_percent'
    if result[key] is None:
        raise ValueError('censored point estimate is not a refusal')
    return result[key]
json.dump([score(p) for p in json.load(sys.stdin)], sys.stdout, allow_nan=False)
'''

NODE = r'''
import {readFileSync, writeFileSync} from 'node:fs';
import {stripTypeScriptTypes} from 'node:module';
import {pathToFileURL} from 'node:url';
import {runInNewContext} from 'node:vm';
const [entry, stage] = process.argv.slice(1);
const rows = JSON.parse(readFileSync(0, 'utf8'));
let run;
if (entry === 'formula' || entry === 'score-class') {
    const source = readFileSync('layouts/shortcodes/scores/score2-calc.html', 'utf8');
    function segment(start, end) {
        const a = source.indexOf(start), b = source.indexOf(end, a);
        if (a < 0 || b < a) throw new Error('missing source boundary');
        return source.slice(a, b);
    }
    if (entry === 'score-class') {
        const body = segment('let category =', 'riskScoreEl.textContent');
        const classify = runInNewContext(`(risk, age) => { ${body} return alertClass; }`);
        run = p => classify(p.risk, p.age);
    } else {
        // The parent declares coefficients outside the handler. Keep its own
        // parser, predictors, products, transforms and rounding, but no DOM I/O.
        const prefix = stage === 'parent' ? segment('let coeffs = {', 'calculateBtn.addEventListener') : '';
        const body = segment('const gender = form.elements', 'displayResult(riskPercent, age)');
        const calculate = runInNewContext(`form => { ${prefix} ${body}
            return [Number(riskPercent), calibrated_10y_risk * 100]; }`);
        run = p => calculate({elements: Object.fromEntries(Object.entries(p).map(([k, value]) => [k, {value}]))});
    }
} else {
    const dir = 'src/clinical/';
    for (const name of ['types', 'format', 'targets', 'score2', 'risk']) {
        const path = dir + name;
        const text = stripTypeScriptTypes(readFileSync(path+'.ts', 'utf8'));
        writeFileSync(path+'.mjs', text.replace(/from '(\.\/\w+)'/g, "from '$1.mjs'"));
    }
    const load = name => import(pathToFileURL(dir + name + '.mjs'));
    if (entry === 'exact') {
        run = (await load('score2')).calculateScore2Exact;
    } else {
        const {EMPTY} = await load('types');
        const {assessRisk} = await load('risk');
        run = p => assessRisk({...EMPTY, ...p}).scoreExact;
    }
}
const answers = rows.map(run);
for (const answer of answers.flat()) {
    if (entry === 'score-class' ? typeof answer === 'string' : Number.isFinite(answer)) continue;
    if (entry !== 'assess' || answer !== null) throw new Error('unexpected native response');
}
console.log(JSON.stringify(answers));
'''


def _run(root, spec, stage, entry, rows):
    if entry in ('table', 'percent', 'points', 'frs-class'):
        cmd = [sys.executable, '-ISB', '-c', PYTHON, entry, stage]
    elif entry in ('formula', 'score-class', 'assess', 'exact'):
        cmd = ['node', '--input-type=module', '--eval', NODE, entry, stage]
    else:
        raise ValueError(f'unknown native path: {entry}')
    answers = decode(repair_sources._process(root / spec[stage], cmd, json.dumps(rows, allow_nan=False)))
    if len(answers) != len(rows):
        raise ValueError(f'{entry}: missing native answers')
    return answers


def replay(root, pins, data, arguments, diagnostics):
    def run(panel, stage, rows):
        return _run(root, pins[panel['patch']], stage, panel['native'], rows)

    outcomes = probe_banks.paired(data, arguments, run)
    unformatted = {}
    for name, calls in outcomes.items():
        if data['panels'][name]['native'] == 'formula':
            unformatted[name] = {}
            for k, pair in calls.items():
                shown, raw = zip(*pair, strict=True)
                calls[k] = list(shown)
                unformatted[name][k] = list(raw)
                probe_check.change('score', *raw)
        for pair in calls.values():
            probe_check.change('score', *pair)
    checks = {}
    for name, case in diagnostics.items():
        spec = pins[data['panels'][case['panel']]['patch']]
        entry = case['native']
        pair = [_run(root, spec, stage, entry, [case['arguments']])[0] for stage in repair_sources.STAGES]
        if entry == 'formula':
            pair = [v[0] for v in pair]
        probe_check.change('band' if entry.endswith('-class') else 'score', *pair)
        checks[name] = pair
    return dict(outcomes=outcomes, unformatted=unformatted, diagnostics=checks)
