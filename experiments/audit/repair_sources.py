# SPDX-License-Identifier: MIT
"""Optional source replay for the fixed, synthetic historical bank only. Never fetch at offline replay."""

from concurrent.futures import ThreadPoolExecutor
import json
from math import isfinite
import subprocess
import sys

from . import adapters, bundle, gates, repair_banks, sources
from .registry import FIELDS, decode, read_json

STAGES = ('parent', 'fixed')
FRS = ('pressure-guard', 'age-guard', 'lipid-order')
PYTHON = r'''
import json, runpy, sys
module = runpy.run_path(sys.argv[1])
fun, field = sys.argv[2:]
def score(row):
    if fun == '_ascvd_category':
        return module[fun](row)
    result = module[fun](**row)
    if fun == 'ascvd_pooled_cohort':
        return result['risk_10yr_pct']
    assert result['complete'] and result['race_captured'] and result['in_range']
    return result['category' if field == 'band' else 'risk_pct']
json.dump([score(p) for p in json.load(sys.stdin)], sys.stdout, allow_nan=False)
'''

NODE = r'''
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import {stripTypeScriptTypes} from 'node:module';
const [file, fun] = process.argv.slice(1);
let url = pathToFileURL(file);
if (fun === 'formula') {
    // The exported formula depends only on these constants and calibrate(),
    // not the package's Zod input form, interpretation or display metadata.
    const text = readFileSync(file, 'utf8');
    const part = text.slice(text.indexOf('const CENTRE'), text.indexOf('export function interpret'));
    url = 'data:text/javascript;base64,' + Buffer.from(stripTypeScriptTypes(part)).toString('base64');
}
const compute = (await import(url))[fun];
const results = JSON.parse(readFileSync(0, 'utf8')).map(p => {
    const result = compute(p);
    if (result.valid === false) return null;
    if (fun === 'ascvdPce' && Number.isNaN(result.pct) && typeof result.band === 'string') return 'NaN with band: ' + result.band;
    const y = fun === 'formula' ? result : fun === 'ascvdPce' ? result.pct : result.risk;
    if (!Number.isFinite(y)) throw new Error('not a returned percentage');
    return y;
});
console.log(JSON.stringify(results));
'''

R_DRIVER = r'''
options(warn=2)
args <- commandArgs(trailingOnly=TRUE)
source(args[1])
f <- get(args[2])
d <- read.csv(args[3], stringsAsFactors=FALSE, check.names=FALSE)
output <- function(x) {
    if (is.function(x) && identical(x, base::class)) return('function')
    stopifnot(length(x) == 1)
    if (is.character(x)) return(x)
    stopifnot(is.numeric(x), !is.nan(x))
    if (is.na(x)) return('missing')
    sprintf('%.17g', x)
}
if (args[4] == 'mixed') {
    # The historical vector indexing defect can emit a length warning. Do not
    # convert that warning, or any unrelated interpreter error, into detection.
    results <- withCallingHandlers(do.call(f, as.list(d)), warning=function(w) {
        if (grepl('number of items to replace is not a multiple of replacement length', conditionMessage(w), fixed=TRUE)) {
            message('mixed witness: ', conditionMessage(w))
            invokeRestart('muffleWarning')
        }
    })
    values <- vapply(results, output, character(1))
} else {
    values <- vapply(seq_len(nrow(d)), function(i) output(do.call(f, as.list(d[i,,drop=FALSE]))), character(1))
}
writeLines(values)
'''


def _rust_input(p):
    def label(name, labels):
        return labels[FIELDS['QRISK3'][name]['labels'].index(p[name])]

    return dict(age=p['age'], sex='Sex::' + p['sex'].capitalize(),
                ethnicity='Ethnicity::' + label('ethnicity', ('WhiteOrNotStated', 'Indian', 'Pakistani', 'Bangladeshi',
                        'OtherAsian', 'BlackCaribbean', 'BlackAfrican', 'Chinese', 'OtherEthnicGroup')),
                smoking='Smoking::' + label('smoking', ('NonSmoker', 'ExSmoker', 'LightSmoker', 'ModerateSmoker', 'HeavySmoker')),
                height_cm=200., weight_kg=4.*p['bmi'], cholesterol_hdl_ratio=float(p['chol_hdl_ratio']),
                systolic_bp=float(p['sbp']), systolic_bp_sd=float(p['sbp_sd']), townsend=float(p['townsend']),
                atrial_fibrillation=bool(p['af']), atypical_antipsychotic=bool(p['atypical_antipsychotics']),
                regular_steroids=bool(p['corticosteroids']), migraine=bool(p['migraine']),
                rheumatoid_arthritis=bool(p['rheumatoid_arthritis']), ckd_stage_3_5=bool(p['ckd']),
                severe_mental_illness=bool(p['severe_mental_illness']), sle=bool(p['sle']),
                treated_hypertension=bool(p['bp_treated']), type1_diabetes=p['diabetes'] in ('type1', 'both'),
                type2_diabetes=p['diabetes'] in ('type2', 'both'), erectile_dysfunction=bool(p['erectile_dysfunction']),
                family_history_chd=bool(p['family_history']))


def _arguments(patch, bank, field, p, stage):
    if patch == 'diabetes-type':
        return _rust_input(p)
    if patch == 'category-cut' and field == 'cut':
        return p
    age, sex, sbp, smoker = p['age'], p['sex'], p['sbp'], p['smoker']
    tc, hdl = p['total_chol'], p['hdl_chol']
    if patch == 'unit-steps':
        return dict(age=age, sex=sex, smoker=bool(smoker), systolicBpMmHg=sbp,
                    totalCholesterolMmolL=tc*adapters.FACTOR, hdlMmolL=hdl*adapters.FACTOR)
    if patch in ('low-region', 'age-gap'):
        params = dict(Age=age, Gender=sex, smoker=smoker, diabetes=0, classify='TRUE' if field == 'band' else 'FALSE')
        params.update({'systolic.bp': sbp, 'total.chol': tc*adapters.FACTOR, 'total.hdl': hdl*adapters.FACTOR})
        if patch == 'age-gap' or stage == 'fixed':
            params['Risk.region'] = p['region'].replace('_', ' ').capitalize()
        return params
    treated, dm = p['bp_treated'], p['diabetes']
    if patch in ('heart-failure', 'batch-index'):
        base = dict(age=age, sex=sex, sbp=sbp, bptx=treated, smoking=smoker, dm=dm, egfr=p['egfr'])
        return base | (dict(bmi=p['bmi']) if bank == 'hf' else dict(tc=tc, hdl=hdl, statin=p['statin']))
    if patch == 'female-terms':
        return dict(age=age, sex=sex, tc=tc, hdl=hdl, sbp=sbp, bp_treated=bool(treated),
                    smoker=bool(smoker), diabetic=bool(dm))
    if patch == 'category-cut':
        return dict(age=age, sex=sex, race=p['race'], total_cholesterol_mg_dl=tc, hdl_mg_dl=hdl,
                    systolic_bp=sbp, treated_for_hypertension=bool(treated), current_smoker=bool(smoker), diabetes=bool(dm))
    js = dict(age=age, totalChol=tc, hdl=hdl, sbp=sbp, smoker=bool(smoker), diabetes=bool(dm))
    if patch in FRS:
        return js | dict(male=sex == 'male', bpTreated=bool(treated))
    if patch == 'positive-lipids':
        return js | dict(sex=sex[0].upper(), race='AA' if p['race'] == 'african_american' else 'white', treatedSbp=bool(treated))
    raise ValueError(f'unknown repair {patch}')


def _entry(patch, bank, field):
    if patch in ('low-region', 'age-gap'):
        return 'R/11_SCORE2_func.R', 'SCORE2'
    if patch in ('heart-failure', 'batch-index'):
        name = 'calcPREVENT.' + ('HF' if bank == 'hf' else 'ASCVD')
        return f'R/{name}.R', name
    if patch == 'category-cut':
        return 'cardio-ai-system/agents/risk_scores_agent.py', '_ascvd_category' if field == 'cut' else 'ascvd_score'
    if patch == 'female-terms':
        return 'docs/app/gamma_compute.py', 'ascvd_pooled_cohort'
    if patch == 'unit-steps':
        return 'packages/calculators/src/score2.ts', 'formula'
    if patch == 'diabetes-type':
        return 'src/calculators/qrisk3.rs', 'compute'
    return ('lib/cvrisk-v103.js', 'framinghamCvd') if patch in FRS else ('lib/scoring-v4.js', 'ascvdPce')


def batches(data):
    for name, panel in data['panels'].items():
        patch, bank, field = (panel[k] for k in ('patch', 'bank', 'field'))
        pool = data['banks'][bank]
        keys = [r['call'] for r in pool['calls']]
        cases = [pool['requests'][k] for k in keys]
        for stage in STAGES:
            rows = [_arguments(patch, bank, field, p, stage) for p in cases]
            if len({gates.fingerprint(p) for p in rows}) != len(rows):
                raise ValueError(f'{name}: duplicate API calls after translation')
            yield name, patch, stage, field, _entry(patch, bank, field), keys, rows
    for patch, cases in data['witnesses'].items():
        panel = next(v for v in data['panels'].values() if v['patch'] == patch and v['role'] == 'repair')
        bank = panel['bank']
        field = {'category-cut': 'cut', 'batch-index': 'mixed'}.get(patch, panel['field'])
        for stage in STAGES:
            rows = [_arguments(patch, bank, field, p, stage) for p in cases]
            yield 'witness', patch, stage, field, _entry(patch, bank, field), list(range(len(rows))), rows


def arguments_hash(data):
    return gates.fingerprint(sorted((name, patch, stage, field, entry, keys, gates.fingerprint(rows))
                                    for name, patch, stage, field, entry, keys, rows in batches(data)))


def _fetch(root, spec, stage, key):
    sha = spec[stage]
    origin = f"https://raw.githubusercontent.com/{spec['repository']}/{sha}/"
    pins = {key: spec['files'][key][stage] | dict(url=origin+key, revision=sha)}
    sources._get(root / sha, key, pins=pins, origin=origin, revision=sha)


def _process(folder, command, stdin):
    return subprocess.run(command, cwd=folder, input=stdin, text=True, stdout=subprocess.PIPE,
                          check=True, timeout=60).stdout


def _rust(folder, file, rows):
    # Retain exactly the typed enums, struct fields, disclaimer, raw equations
    # and compute(). Omit JSON derives and the dynamic UI, not input validation.
    error = (folder / 'src/calculator.rs').read_text(encoding='utf-8')
    error = error[error.index('pub enum CalcError'):].split('\n}', 1)[0] + '\n}\n'
    code = (folder / file).read_text(encoding='utf-8')
    code = code[code.index('pub const DISCLAIMER:'):code.index('/// Build the dispatchable')]
    code = '\n'.join(line.replace(', Serialize, Deserialize', '') for line in code.splitlines()
                     if not line.startswith('#[serde('))
    def literal(v):
        return v if isinstance(v, str) else json.dumps(v, allow_nan=False)
    inputs = ',\n'.join('Qrisk3Input {' + ','.join(f'{k}: {literal(v)}' for k, v in p.items()) + '}' for p in rows)
    driver = r'''
fn main() {
    for p in &[INPUTS] {
        match compute(p) {
            Ok(v) => println!("{}", v.risk_percent),
            Err(CalcError::InvalidInput(s)) if s.starts_with("Choose one diabetes status:") => println!("missing"),
            Err(CalcError::InvalidInput(s)) => panic!("{}", s),
        }
    }
}
'''
    _process(folder, ['rustc', '--edition=2021', '-', '-o', 'typed'], error+code+driver.replace('INPUTS', inputs))
    return [None if v == 'missing' else float(v) for v in _process(folder, ['./typed'], '').splitlines()]


def _run(folder, entry, field, rows):
    file, fun = entry
    if file.endswith('.rs'):
        return _rust(folder, file, rows)
    if file.endswith('.R'):
        bundle.write_csv(folder / 'inputs.csv', rows)
        command = ['Rscript', '--vanilla', '-', file, fun, 'inputs.csv', field]
        results = _process(folder, command, R_DRIVER).splitlines()
        if field == 'band':
            return results
        unit = 1 if fun == 'SCORE2' else 100
        return [None if v == 'missing' else unit*float(v) for v in results]
    if file.endswith('.py'):
        command = [sys.executable, '-ISB', '-c', PYTHON, file, fun, field]
    else:
        command = ['node', '--input-type=module', '--eval', NODE, file, fun]
    return decode(_process(folder, command, json.dumps(rows, allow_nan=False)))


def replay(root, out):
    data, sets = repair_banks.selected()
    certificate = repair_banks.certificate(data, sets)
    if certificate != read_json(repair_banks.SELECTION):
        raise ValueError('historical choices differ from the pre-execution selection')
    pins = read_json(repair_banks.SOURCES)
    with ThreadPoolExecutor(5) as pool:
        jobs = [pool.submit(_fetch, root, spec, stage, key) for spec in pins.values()
                for stage in STAGES for key in spec['files']]
        for job in jobs:
            job.result()
    observed, witnesses = {}, {}
    for name, patch, stage, field, entry, keys, rows in batches(data):
        results = _run(root / pins[patch][stage], entry, field, rows)
        if any(isinstance(v, float) and not isfinite(v) for v in results):
            raise ValueError(f'{patch}: non-finite result')
        paired = witnesses.setdefault(patch, {}) if name == 'witness' else observed.setdefault(name, {})
        for k, value in zip(keys, results, strict=True):
            paired.setdefault(str(k), []).append(value)
    bundle.write_json(out / repair_banks.REPLAY.name, dict(selection_sha256=gates.fingerprint(certificate),
                      outcomes=observed, witnesses=witnesses))
