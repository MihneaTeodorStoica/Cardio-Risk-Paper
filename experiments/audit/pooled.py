# SPDX-License-Identifier: MIT
"""Reproduce the 2024 PooledCohort BMI input fix. This exercises PREVENT, not Goff PCE."""

from concurrent.futures import ThreadPoolExecutor
import subprocess

from . import bundle, controls, gates, sources
from .comparisons import TOL
from .registry import HERE, read_csv, read_json, unique

PINS = HERE / 'fixtures/pooled-sources.json'
RECEIPT = HERE / 'fixtures/pooled-bmi.csv'
OUTCOMES = ('ascvd', 'cvd', 'hf')
STRATEGIES = {'age extremes': ('age:30:+0', 'age:79:+0'), 'complete': ('interior', 'diabetes:flip'),
              'omit BMI': ('interior', 'omitted')}

# Use the original public entry points. Treat only the specific historical BMI error as data.
DRIVER = r'''
args <- commandArgs(trailingOnly=TRUE)
stopifnot(read.dcf('DESCRIPTION')[1,'Version'] == args[3])
source('R/check_args.R')
source('R/predict_risk.R')
source('R/prevent.R')
load('R/sysdata.rda')
d <- read.csv(args[1], na.strings='', stringsAsFactors=FALSE)
one <- function(i, outcome) {
    p <- d[i, ]
    a <- as.list(p[setdiff(names(p), 'id')])
    a$equation_version <- 'Khan_2023'
    a$prevent_type <- 'base'
    if (endsWith(p$id, ':omitted')) a$bmi <- NULL
    if (endsWith(p$id, ':NULL')) a['bmi'] <- list(NULL)
    if (endsWith(p$id, ':NA')) a$bmi <- NA_real_
    f <- get(paste0('predict_10yr_', outcome, '_risk'))
    y <- tryCatch(do.call(f, a), error=function(e) {
        if (!grepl('^missing required variables? for PREVENT equations: bmi$', conditionMessage(e))) stop(e)
        NULL
    })
    if (is.null(y)) result <- 'missing BMI error' else {
        stopifnot(is.numeric(y), length(y) == 1, !is.nan(y))
        result <- if (is.na(y)) 'NA result' else sprintf('%.17g', y)
    }
    data.frame(id=p$id, outcome=outcome, result=result)
}
outputs <- lapply(c('ascvd','cvd','hf'), function(k) do.call(rbind, lapply(seq_len(nrow(d)), one, k)))
write.csv(do.call(rbind, outputs), args[2], row.names=FALSE)
message(args[3], ': ', R.version.string, '; glue ', packageVersion('glue'))
'''


def _inputs():
    selected = {'interior', 'diabetes:flip', 'age:30:+0', 'age:79:+0', 'bmi:18.5:+0', 'bmi:required'}
    for key, p, _, _ in controls.probes('PREVENT-ASCVD'):
        sex, name = key.split(':', 1)
        if name not in selected:
            continue
        for label in (('omitted', 'NULL', 'NA') if name == 'bmi:required' else (name,)):
            yield dict(id=f'{sex}:{label}', age_years=p['age'], sex=p['sex'],
                       smoke_current=('no', 'yes')[p['smoker']], chol_total_mgdl=p['total_chol'],
                       chol_hdl_mgdl=p['hdl_chol'], bp_sys_mmhg=p['sbp'], bp_meds=('no', 'yes')[p['bp_treated']],
                       statin_meds=('no', 'yes')[p['statin']], diabetes=('no', 'yes')[p['diabetes']],
                       bmi=p['bmi'], egfr_mlminm2=p['egfr'])


def _run(root, version, path):
    package = read_json(PINS)
    source = package[version]
    revision = source['revision']
    origin = f'https://raw.githubusercontent.com/bcjaeger/PooledCohort/{revision}/'
    folder = root / revision
    files = {k: dict(url=origin+k, revision=revision, bytes=size, sha256=digest)
             for k, (size, digest) in (package['common'] | source['files']).items()}

    def fetch(k):
        sources._get(folder, k, pins=files, origin=origin, revision=revision)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, files))
    target = folder / 'results.csv'
    subprocess.run(['Rscript', '--vanilla', '-', path, target, package['version']], cwd=folder,
                   input=DRIVER, text=True, check=True, timeout=60)
    return unique(((r['outcome'], r['id']), r['result']) for r in read_csv(target))


def _score(answer):
    if answer in ('missing BMI error', 'NA result'):
        return answer, None
    value = 100*float(answer)
    if not 0 <= value <= 100:
        raise ValueError('invalid PooledCohort probability')
    return 'scored', value


def _changed(x, y):
    return '' if x is None or y is None else int(abs(y-x) > TOL)


def _keys(inputs):
    digest = bundle.digest(PINS)
    for outcome in OUTCOMES:
        for entry in inputs:
            yield dict(outcome=outcome, case=entry['id'], inputs_sha256=gates.fingerprint(entry), source_sha256=digest)


def replay(root, out):
    inputs = list(_inputs())
    path = root / 'pooled-inputs.csv'
    bundle.write_csv(path, inputs)
    before, after = (_run(root, v, path) for v in ('parent', 'merge'))
    rows = []
    for keys in _keys(inputs):
        endpoint, case = keys['outcome'], keys['case']
        k = endpoint, case
        center = endpoint, case[0]+':interior'
        left, x = _score(before[k])
        right, y = _score(after[k])
        rows.append(keys | dict(parent=left, merge=right, paired_change=_changed(x, y),
                                parent_vs_center=_changed(_score(before[center])[1], x),
                                merge_vs_center=_changed(_score(after[center])[1], y),
                                answers_sha256=gates.fingerprint([before[k], after[k]])))
    if before.keys() != after.keys() or len(before) != len(rows):
        raise ValueError('unpaired PooledCohort calls')
    bundle.write_csv(out / RECEIPT.name, rows)


def summaries():
    rows = list(read_csv(RECEIPT))
    for keys, r in zip(_keys(list(_inputs())), rows, strict=True):
        if any(r[k] != v for k, v in keys.items()) or len(bytes.fromhex(r['answers_sha256'])) != 32:
            raise ValueError('PooledCohort replay inputs changed')
        for stage in ('parent', 'merge'):
            if r[stage] not in ('scored', 'NA result', 'missing BMI error'):
                raise ValueError('unrecognized BMI status')
            if r[stage+'_vs_center'] not in (('0', '1') if r[stage] == 'scored' else ('',)):
                raise ValueError('BMI center comparison without a pair')
        paired = r['parent'] == r['merge'] == 'scored'
        if r['paired_change'] not in (('0', '1') if paired else ('',)):
            raise ValueError('BMI version comparison without a pair')
    for endpoint in OUTCOMES:
        group = [r for r in rows if r['outcome'] == endpoint]
        for rule, names in STRATEGIES.items():
            chosen = [r for r in group if r['case'].split(':', 1)[1] in names]
            if len(chosen) != 4:
                raise ValueError('incomplete BMI strategy')
            yield dict(outcome=endpoint, strategy=rule, calls=len(chosen),
                       status_changes=sum(r['parent'] != r['merge'] for r in chosen),
                       gained_scores=sum(r['parent'] != 'scored' and r['merge'] == 'scored' for r in chosen),
                       lost_scores=sum(r['parent'] == 'scored' and r['merge'] != 'scored' for r in chosen),
                       both_unscored=sum('scored' not in (r['parent'], r['merge']) for r in chosen),
                       paired=sum(r['paired_change'] != '' for r in chosen),
                       score_changes=sum(r['paired_change'] == '1' for r in chosen),
                       cases=';'.join(r['case'] for r in chosen))
