# SPDX-License-Identifier: MIT
"""Paired development replay of the CRAN port, not an AHA reference engine."""

from collections import Counter, defaultdict
import hashlib
import subprocess
import tarfile

from . import adapters, bundle, gates, regressions, sources, versions
from .comparisons import TOL, cuts_for
from .recalculate import Bindings
from .registry import FIELDS, SPECS, TASKS, decode, read_csv, unique

RELEASES = ('0.12.0', '0.12.1', '0.12.2')
OUTCOMES = ('ascvd', 'total_cvd', 'heart_failure')

# Source only the unmodified single-profile path. No app, network lookup or installation.
DRIVER = r'''
args <- commandArgs(trailingOnly=TRUE)
v <- read.dcf('DESCRIPTION')[1, 'Version']
stopifnot(v == args[3])
source('R/helpers.R')
source('R/estimate_risk.R')
load('R/sysdata.rda')
d <- read.csv(args[1], na.strings='', stringsAsFactors=FALSE)
ends <- c('ascvd', 'total_cvd', 'heart_failure')
zipmap <- sdi_decile_dat$zip[match(1:10, sdi_decile_dat$sdi_decile)]
stopifnot(all(vapply(zipmap, get_sdi, numeric(1)) == 1:10))
one <- function(i) {
    p <- d[i, ]
    if (!is.na(p$sdi) && !p$sdi %in% 1:10 && v != '0.12.2') return(NULL)
    p$zip <- if (is.na(p$sdi)) NA_character_ else if (v == '0.12.2') as.character(p$sdi) else zipmap[p$sdi]
    if (!is.na(p$sdi) && p$sdi %in% 1:10) stopifnot(get_sdi(p$zip) == p$sdi)
    p$sdi <- NULL
    a <- c(as.list(p), list(quiet=TRUE, collapse=TRUE, time='10yr'))
    pub <- do.call(estimate_risk, c(a, list(optional_strict=TRUE)))
    stopifnot(nrow(pub) == 1)
    reason <- dropped <- ''
    if (pub$model == 'none') {
        stopifnot(all(is.na(pub[ends])), !is.na(pub$input_problems))
        reason <- strsplit(pub$input_problems, '`', fixed=TRUE)[[1]][2]
        standard <- do.call(estimate_risk, a)
        if (standard$model != 'none') {
            stopifnot(standard$model == p$model, reason %in% c('zip', 'hba1c', 'uacr'))
            a[[reason]] <- NULL
            omitted <- do.call(estimate_risk, a)
            stopifnot(identical(standard[ends], omitted[ends]))
            dropped <- reason
        }
        fine <- pub[ends]
    } else {
        stopifnot(pub$model == p$model, pub$over_years == 10, is.na(pub$input_problems))
        terms <- prep_terms(p, p$model, p$chol_unit)
        fine <- run_models(p$model, p$sex, '10yr', terms, dp=14)[ends]
    }
    data.frame(id=i, reason=reason, dropped=dropped, pub[ends], setNames(fine, paste0('fine.', ends)))
}
write.csv(do.call(rbind, lapply(seq_len(nrow(d)), one)), args[2], row.names=FALSE, na='')
message(v, ': ', R.version.string, '; dplyr ', packageVersion('dplyr'))
'''


def _input(row):
    p, units = decode(row['inputs']), decode(row['units'])
    # The R call has one unit switch for both lipids. Preserve the mmol/L probes.
    unit = 'mmol/L' if any(units[k] == 'mmol/L' for k in adapters.LIPIDS) else 'mg/dL'
    for k in adapters.LIPIDS:
        p[k] = adapters.convert(k, p[k], units[k], unit)
    if p.get('hba1c') is not None:
        p['hba1c'] = adapters.convert('hba1c', p['hba1c'], units['hba1c'], '%')
    return dict(model=SPECS[row['task']]['options']['model'], age=p['age'], sex=p['sex'], sbp=p['sbp'],
                bp_tx=p['bp_treated'], total_c=p['total_chol'], hdl_c=p['hdl_chol'], statin=p['statin'],
                dm=p['diabetes'], smoking=p['smoker'], egfr=p['egfr'], bmi=p['bmi'], hba1c=p.get('hba1c'),
                uacr=p.get('uacr'), sdi=p.get('sdi'), chol_unit=unit)


def _release(root, version, path):
    folder = root / version
    (folder / 'R').mkdir(parents=True)
    with tarfile.open(sources.preventr(root, version), 'r:gz') as archive:
        for name in ('DESCRIPTION', 'LICENSE', 'R/helpers.R', 'R/estimate_risk.R', 'R/sysdata.rda'):
            with archive.extractfile('preventr/' + name) as member:
                (folder / name).write_bytes(member.read())
    result = folder / 'results.csv'
    subprocess.run(['Rscript', '--vanilla', '-', path, result, version], cwd=folder, input=DRIVER,
                   text=True, check=True, timeout=180)
    return unique((int(r['id']), r) for r in read_csv(result))


def _percent(value):
    percent = 100 * float(value)
    if not 0 <= percent <= 100:
        raise ValueError('invalid preventr fraction')
    return percent


def _crossings(events, case, cuts, fine, public):
    for cut in cuts:
        direction = (fine[1] >= cut) - (fine[0] >= cut)
        shown = (public[1] >= cut) - (public[0] >= cut)
        tag = f'{case}@{cut}'
        if direction:
            events['up' if direction > 0 else 'down'].append(tag)
        if shown != direction:
            if direction:
                events['hidden'].append(tag)
            if shown:
                events['created_up' if shown > 0 else 'created_down'].append(tag)


def _summary(pairs, key, group):
    task, scope = key
    outcome = SPECS[task]['options']['outcome']
    counts, reasons = Counter(), Counter()
    events = defaultdict(list)
    observed = hashlib.sha256()
    max_old = max_new = largest = 0.
    peak = ''
    for row, answers in group:
        case = row['source'] + ':' + row['case']
        actual = row['actual_pp']
        observed.update(gates.encoded([case, [None if a is None else [a[k] for k in (
            'reason', 'dropped', outcome, 'fine.' + outcome)] for a in answers]]))
        latest = answers[-1]
        if answers[0] is None:
            counts['unmapped'] += 1
        elif any(a['reason'] != latest['reason'] or a['dropped'] != latest['dropped'] for a in answers[:2]):
            raise ValueError(f'{task}/{case}: input handling changed between comparable releases')
        if latest['reason']:
            counts['both_rejected' if actual is None else 'port_only'] += 1
            if actual is not None:
                reasons[latest['reason']] += 1
            if latest['dropped']:
                counts['dropped'] += 1
                counts['dropped_prior'] += answers[0] is not None
            continue
        if actual is None:
            events['r_only'].append(case)
            continue
        counts['paired'] += 1
        fine = [_percent(a['fine.' + outcome]) for a in answers]
        public = [_percent(a[outcome]) for a in answers]
        p = adapters.entered(task, decode(row['inputs']), decode(row['units']))
        # Raw implementation comparisons also include stress rows outside our wrapper.
        previous = versions.old_prevent(task, [tuple(p[k] for k in FIELDS[task])], [actual])[0]
        old = abs(fine[0] - previous)
        new = max(abs(v - actual) for v in fine[1:])
        max_old, max_new = max(max_old, old), max(max_new, new)
        counts['old_misses'] += int(old > TOL)
        counts['new_misses'] += new > TOL
        counts['post_changes'] += fine[1] != fine[2] or public[1] != public[2]
        counts['display_misses'] += any(abs(versions.rounded(v) - shown) > TOL
                                        for v, shown in zip((previous, actual, actual), public, strict=True))
        shift = fine[1] - fine[0]
        counts['changed'] += abs(shift) > TOL
        counts['visible'] += public[1] != public[0]
        if abs(shift) > abs(largest):
            peak, largest = case, shift
        _crossings(events, case, cuts_for(task, p['age']), fine, public)
    if len(group) != pairs.counts[key]:
        raise ValueError(f'{task}/{scope}: partial preventr replay')
    return pairs.receipt(key) | dict(
        observed_sha256=observed.hexdigest(), paired=counts['paired'], port_only=counts['port_only'],
        port_only_fields=';'.join(f'{k}:{v}' for k, v in sorted(reasons.items())),
        r_only=len(events['r_only']), r_only_cases=';'.join(events['r_only']), both_rejected=counts['both_rejected'],
        unmapped_early_sdi=counts['unmapped'], default_omissions_0_1=counts['dropped_prior'],
        default_omissions_2=counts['dropped'], old_misses=counts['old_misses'], corrected_misses=counts['new_misses'],
        max_abs_old_pp=max_old, max_abs_corrected_pp=max_new, post_changes=counts['post_changes'],
        display_misses=counts['display_misses'], version_changes=counts['changed'], visible_changes=counts['visible'],
        largest_signed_shift_pp=largest, largest_case=peak,
        **{name: ';'.join(events[name]) for name in ('up', 'down', 'hidden', 'created_up', 'created_down')})


def _signals(groups):
    """Keep component change indicators only. A single model call produces three outcomes."""
    for (task, scope), group in groups.items():
        opts = SPECS[task]['options']
        if scope != 'accepted' or opts['outcome'] != 'ascvd':
            continue
        for row, answers in group:
            reason = answers[0]['reason']
            item = dict(model=opts['model'], source=row['source'], case=row['case'], reason=reason)
            for i, stage in enumerate(regressions.STAGES):
                left, right = answers[i:i+2]
                for end in OUTCOMES:
                    item[stage+'_'+end] = 'refused' if reason else regressions.signal(
                        _percent(left['fine.'+end]), _percent(right['fine.'+end]),
                        _percent(left[end]), _percent(right[end]))
            yield item


def run(root, out, rows):
    pairs = Bindings('preventr')
    profiles = defaultdict(dict)
    for row in rows:
        pairs.add(row)
        opts = SPECS[row['task']]['options']
        group = profiles[opts['model'], row['source'], row['case']]
        if opts['outcome'] in group:
            raise ValueError('duplicate preventr endpoint')
        group[opts['outcome']] = row
    inputs = []
    for group in profiles.values():
        if group.keys() != set(OUTCOMES) or len({(r['inputs'], r['units']) for r in group.values()}) != 1:
            raise ValueError('unpaired preventr endpoints')
        inputs.append(_input(group['ascvd']))
    path = root / 'preventr-inputs.csv'
    bundle.write_csv(path, inputs)
    releases = [_release(root, v, path) for v in RELEASES]
    grouped = defaultdict(list)
    for i, group in enumerate(profiles.values(), 1):
        sdi = inputs[i-1]['sdi']
        unmapped = sdi is not None and not 1 <= sdi <= 10
        answers = [results.pop(i, None) for results in releases]
        if [a is None for a in answers] != [unmapped, unmapped, False]:
            raise ValueError(f'wrong preventr response IDs at {i}')
        for row in group.values():
            grouped[row['task'], row['wrapper']].append((row, answers))
    if any(releases):
        raise ValueError('unexpected preventr responses')
    keys = sorted(grouped, key=lambda k: (TASKS.index(k[0]), k[1]))
    bundle.write_csv(out / 'preventr.csv', (_summary(pairs, k, grouped[k]) for k in keys))
    bundle.write_csv(out / regressions.SIGNALS.name, _signals(grouped))
