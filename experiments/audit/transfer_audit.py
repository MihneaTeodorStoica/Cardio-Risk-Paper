# SPDX-License-Identifier: MIT
"""Transfer an input-only selection rule, not fitted coefficients or favored cases."""

from collections import Counter, defaultdict
import math

from . import adapters, bundle, controls, faults, gates, regressions, transfer, transfer_ceilings, transfer_check
from .registry import FIELDS, HERE, SPECS, decode, read_csv, unique


def _calls(task, profiles, units, *, historical=False, omitted=()):
    fields, spec = FIELDS[task], SPECS[task]
    varying = {f for f in fields if len({units[k][f] for k, p in profiles.items() if p[f] is not None}) > 1}
    calls = []
    for key, p in profiles.items():
        source, case = key
        standard = adapters.entered(task, p, units[key])
        tokens, edges = [], []
        for f, meta in fields.items():
            if f in omitted:
                continue
            value = standard[f]
            if f in spec['optional']:
                tokens.append(f + (':absent' if value is None else ':present'))
            if value is None or f == 'sex' or f in spec['fixed']:
                continue
            if meta['kind'] in ('flag', 'category'):
                tokens.append(f'{f}:{p[f]}')
            else:
                if f in varying:
                    tokens.append(f'{f}:{units[key][f]}')
                for side in ('low', 'high'):
                    if value == meta[side]:
                        edges.append(f'{f}:{side}')
        # In a release comparison the versions both score this one request.
        # Only a unit-equivalence assertion needs a second, standard-unit call.
        partner = ''
        if source == 'unit pair' and not historical:
            partner = transfer.BOOK + ':' + case.split(':')[0] + ':interior'
        entered = [p, units[key]] if not omitted else [{f: v for f, v in p.items() if f not in omitted},
                                                         {f: v for f, v in units[key].items() if f not in omitted}]
        calls.append(dict(call=':'.join(key), sex=p['sex'], check=source, requires=partner,
                          boundary=';'.join(edges), flags_units=';'.join(tokens),
                          entered=gates.fingerprint(entered),
                          standard=gates.fingerprint([None if v is None else float(v)
                                                      for f, v in standard.items() if f not in omitted])))
    return calls


def _pool(task, rows, *, historical=False):
    profiles = {k: decode(r['inputs']) for k, r in rows.items()}
    units = {k: decode(r['units']) for k, r in rows.items()}
    calls = _calls(task, profiles, units, historical=historical)
    extremes = [] if task == faults.LAB else sorted(':'.join(k) for k in transfer._extremes(profiles))
    return dict(calls=calls, extremes=extremes)


def _change(clean, p, center, sex, term):
    if p['sex'] != sex or clean in (0, 100):
        return clean
    age = math.log(p['age']/center['age'])
    sbp = math.log(p['sbp']/center['sbp'])
    delta = {'age': age, 'pressure': sbp, 'age by pressure': age*sbp}[term]
    if not delta:
        return clean
    return -100*math.expm1(math.log1p(-clean/100)*math.exp(delta))


def _common(task, rows, trials, summary):
    bound = faults._control_bound(list(rows.values())) if task == faults.LAB else 0.
    profiles = {k: decode(r['inputs']) for k, r in rows.items()}
    detected = {}
    for sex in ('female', 'male'):
        center = controls.control(task, int(sex == 'male'))
        for term in ('age', 'pressure', 'age by pressure'):
            fault = sex + ' ' + term
            scores = {k: _change(r['actual_pp'], profiles[k], center, sex, term) for k, r in rows.items()}
            results = Counter()
            hits = []
            for k, row in rows.items():
                trial = transfer._trial(task, fault, k, row, scores, bound)
                verdict = trial['result']
                results[verdict] += 1
                if verdict == 'detected':
                    hits.append(':'.join(k))
                trials.append({name: trial[name] for name in ('task', 'fault', 'check', 'case', 'clean', 'challenged', 'result')}
                              | dict(wrapper=row['wrapper']))
            detected[fault] = hits
            summary.append(dict(task=task, fault=fault, age_center=center['age'], sbp_center=center['sbp'], n=len(rows),
                                activated=results['detected']+results['missed']+results['indeterminate'],
                                detected=results['detected'], missed=results['missed'], indeterminate=results['indeterminate'],
                                unchanged=results['unchanged'], baseline_flags=results['baseline flag']))
    return dict(task=task, series='common', resolution='', detected=detected)


def _historical(history, model):
    for task, observed in history.observed.items():
        if SPECS[task]['options']['model'] != model:
            continue
        for stage in regressions.STAGES:
            for mode in ('internal', 'public'):
                detected = {f'{sex} diabetes={dm}': [] for sex, dm in regressions.BRANCHES}
                for k, signal in observed.items():
                    if signal[stage] in ('both', mode):
                        p = history.profiles[model][k]
                        detected[f"{p['sex']} diabetes={p['diabetes']}"].append(':'.join(k))
                yield dict(task=task, series=stage, resolution=mode, detected=detected)


def _reconcile(out, sets, summary):
    budgets = unique(((int(r['calls']), r['strategy']), r) for r in read_csv(out / 'budgets.csv') if r['pool'] == 'all')
    objectives = {(r['calls'], r['strategy']): str(r['objective']) for r in sets if r['pool'] == faults.LAB}
    releases = unique(((r['task'], r['comparison'], r['resolution']), r) for r in read_csv(out / 'release-subsets.csv'))
    for r in summary:
        if r['task'] == faults.LAB and r['series'] == 'previous':
            key = r['calls'], r['strategy']
            prior = budgets[key]
            if (objectives[key] != prior['objective'] or r['sets'] != int(prior['sets'])
                    or r['histogram'] != ';'.join(prior[f'later_{i}'] for i in range(12))):
                raise ValueError(f'{key}: transfer does not reproduce original Framingham distribution')
        if r['series'] in regressions.STAGES and r['calls'] == 4 and r['strategy'] == 'uniform':
            prior = releases[r['task'], r['series'], r['resolution']]
            if (r['sets'], r['sets']-r['none'], r['all']) != tuple(int(prior[k]) for k in ('subsets', 'any_alarm', 'all_branches')):
                raise ValueError(f"{r['task']}: four-call historical counts differ")


def write(out, design, challenges, history):
    inputs = dict(budgets=[design['primary_calls'], design['other_calls']], pools={})
    series, trials, totals = {}, [], []
    previous = defaultdict(lambda: defaultdict(list))
    for r in read_csv(out / 'challenge-cases.csv'):
        hits = previous[r['task']][r['fault']]
        if r['full'] == 'detected':
            hits.append(r['check'] + ':' + r['case'])
    for task, data in challenges.rows.items():
        rows = unique(data)
        inputs['pools'][task] = _pool(task, rows)
        series[task] = [dict(task=task, series='previous', resolution='', detected=previous[task]),
                        _common(task, rows, trials, totals)]
    for model, task in (('hba1c', 'PREVENT-ASCVD-HbA1c'), ('full', 'PREVENT-ASCVD-full')):
        pool = 'preventr ' + model
        inputs['pools'][pool] = _pool(task, history.requests[model], historical=True)
        series[pool] = list(_historical(history, model))
    sets, summary, details = transfer_check.evaluate(inputs, series)
    _reconcile(out, sets, summary)
    bundle.write_json(out / 'transfer-inputs.json', inputs)
    bundle.write_json(out / 'transfer-alarms.json', series)
    bundle.write_json(out / 'transfer-receipt.json', dict(sets=gates.fingerprint(sets), summary=gates.fingerprint(summary),
                                                        details=gates.fingerprint(details)))
    bundle.write_csv(out / 'transfer-sets.csv', sets)
    bundle.write_csv(out / 'transfer-summary.csv', summary)
    bundle.write_csv(out / 'transfer-targets.csv', details)
    bundle.write_csv(out / 'common-trials.csv', trials)
    bundle.write_csv(out / 'common-summary.csv', totals)
    bundle.write_csv(out / 'transfer-ceilings.csv', transfer_ceilings.ceilings(inputs, series, sets, summary))
