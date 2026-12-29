# SPDX-License-Identifier: MIT
"""Development-only corroboration, additional ClinRisk controls and portable result tables."""

from collections import Counter
from copy import deepcopy
import math
from math import floor

from . import adapters, band_audit, bundle, controls, gates, reconcile, repair_banks, repair_check, transfer, transfer_audit, versions
from .comparisons import TOL, record
from .registry import HERE, read_csv, read_json
from .repair_banks import ADDED, QRISK
from .repair_sources import FRS

DIAGNOSTIC = HERE / 'fixtures/repair-diagnostic.json'
DIAGNOSTIC_SHA256 = '90305f6960e89a080a00ea0b5930fb58c9b47e68e98488fbffca7a24b12af25f'


def corners(binary, challenges, out):
    cases = list(repair_banks._corners(QRISK, {}, enriched=False))
    normalized = [row for _, _, row in cases]
    local = adapters.exact(QRISK, normalized)
    developer = controls.c_scores(binary, normalized)
    rows = {}
    for (name, p, _), actual, expected in zip(cases, local, developer, strict=True):
        key = 'ClinRisk 2017 C', name
        rows[key] = record(QRISK, key[0], name, 'developer code', 'full', True, p, controls.units(QRISK),
                           float(actual), expected, wrapper='accepted', origin='constructed',
                           reason='Supplement only; shared ClinRisk coefficients. See ClinRisk notice.')
    bundle.write_csv(out / 'rank-corners.csv', rows.values())
    profiles = {k: p for k, (_, p, _) in zip(rows, cases, strict=True)}
    previous, trials = {}, []
    for fault in challenges.design['panels'][QRISK]['faults']:
        scores = transfer._scores(QRISK, fault, rows, profiles)
        hits = []
        for k, row in rows.items():
            trial = transfer._trial(QRISK, fault, k, row, scores, 0.)
            if trial['result'] == 'detected':
                hits.append(':'.join(k))
            trials.append(trial | dict(series='previous'))
        previous[fault] = hits
    common_trials = []
    common = transfer_audit._common(QRISK, rows, common_trials, [])
    columns = ('series', 'task', 'fault', 'check', 'case', 'clean', 'challenged', 'result')
    bundle.write_csv(out / 'rank-trials.csv', ({k: r[k] for k in columns} for r in trials+[r | dict(series='common') for r in common_trials]))
    return {'common': common['detected'], 'previous': previous}


def _alarms(folder, pools, extra):
    prior = read_json(folder / 'transfer-alarms.json')
    alarms = {key: prior[key] for key in pools if key != ADDED}
    alarms[ADDED] = deepcopy(alarms[QRISK])
    for group in alarms[ADDED]:
        hits = extra[group['series']]
        if hits.keys() != group['detected'].keys():
            raise ValueError('QRISK3 trial series differ')
        for target, new in hits.items():
            group['detected'][target].extend(new)
    return alarms


def _reconcile(folder, summary):
    # The new DP carries rank as well as both coverage objectives. Marginalize
    # it and require the complete earlier distributions, not just their means.
    old = {(r['pool'], r['calls'], r['series'], r['strategy']): r for r in read_csv(folder / 'transfer-summary.csv')
           if r['series'] in ('common', 'previous') and r['strategy'] != 'age extremes'}
    for r in summary:
        if r['pool'] == ADDED or r['strategy'] in ('rank', 'balanced'):
            continue
        key = r['pool'], str(r['calls']), r['series'], r['strategy']
        prior = old.pop(key)
        if any(str(r[k]) != v for k, v in prior.items()):
            raise ValueError(f'{key}: earlier challenge distribution changed')
    if old:
        raise ValueError('missing earlier comparator')


def _rounded(panel, x):
    if panel['patch'] == 'low-region':
        return round(round(x, 1))
    if panel['patch'] in ('heart-failure', 'batch-index', 'positive-lipids'):
        return x
    if panel['patch'] in ('unit-steps', 'diabetes-type', *FRS):
        return floor(10*x+.5)/10
    return round(x, 1)


def _category(patch, score, age):
    cuts = (5, 7.5, 20) if patch == 'category-cut' else (2.5, 7.5) if age < 50 else (5, 10)
    return repair_check.BANDS[patch][sum(score >= cut for cut in cuts)]


def _port(bank, cases):
    t = bank['task']
    rows = [adapters.normalize(t, adapters.entered(t, p, bank['units'])) for p in cases]
    if any(row is None for row in rows):
        raise ValueError('invalid comparison input for arithmetic check')
    return map(float, adapters.exact(t, rows))


def _validation(data, outcomes):
    # No fixed-answer check supplies a selection criterion or changes a hit.
    for name, panel in sorted(data['panels'].items()):
        bank = data['banks'][panel['bank']]
        patch = panel['patch']
        tally = Counter()
        keys = list(bank['requests'])
        if panel['field'] == 'band':
            numeric = outcomes['PCE numeric' if patch == 'category-cut' else 'age numeric']
            expected = [_category(patch, numeric[k][1], bank['requests'][k]['age']) for k in keys]
            check = 'cut rule on fixed reported score'
        else:
            expected = [_rounded(panel, x) for x in _port(bank, bank['requests'].values())]
            check = 'local port at returned precision'
        for key, target in zip(keys, expected, strict=True):
            matches = tuple(repair_check.change(panel, x, target)[0] == 'same' for x in outcomes[name][key])
            tally[matches] += 1
        yield dict(panel=name, patch=patch, role=panel['role'], check=check, n=len(keys),
                   both=tally[True, True], fixed_only=tally[False, True], parent_only=tally[True, False],
                   neither=tally[False, False])


def _op_variants(p):
    # Compare one common centering difference, then the three additional
    # male coefficient differences. These are source constants, not estimates.
    beta, survival, center, scales = reconcile.CHART['SCORE2-OP', p['sex']]
    a, b = scales[reconcile.REGIONS.index(p['region'])]
    mmol = {k: p[k]*adapters.FACTOR for k in adapters.LIPIDS}
    terms = reconcile._terms(p | mmol, True)
    lp = math.log(-math.log(survival)) + math.sumprod(beta, terms)
    delta = 0.
    if p['sex'] == 'male':
        delta = sum((value-beta[i])*terms[i] for i, value in ((3, .0851), (4, -.3380), (7, -.0073)))

    def percent(z):
        return -100*math.expm1(-math.exp(a+b*z))

    return {'printed': percent(lp-center), 'omit mean': percent(lp),
            'omit mean and substitute male lipid terms': percent(lp+delta)}


def _residuals(data, outcomes):
    for name in ('PCE numeric', 'SCORE2-OP centers'):
        panel = data['panels'][name]
        bank = data['banks'][panel['bank']]
        for sex in ('female', 'male'):
            cases = {k: p for k, p in bank['requests'].items() if p['sex'] == sex}
            errors = {}
            for key, printed in zip(cases, _port(bank, cases.values()), strict=True):
                p = cases[key]
                if name == 'PCE numeric':
                    plus = versions.acc_precision(p, printed)
                    variants = {'printed': printed, 'Plus': plus, 'Plus and Omnibus means': versions.omnibus_precision(p, plus)}
                else:
                    variants = _op_variants(p)
                    if abs(variants['printed']-printed) > TOL:
                        raise ValueError('printed SCORE2-OP terms do not reproduce the port')
                fixed = outcomes[name][key][1]
                for step, value in variants.items():
                    errors.setdefault(step, {})[key] = abs(_rounded(panel, value)-fixed)
            for step, delta in errors.items():
                ids = [k for k, d in delta.items() if d > TOL]
                yield dict(panel=name, sex=sex, substitution=step, n=len(cases), disagreements=len(ids),
                           max_abs_pp=round(max(delta.values()), 1), cases=';'.join(ids))


def _witness_target(data, replay, patch, i, p):
    if patch == 'category-cut':
        return _category(patch, p, None), 'category at supplied cut'
    if patch == 'low-region':
        return (15, 19)[i], 'issue 2 confirmed example'
    if patch == 'age-gap':
        return 'class label', 'class rather than function at age 69.5'
    if patch == 'batch-index':
        key, = (k for k, q in data['banks']['ascvd']['requests'].items() if p == q)
        return replay['outcomes']['mixed ages'][key][1], 'scalar fixed result for same profile'
    if patch == 'heart-failure':
        return (8.1, 10.6)[i], 'vmtools example rounded to 0.1 pp'
    if patch == 'female-terms':
        return 2.1, 'Goff worked example (white female)'
    if patch == 'unit-steps':
        score, = _port(data['banks']['low'], [p])
        return floor(10*score+.5)/10, 'local SCORE2 equation at 0.1 pp'
    return None, 'reject input outside documented contract'


def _witnesses(data, replay):
    if data['witnesses'].keys() != replay['witnesses'].keys():
        raise ValueError('missing historical witness')
    for patch, cases in sorted(data['witnesses'].items()):
        observed = replay['witnesses'][patch]
        if len(observed) != len(cases):
            raise ValueError(f'{patch}: witness count differs')
        for i, p in enumerate(cases):
            a, b = observed[str(i)]
            ref, basis = _witness_target(data, replay, patch, i, p)
            def matches(x):
                if patch == 'age-gap':
                    return x in repair_check.BANDS[patch]
                if isinstance(ref, (int, float)):
                    if patch == 'heart-failure':
                        x = round(x, 1)
                    return abs(x-ref) <= TOL
                return ref == x
            yield dict(patch=patch, witness=i, input_sha256=gates.fingerprint(p), parent=a, fixed=b,
                       target='refusal' if ref is None else ref, criterion=basis,
                       parent_matches=int(matches(a)), fixed_matches=int(matches(b)))


def write(out, banks, challenges, extra):
    data = repair_banks.inputs(*banks, challenges, out)
    receipt = read_json(repair_banks.SELECTION)
    replay = read_json(repair_banks.REPLAY)
    if (replay['selection_sha256'] != gates.fingerprint(receipt) or TOL != repair_check.TOL
            or receipt['inputs_sha256'] != gates.fingerprint(data)):
        raise ValueError('paired source receipt or input bank differs')
    outcomes = replay['outcomes']
    alarms = _alarms(out, data['pools'], extra)
    results = repair_check.evaluate(data, outcomes, alarms)
    if repair_banks.certificate(data, results['repair-sets']) != receipt:
        raise ValueError('pre-execution set choices or API translations changed')
    _reconcile(out, results['rank-summary'])
    bundle.write_json(out / 'repair-inputs.json', data)
    bundle.write_json(out / 'repair-outcomes.json', outcomes)
    bundle.write_json(out / 'rank-alarms.json', alarms)
    bundle.write_csv(out / 'repair-validation.csv', _validation(data, outcomes))
    bundle.write_csv(out / 'repair-witnesses.csv', _witnesses(data, replay))
    for key, rows in results.items():
        bundle.write_csv(out / (key+'.csv'), rows)
    bundle.write_json(out / 'repair-receipt.json', {k: gates.fingerprint(v) for k, v in results.items()})
    band_audit.check_design(out, DIAGNOSTIC, DIAGNOSTIC_SHA256)
    bundle.write_csv(out / 'repair-residuals.csv', _residuals(data, outcomes))
