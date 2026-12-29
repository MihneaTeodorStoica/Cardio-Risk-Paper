# SPDX-License-Identifier: MIT
"""Run the dated single-fault design on earlier development comparisons only."""

from collections import Counter, defaultdict
import math

from . import adapters, bundle, faults, gates, lipid_check, readiness, versions
from .comparisons import compare
from .registry import FIELDS, HERE, decode, read_csv, read_json, unique

DESIGN = HERE / 'fixtures/challenge-design.json'
BOOK = 'workbook bound'
OPTIONAL = 'optional acceptance'


def _input(fault, p, units):
    if fault == 'reverse sex':
        return p | {'sex': 'female' if p['sex'] == 'male' else 'male'}
    if fault.startswith(('female ', 'male ')):
        sex, field = fault.split()
        return p | {field: 0} if p['sex'] == sex and p[field] else p
    if fault.startswith('round '):
        field = fault.split()[1]
        if units[field] != 'mmol/L':
            return p
        return p | {field: versions.rounded(p[field])}
    if fault == 'low region':
        return p | {'region': 'low'}
    if fault == 'reverse smoking':
        labels = FIELDS['QRISK3']['smoking']['labels']
        return p | {'smoking': labels[-1-labels.index(p['smoking'])]}
    if fault == 'reverse diabetes types':
        return p | {'diabetes': {'type1': 'type2', 'type2': 'type1', 'none': 'none'}[p['diabetes']]}
    if fault == 'erase UACR':
        return p | {'uacr': None}
    raise ValueError(f'unknown challenge: {fault}')


def _omit_interaction(score, p):
    # On the complementary log-log scale a change in LP is multiplied by
    # the regional slope. The intercept and all other terms stay fixed.
    from cvd_risk.score2 import coefficients as c
    sex = p['sex']
    slope = c.SCORE2_SCALES[sex][c.REGIONS.index(p['region'])][1]
    term = c.SCORE2_DIABETES[sex]['age_sbp'] * (p['age']-60)/5 * (p['sbp']-120)/20
    return -100 * math.expm1(math.log1p(-score/100) * math.exp(-slope * term))


def _scores(task, fault, rows, profiles):
    scores, batches = {}, defaultdict(list)
    for key, r in rows.items():
        clean, p = r['actual_pp'], profiles[key]
        if fault == 'fraction as percent':
            value = clean / 100
        elif fault == 'cap at 30':
            value = min(clean, 30.)
        elif fault == 'require UACR':
            value = None if p['uacr'] is None else clean
        elif fault == 'omit age by pressure':
            value = _omit_interaction(clean, p)
        else:
            changed = _input(fault, p, decode(r['units']))
            if changed is not p and changed != p:
                batches[r['units']].append((key, changed))
                continue
            value = clean
        scores[key] = value
    for units, batch in batches.items():
        values = adapters.probe(task, [p for _, p in batch], decode(units))
        for (key, _), value in zip(batch, values, strict=True):
            scores[key] = value
    return scores


def _trial(task, fault, key, row, scores, bound):
    source, case = key
    before, clean, value = row['outcome'], row['actual_pp'], scores[key]
    partner = ''
    if source == BOOK:
        before = faults.bounded_outcome(clean, clean, bound)
        after = faults.bounded_outcome(clean, value, bound)
    elif source == OPTIONAL:
        before = 'agree' if clean is not None else 'implementation rejected'
        after = 'agree' if value is not None else 'implementation rejected'
    else:
        expected = row['expected_pp']
        if source == 'unit pair':
            other = scores[BOOK, case.split(':')[0] + ':interior']
            partner = other - expected
            expected = other
        after = compare(value, expected, row['precision'])[0]
    return faults._trial(fault, task, source, case, before, after,
                         delta='' if value is None else value-clean, partner=partner, status_change=value is None)


def _extremes(profiles):
    chosen = set()
    for sex in ('female', 'male'):
        ordered = sorted((k for k, p in profiles.items() if p['sex'] == sex), key=lambda k: profiles[k]['age'])
        chosen.update((ordered[0], ordered[-1]))
    if len(chosen) != 4:
        raise ValueError('need two distinct checks for each sex')
    return chosen


def _previous_sets(out, alarms):
    for row in read_csv(out / 'fault-suites.csv'):
        if row['policy'] not in ('all', 'cache and acceptance'):
            continue
        keys = set(row['checks'].split(';'))
        missed = [f for f, hits in alarms.items() if hits.isdisjoint(keys)]
        yield dict(policy=row['policy'], checks=row['checks'], detected=len(alarms)-len(missed), missed=';'.join(missed))


class Challenges:
    def __init__(self):
        self.design = read_json(DESIGN)
        self.rows = defaultdict(list)

    def add(self, r):
        t, source = r['task'], r['source']
        if t not in self.design['panels']:
            return
        if t == faults.LAB and r['wrapper'] == 'accepted' and source == 'boundary':
            source = BOOK
        if t == 'PREVENT-ASCVD-UACR' and source == 'boundary' and ':absent:' in r['case']:
            source = OPTIONAL
        if source in self.design['panels'][t]['sources']:
            self.rows[t].append(((source, r['case']), r))

    def write(self, out):
        pins = {k if k.endswith('.py') else 'development/' + k: v
                for k, v in self.design['previous_sha256'].items()}
        gates.check_baseline(out, pins, 'challenge')
        portable = read_json(out / 'fault-probes.json')
        old = unique((v, k) for k, v in portable['patterns'].items())
        receipt, = (r for r in read_csv(readiness.RECEIPT) if r['task'] == faults.LAB)
        bound = float(receipt['max_abs_pp'])
        cases, summary, alarms = [], [], {}
        for task, panel in self.design['panels'].items():
            rows = unique(self.rows[task])
            if Counter(k[0] for k in rows) != panel['sources']:
                raise ValueError(f'{task}: challenge source panel differs')
            profiles = {k: decode(r['inputs']) for k, r in rows.items()}
            lipid = task == faults.LAB
            chosen = set(lipid_check.PROBES[1:]) if lipid else _extremes(profiles)
            status_key = lipid_check.PROBES[-1] if lipid else None
            for fault in panel['faults']:
                scores = _scores(task, fault, rows, profiles)
                full, small, hits = Counter(), Counter(), set()
                for key, r in rows.items():
                    trial = _trial(task, fault, key, r, scores, bound)
                    result = trial['result']
                    full[result] += 1
                    if result == 'detected':
                        hits.add(':'.join(key))
                        if trial['status_change'] and key[0] == BOOK:
                            hits.add('acceptance:' + key[1])
                    selected = ''
                    status_only = key == status_key or key[0] == OPTIONAL
                    if key in chosen:
                        selected = result
                        if status_only and not trial['status_change'] and result == 'detected':
                            selected = 'missed'
                        small[selected] += 1
                    cases.append(dict(task=task, fault=fault, check=key[0], case=key[1], wrapper=r['wrapper'],
                                      clean=trial['clean'], challenged=trial['challenged'], full=result,
                                      reduced_rule=('acceptance' if status_only else 'original') if selected else '', reduced=selected))
                pattern = alias = ''
                if lipid:
                    alarms[fault] = hits
                    pattern = lipid_check.signature(portable, [scores[k] for k in lipid_check.PROBES])
                    alias = old.get(pattern, 'unmatched')
                    if sum(s in '+-R' for s in pattern) != small['detected']:
                        raise ValueError('portable checker and selected verdicts differ')
                summary.append(dict(task=task, fault=fault, **_counts('full', full), **_counts('reduced', small),
                                    pattern=pattern, prior_match=alias))
        bundle.write_csv(out / 'challenge-cases.csv', cases)
        bundle.write_csv(out / 'challenge-summary.csv', summary)
        bundle.write_csv(out / 'challenge-suites.csv', _previous_sets(out, alarms))


def _counts(prefix, counts):
    return {prefix + '_n': counts.total(), **{prefix + '_' + k.replace(' ', '_'): counts[k] for k in
            ('detected', 'unchanged', 'missed', 'indeterminate', 'baseline flag')}}
