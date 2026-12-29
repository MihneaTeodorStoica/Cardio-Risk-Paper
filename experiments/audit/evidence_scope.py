# SPDX-License-Identifier: MIT
"""Post hoc checks on the development ledger, not changes to adjudication or selection."""

from collections import Counter, defaultdict
from decimal import Decimal as D, ROUND_DOWN, ROUND_HALF_UP
from fractions import Fraction
from math import comb

from . import adapters, check_data, regressions, versions, worked
from .comparisons import TOL, correction_display
from .fingerprint_models import predict, score
from .registry import HERE, SPECS, TASKS, decode, read_csv, read_json, unique
from .selection import CHECKED


def _decimal(bounds, step, mode=ROUND_HALF_UP):
    lo, hi = (x.quantize(D(step), rounding=mode) for x in (bounds.lo, bounds.hi))
    if lo != hi:
        raise ValueError('numerical enclosure spans a reporting boundary')
    return lo


def intermediates(rows):
    """One rule for all four examples. Truncation is toward zero, even for a negative sum."""
    table = read_json(HERE / 'fixtures/pce-intermediates.json')['branches']
    for r in rows:
        model = predict(r['task'], decode(r['inputs']))
        source = table.pop(model.branch)
        linear = sum(model.factors[k] * b for k, b in model.printed.beta.items())
        risk = model.scores['table-a']
        if (risk - D(str(r['actual_pp']))).abs_max() > D(str(TOL)):
            raise ValueError('PCE calculation differs from the original case')
        values = dict(products=sum(map(D, source['products'])), published=D(source['sum']),
                      nearest=_decimal(linear, '.01'), truncated=_decimal(linear, '.01', ROUND_DOWN))
        # Change only the predictor; keep survival and centering fixed.
        alternative = {k: score(model.z - linear + v) for k, v in values.items()}
        yield dict(case=r['case'], branch=model.branch, predictor=_decimal(linear, '.000000001'),
                   **values, full_pp=_decimal(risk, '.000001'),
                   published_sum_pp=_decimal(alternative['published'], '.000001'),
                   reported_pp=r['expected_pp'], full_tenth=_decimal(risk, '.1'),
                   **{k+'_tenth': _decimal(v, '.1') for k, v in alternative.items()})
    if table:
        raise ValueError('missing PCE example branch')


def resolution(rows):
    """Compare each archived tenth with both assignments. A rejected R call is not a match."""
    signals = unique(((r['model'], r['case']), r) for r in read_csv(regressions.SIGNALS)
                     if r['source'] == 'AHA ZIP blank' and r['model'] in ('hba1c', 'full'))
    grouped = defaultdict(dict)
    profiles = {}
    endpoints = defaultdict(set)
    for r in rows:
        t, case = r['task'], r['case']
        opts = SPECS[t]['options']
        model = opts['model']
        key = model, case
        p = decode(r['inputs'])
        norm = adapters.normalize(t, adapters.entered(t, p, decode(r['units'])))
        if (norm is None or profiles.setdefault(key, norm) != norm or r['precision'] != '0.1'
                or p.get('sdi') is not None or p['hba1c'] is None):
            raise ValueError('incompatible PREVENT display inputs or precision')
        current = float(r['actual_pp'])
        if r['expected_pp'] == '':
            # Offline: the recorded strict match places the display in exactly
            # one tenth bin. This tests the old calculation, not the source.
            display = versions.rounded(current)
            if r['outcome'] != 'compatible' or worked.interval(current, display, .1)[0] != 'compatible':
                raise ValueError('archived PREVENT comparison does not identify a unique tenth')
        else:
            display = float(r['expected_pp'])
        old = versions.old_prevent(t, [norm], [current])[0]
        # A category cut is not a rounding edge. Check display compatibility alone.
        now, before = (worked.interval(x, display, .1)[0] for x in (current, old))
        signal = signals[key]
        refused = bool(signal['reason'])
        change = signal['correction_'+opts['outcome']]
        if refused != (change == 'refused') or (not refused and change != regressions.signal(
                old, current, versions.rounded(old), versions.rounded(current))):
            raise ValueError('PREVENT reconstruction differs from the recorded release comparison')
        group = grouped[t, p['sex'], p['diabetes']]
        if case in group:
            raise ValueError('duplicate archived PREVENT endpoint')
        group[case] = now, before, refused, change
        endpoints[key].add(opts['outcome'])
    if profiles.keys() != signals.keys():
        raise ValueError('incomplete PREVENT display series')
    if any(seen != {'ascvd', 'total_cvd', 'heart_failure'} for seen in endpoints.values()):
        raise ValueError('missing archived PREVENT endpoint')
    for t in TASKS:
        if not t.startswith('PREVENT-') or SPECS[t]['options']['model'] not in ('hba1c', 'full'):
            continue
        for sex, dm in regressions.BRANCHES:
            group = grouped[t, sex, dm]
            separated = [k for k, (a, b, _, _) in group.items() if a == 'compatible' and b == 'disagree']
            yield dict(task=t, sex=sex, diabetes=dm, displays=len(group), cases=';'.join(group),
                       corrected_compatible=sum(a == 'compatible' for a, *_ in group.values()),
                       both_compatible=sum(a == b == 'compatible' for a, b, *_ in group.values()),
                       indeterminate=sum('indeterminate' in (a, b) for a, b, *_ in group.values()),
                       corrected_only=len(separated), corrected_only_cases=';'.join(separated),
                       strict_R_refused=';'.join(k for k, v in group.items() if v[2]),
                       strict_R_paired=sum(not v[2] for v in group.values()),
                       strict_R_changed_tenth=sum(v[3] in ('both', 'public') for v in group.values()),
                       strict_R_paired_corrected_only=sum(not group[k][2] for k in separated))


class Evidence:
    """Keep the original pair denominator; vary what kind of answer is available."""

    def __init__(self):
        self.counts = defaultdict(Counter)
        self.pce = []
        self.prevent = []

    def add(self, r):
        if r['origin'] not in ('known', 'constructed'):
            raise ValueError('expected development evidence only')
        if not int(r['same_version']) or r['authority'] == 'internal' or r['reference'] == 'not observed':
            return
        t = r['task']
        c = self.counts[t]
        inside = r['wrapper'] == 'accepted'
        if r['outcome'] not in CHECKED:
            c[r['outcome']] += 1
            c['accepted_refusals'] += inside
            return
        miss = r['outcome'] == 'disagree'
        available = {'all': True, 'no_forms': r['authority'] != 'display',
                     'no_forms_or_charts': r['authority'] not in ('display', 'chart'),
                     'unrounded_developer': r['authority'] in ('workbook', 'developer code') and r['precision'] == 'full',
                     'validator': inside}
        for view, include in available.items():
            if include:
                c[view] += 1
                c[view+'_misses'] += miss
        if t == 'PCE-2013' and r['source'] == 'paper':
            self.pce.append(r)
        if correction_display(r):
            self.prevent.append(r)

    def scope(self, coverage):
        for t, r in zip(TASKS, coverage, strict=True):
            c = self.counts[t]
            if (t != r['task'] or r['phase'] != 'develop' or c['all'] != int(r['checked'])
                    or c['all_misses'] != int(r['disagreement'])):
                raise ValueError(f'{t}: development pairs differ from original adjudication')
            counts = {k+suffix: c[k+suffix] for k in ('all', 'no_forms', 'no_forms_or_charts',
                      'unrounded_developer', 'validator') for suffix in ('', '_misses')}
            yield dict(task=t, status=r['status'], strongest=r['strongest'], **counts,
                       implementation_refused=c['implementation rejected'], reference_refused=c['reference rejected'],
                       both_refused=c['both rejected'], validator_accepted_refusals=c['accepted_refusals'],
                       planned=int(r['fresh_planned']))

    def tables(self, coverage, readiness):
        scope = list(self.scope(coverage))
        yield 'evidence-scope', scope
        yield 'panel-scope', panel_scope(scope, readiness)
        yield 'pce-intermediates', intermediates(self.pce)
        yield 'prevent-resolution', resolution(self.prevent)


def panel_scope(evidence, readiness):
    """Partition the inventory by the plan, not by success on any future input."""
    groups = defaultdict(list)
    for task, row, plan in zip(TASKS, evidence, readiness, strict=True):
        if (row['task'] != task or plan['task'] != task or row['status'] != plan['development_status']
                or bool(row['planned']) != (plan['authorized_reference'] == 'executable')):
            raise ValueError(f'{task}: evidence and reference plan differ')
        if row['planned']:
            group = ('planned without prior barrier' if plan['pass_possible_if_new_match'] == 'True'
                     else 'planned with prior barrier')
        else:
            group = 'executable not selected' if plan['executable'] else 'no executable'
        groups[group].append(row)
    for group, rows in groups.items():
        misses = sum(r['all_misses'] for r in rows)
        no_forms = sum(r['no_forms_misses'] for r in rows)
        yield dict(group=group, variants=len(rows), with_pairs=sum(r['all'] > 0 for r in rows),
                   with_unrounded=sum(r['unrounded_developer'] > 0 for r in rows),
                   unrounded_pairs=sum(r['unrounded_developer'] for r in rows),
                   unrounded_misses=sum(r['unrounded_developer_misses'] for r in rows),
                   with_mismatch=sum(r['all_misses'] > 0 for r in rows), mismatches=misses,
                   display_misses=misses-no_forms,
                   chart_misses=no_forms-sum(r['no_forms_or_charts_misses'] for r in rows),
                   planned_pairs=sum(r['planned'] for r in rows),
                   tasks=';'.join(r['task'] for r in rows))


def opportunity(n, hits, calls):
    """An alarm is forced iff there are too few quiet inputs to fill the budget."""
    if not (0 <= hits <= n and 1 <= calls <= n):
        raise ValueError('invalid alarm count or call budget')
    if not hits:
        return 'impossible'
    return 'forced' if n-hits < calls else 'choice matters'


def choices(data, summary, pairs):
    """No new selector. Only generated menus have a unique specified order."""
    outcomes = unique(((p['panel'], p['call']), p) for p in pairs if p['role'] == 'repair')
    for r in summary:
        menu = r['menu']
        if r['role'] != 'repair' or r['strategy'] != ('balanced' if menu == 'original' else 'ordered'):
            continue
        panel = r['panel']
        pool = data['banks'][data['panels'][panel]['menus'][menu]]
        calls = [outcomes[panel, entry['call']] for entry in pool['calls']]
        b, h, k = len(calls), sum(int(p['alarm']) for p in calls), int(r['calls'])
        status = opportunity(b, h, k)
        n = comb(b, k)
        selected = Fraction(r['detection'])
        if (len({p['entered'] for p in calls}) != b or (b, h) != (int(r['n']), int(r['changed']))
                or not int(status == 'forced') <= selected <= int(status != 'impossible')):
            raise ValueError(f'{panel}: inconsistent menu or selection')
        first = ''
        if menu != 'original':
            first = next((p['result'] for p in calls[:k] if int(p['alarm'])), '')
            if selected != int(bool(first)):
                raise ValueError(f'{panel}: first alarm differs from ordered detection')
        yield dict(cohort=r['cohort'], repository=r['repository'], patch=r['patch'], panel=panel,
                   menu=menu, calls=k, available=b, alarms=h, opportunity=status, selected=selected,
                   uniform=Fraction(n-comb(b-h, k), n), first_generated_alarm=first)


def main():
    """Rebuild the development tables from saved records, without downloading or scoring profiles."""
    from . import readiness, sources
    sources.environment()
    readiness.development()
    dev = HERE / 'development'
    evidence = Evidence()
    for row in read_csv(dev / 'comparisons.csv'):
        evidence.add(row)
    tables = {name: list(rows) for name, rows in evidence.tables(
        read_csv(dev / 'coverage.csv'), read_csv(dev / 'readiness.csv'))}
    tables['probe-choice'] = list(choices(read_json(dev / 'probe-inputs.json'), read_csv(dev / 'probe-summary.csv'),
                                          read_csv(dev / 'probe-pairs.csv')))
    for name, rows in tables.items():
        check_data.verify_table(name, rows)
    print(f'Verified {len(tables)} development tables. No prospective observations.')
    for row in tables['panel-scope']:
        print(row['group'], 'variants:', row['variants'], 'prior mismatches:', row['mismatches'],
              'unrounded pairs:', row['unrounded_pairs'])
    for key in ('all', 'no_forms', 'no_forms_or_charts', 'unrounded_developer', 'validator'):
        rows = tables['evidence-scope']
        print(key, 'tasks with pairs:', sum(r[key] > 0 for r in rows),
              'with a mismatch:', sum(r[key+'_misses'] > 0 for r in rows))
    rows = tables['prevent-resolution']
    print('PREVENT outputs:', sum(r['displays'] for r in rows), 'corrected only:',
          sum(r['corrected_only'] for r in rows), 'compatible with both:', sum(r['both_compatible'] for r in rows))
    print('PCE sums consistent with truncation toward zero:',
          sum(r['published'] == r['truncated'] for r in tables['pce-intermediates']))
    for cohort in ('known', 'new'):
        for menu in ('original', 'valid', 'generated'):
            groups = defaultdict(set)
            for r in tables['probe-choice']:
                if (r['cohort'], r['menu'], r['calls']) == (cohort, menu, 5):
                    groups[r['patch']].add(r['opportunity'])
            print(cohort, menu, 'changes:', dict(Counter(next(iter(v)) if len(v) == 1 else 'mixed' for v in groups.values())))


if __name__ == '__main__':
    main()
