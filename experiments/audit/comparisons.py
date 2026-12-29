# SPDX-License-Identifier: MIT
"""One observation per task/source/case; classification never discards dissent."""

from collections import Counter, defaultdict
import math

from . import bundle, gates
from .known import REQUIRED
from .registry import INVENTORY, PROTOCOL, SPECS, TASKS, cleared, decode, read_csv
from .worked import interval

TOL = PROTOCOL['agreement']['tolerance_pp']
BULK = ('Globorisk R 1.0.2', 'ACC constants', 'WHO chart', 'ESC chart', 'MESA Table 2',
        'MESA age stress', 'MESA archived displays')
CONTROLS = frozenset(PROTOCOL['archived_answers']['fixed_controls'])
ARCHIVED = CONTROLS.union(PROTOCOL['archived_answers']['sources'])
CLASSES = ('full precision', 'display', 'chart', 'published example', 'independent port', 'none')
FAILURES = {'disagree', 'implementation rejected', 'reference rejected'}


def compare(actual, expected, precision, cuts=()):
    if any(x is not None and (not math.isfinite(x) or not 0 <= x <= 100) for x in (expected, actual)):
        raise ValueError('invalid percentage in paired record')
    if actual is None or expected is None:
        return ('both rejected' if actual is expected else
                'implementation rejected' if actual is None else 'reference rejected'), ''
    if precision == 'full':
        delta = actual - expected
        return ('agree' if abs(delta) <= TOL else 'disagree'), delta
    if precision == 'chart':
        return ('agree' if math.floor(actual + .5) == expected else 'disagree'), ''
    return interval(actual, expected, float(precision), cuts)


def cuts_for(t, age):
    for key in SPECS[t]['bands']:
        rule = PROTOCOL['bands'][key]
        if rule['ages'][0] <= age < rule['ages'][1]+1:
            return rule['cuts']
    return ()


def record(task, source, case, authority, precision, same, p, units, actual, expected,
           *, wrapper='not applicable', reason='', unavailable='', origin='known'):
    if unavailable:
        status, discrepancy = unavailable, ''
    else:
        status, discrepancy = compare(actual, expected, precision, cuts_for(task, p.get('age', -1)))
    if status in FAILURES and not reason:
        reason = 'unresolved difference'
    expected_status = 'not observed' if unavailable else ('accepted' if expected is not None else 'rejected')
    measured = 'unavailable' if unavailable in ('unavailable', 'unsupported treatment') else (
        'accepted' if actual is not None else 'rejected')
    return dict(task=task, source=source, case=str(case), origin=origin, authority=authority,
                same_version=int(same), precision=precision, wrapper=wrapper,
                implementation=measured, reference=expected_status, actual_pp=actual, expected_pp=expected,
                signed_pp=discrepancy if precision == 'full' else '',
                outside_interval_pp=discrepancy if precision not in ('full', 'chart') else '',
                outcome=status, reason=reason, inputs=gates.encoded(p).decode().strip(),
                units=gates.encoded(units).decode().strip())


def baseline_record(row):
    # Bind complete external materials but do not redistribute chart grids, raw
    # web sessions or entire third-party calculator datasets. Reacquire by ID.
    if row['source'] in BULK:
        return row | dict(inputs='external:' + gates.fingerprint(row), units='see source metadata',
                          actual_pp='', expected_pp='', signed_pp='', outside_interval_pp='', reason='')
    return row


def correction_display(row):
    """These local scores are required for the offline PREVENT correction check."""
    return (row['source'] == 'AHA ZIP blank'
            and SPECS[row['task']]['options']['model'] in ('hba1c', 'full'))


def _shared_rows(path):
    for row in read_csv(path):
        if row['source'] in ARCHIVED:
            if row['source'] not in CONTROLS and not correction_display(row):
                row['actual_pp'] = ''
            if row['expected_pp']:
                row['expected_pp'] = row['signed_pp'] = row['outside_interval_pp'] = ''
                row['reason'] += '; recorded answer omitted'
        yield row


def minimize_ledger(out):
    """Reduce only the known ledger, after every analysis that needs the original answers."""
    ledger = out / 'comparisons.csv'
    if bundle.digest(ledger) != PROTOCOL['secondary']['age_controls']['comparisons_sha256']:
        raise ValueError('original comparison evidence differs before projection')
    reduced = out / 'shared.csv'
    bundle.write_csv(reduced, _shared_rows(ledger))
    if bundle.digest(reduced) != PROTOCOL['archived_answers']['ledger_sha256']:
        raise ValueError('unexpected change to the shared comparison ledger')
    reduced.replace(ledger)


def evidence_class(row):
    if row['authority'] == 'paper':
        return 'published example'
    if row['authority'] == 'chart':
        return 'chart'
    if row['authority'] == 'independent port':
        return 'independent port'
    if row['authority'] in ('developer code', 'workbook', 'display'):
        return 'full precision' if row['precision'] == 'full' else 'display'
    return 'none'


class Adjudicator:
    def __init__(self):
        self.ids = set()
        self.counts = defaultdict(Counter)
        self.by_source = defaultdict(Counter)
        self.classes = defaultdict(set)
        self.conflicts = defaultdict(set)
        self.precise = set()
        self.fresh = defaultdict(Counter)
        self.known = defaultdict(Counter)

    def add(self, r):
        t, src, outcome = r['task'], r['source'], r['outcome']
        key = t, src, r['case']
        if key in self.ids or t not in INVENTORY:
            raise ValueError(f'unknown task or duplicate comparison: {key}')
        self.ids.add(key)
        self.by_source[t, src][outcome] += 1
        if r['origin'] == 'known':
            self.known[t][src] += 1
        c = self.counts[t]
        c[outcome] += 1
        fresh = r['origin'] == 'prospective'
        if fresh:
            c['fresh_attempted'] += 1
            if outcome in ('implementation rejected', 'reference rejected', 'both rejected'):
                c['fresh_rejected'] += 1
            elif outcome == 'indeterminate':
                c['fresh_indeterminate'] += 1
        if r['wrapper'] == 'rejected':
            c['wrapper_rejected'] += 1
        if r['reference'] == 'not observed':
            return
        if r['authority'] == 'internal':
            c['internal_checks'] += 1
            if outcome != 'agree':
                c['unit_failures'] += 1
                self.conflicts[t].add(src)
            return
        same = int(r['same_version'])
        if not same:
            c['other_version'] += 1
            if outcome in FAILURES:
                c['version_disagreements'] += 1
            return
        level = evidence_class(r)
        if outcome in FAILURES:
            if outcome == 'disagree' and r['reason'].startswith('intermediate rounding:'):
                c['intermediate_rounding'] += 1
            else:
                self.conflicts[t].add(src)
            if outcome == 'disagree':
                c['same_failures'] += 1
        if outcome in ('agree', 'compatible', 'disagree', 'indeterminate'):
            c['checked'] += 1
            self.classes[t].add(level)
            if fresh and outcome != 'indeterminate':
                c['fresh_comparable'] += 1
                if r['precision'] == 'full':
                    c['fresh_max_abs_pp'] = max(c['fresh_max_abs_pp'], abs(float(r['signed_pp'])))
                if outcome == 'disagree':
                    c['fresh_disagreement'] += 1
        if outcome in ('agree', 'compatible'):
            c['matched'] += 1
            if level == 'full precision' and r['authority'] in ('developer code', 'workbook'):
                # At zero the calcium term vanishes, even if its coefficient is wrong.
                if t != 'MESA-CHD-CAC' or decode(r['inputs'])['cac'] > 0:
                    self.precise.add(t)
            if fresh:
                self.fresh[t][level] += 1

    def permits_pass(self, task):
        counts = self.counts[task]
        return not (self.conflicts[task] or counts['same_failures'] or counts['indeterminate'])

    def _new_panel(self, task):
        """Grade new pairs separately from all earlier evidence and controls."""
        plan = PROTOCOL['reference']
        if task in plan['executable_authorizations']:
            level, n = 'full precision', plan['n']
        elif task in plan['manual_authorizations']:
            level, n = 'display', plan['manual_n']
        else:
            return 0, 'not planned', None
        c = self.counts[task]
        if not c['fresh_attempted']:
            result = 'pending'
        elif c['fresh_attempted'] != n or c['fresh_comparable'] != n:
            result = 'incomplete'
        elif self.fresh[task][level] == n:
            result = 'all matched'
        else:
            result = 'not all matched'
        return n, result, level

    def coverage(self, phase):
        rows = []
        for t in TASKS:
            c = self.counts[t]
            if dict(self.known[t]) != REQUIRED[t]:
                raise ValueError(f'{t}: incomplete planned fixtures: {dict(self.known[t])}')
            strongest = next((k for k in CLASSES if k in self.classes[t]), 'none')
            reason = INVENTORY[t]['limitations']
            status = 'unavailable' if strongest == 'none' else 'partial'
            planned, result, level = self._new_panel(t)
            if self.conflicts[t]:
                status = 'conflicted'
                reason = 'unresolved: ' + '; '.join(sorted(self.conflicts[t])) + '. ' + reason
            elif phase == 'references' and result == 'all matched' and self.permits_pass(t):
                status, strongest = 'pass', level
            rows.append(dict(task=t, phase=phase, status=status, strongest=strongest,
                             checked=c['checked'], matched=c['matched'], disagreement=c['same_failures'],
                             explained_rounding=c['intermediate_rounding'],
                             version_disagreements=c['version_disagreements'], unit_pairs=c['internal_checks'],
                             unit_failures=c['unit_failures'],
                             implementation_rejected=c['implementation rejected'], reference_rejected=c['reference rejected'],
                             both_rejected=c['both rejected'], indeterminate=c['indeterminate'],
                             other_version=c['other_version'], unsupported=c['unsupported treatment'],
                             wrapper_rejected=c['wrapper_rejected'], no_reference=c['no reference']+c['wrapper only'],
                             fresh_planned=planned, fresh_result=result,
                             fresh_max_abs_pp=c.get('fresh_max_abs_pp', ''),
                             fresh_attempted=c['fresh_attempted'], fresh_comparable=c['fresh_comparable'],
                             fresh_matched=sum(self.fresh[t].values()), fresh_disagreement=c['fresh_disagreement'],
                             fresh_rejected=c['fresh_rejected'], fresh_indeterminate=c['fresh_indeterminate'],
                             source_counts=gates.encoded({s: dict(v) for (task, s), v in self.by_source.items()
                                                        if task == t}).decode().strip(), reason=reason))
        return rows

    def learning_exclusion(self, row):
        t = row['task']
        plan = PROTOCOL['reference']
        if t in plan['panel_exclusions']:
            return plan['panel_exclusions'][t]
        if not SPECS[t]['implementation'] or row['status'] == 'conflicted':
            return row['reason']
        if t not in self.precise:
            reason = 'No same-version unrounded match with developer code or a developer workbook'
            return reason + (' with positive CAC' if t == 'MESA-CHD-CAC' else '')
        if t in plan['executable'] and t not in plan['executable_authorizations']:
            return 'Review required: executable reference and post-fit comparisons'
        if not cleared(t, PROTOCOL):
            return 'Review required: domain, local scoring, public scores, training and individual and joint weight release'
        return ''

    def eligibility(self, coverage):
        roster, exclusions = [], {}
        for r in coverage:
            t = r['task']
            if r['phase'] != 'references':
                raise ValueError('development cannot select a learning roster')
            if reason := self.learning_exclusion(r):
                exclusions[t] = reason
            else:
                roster.append(t)
        return dict(roster=roster, roster_sha256=gates.fingerprint(roster), exclusions=exclusions)
