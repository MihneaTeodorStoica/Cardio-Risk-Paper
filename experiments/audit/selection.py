# SPDX-License-Identifier: MIT
"""Exploratory views of known evidence. No eligibility decisions or new cases."""

from collections import Counter, defaultdict

from . import bundle, demo, gates
from .comparisons import FAILURES, TOL, cuts_for
from .registry import INVENTORY, TASKS, decode, read_csv, unique

VIEWS = ('printed equation', 'workbook', 'display', 'paper', 'chart', 'developer code', 'independent port')
CHECKED = ('agree', 'compatible', 'disagree', 'indeterminate')
BOOK = 'Appendix 2 recalculated'
DIABETES = 'SCORE2-Diabetes'


def _status(checked, conflict):
    if conflict:
        return 'conflicted'
    return 'partial' if checked else 'no comparison'


def views(coverage, groups, conflicts, summaries):
    """Use the adjudicator's conflict sources, not a vote over matches or an error rate."""
    counts = defaultdict(Counter)
    sources = defaultdict(set)
    for (task, source, same, authority, _precision, outcome), n in groups.items():
        # The Table 2 calculation also appears in reconciliation. Count it once there.
        if authority == 'none' or source == 'MESA Table 2':
            continue
        key = task, authority
        if authority not in VIEWS:
            raise ValueError(f'unmapped comparison authority: {authority}')
        sources[key].add(source)
        c = counts[key]
        if outcome == 'unsupported treatment':
            c['unsupported'] += n
        elif not same:
            c['other_version'] += n
            if outcome in FAILURES:
                c['other_version_failures'] += n
        else:
            c[outcome] += n
    for row in summaries:
        # The recalculated Appendix 2 rows already belong to the workbook view.
        if row['task'] == DIABETES:
            continue
        key = row['task'], 'printed equation'
        sources[key].add(row['calculation'])
        counts[key]['agree'] += row['n'] - row['over_tolerance']
        counts[key]['disagree'] += row['over_tolerance']
    for base in coverage:
        t = base['task']
        for view in VIEWS:
            key = t, view
            c = counts[key]
            checked = sum(c[k] for k in CHECKED)
            # In particular, PCE's explained intermediate rounding remains a miss,
            # not an unresolved conflict. A one-sided rejection can itself conflict.
            conflict = (c['disagree'] > 0 if view == 'printed equation'
                        else not sources[key].isdisjoint(conflicts.get(t, ())))
            status = _status(checked, conflict)
            yield dict(task=t, view=view, all_sources=base['status'], view_only=status,
                       checked=checked, matched=c['agree'] + c['compatible'], disagreements=c['disagree'],
                       indeterminate=c['indeterminate'], implementation_rejected=c['implementation rejected'],
                       reference_rejected=c['reference rejected'], both_rejected=c['both rejected'],
                       other_version=c['other_version'], other_version_failures=c['other_version_failures'],
                       unsupported=c['unsupported'], sources=';'.join(sorted(sources[key])))


def _linked(task, calculation, target, data):
    """Restrict an existing arithmetic or workbook series to exactly the target inputs."""
    def identity(i, p):
        # The MESA table includes input-only probes. A repeated no-CAC projection
        # of such a probe must not replace the numbered figure example.
        return (i if calculation == 'MESA Table 2' else None, gates.encoded(p))

    cases, scores, _ = data[task, calculation]
    lookup = unique((identity(i, p), (i, ref, score))
                    for (i, p, ref), score in zip(cases, scores, strict=True))
    cases, scores, _ = data[task, target]
    for (i, p, display), score in zip(cases, scores, strict=True):
        if display is None:
            continue  # Refusals remain in the eligibility columns, not the numerical denominator.
        key = identity(i, p)
        if key not in lookup:
            raise ValueError(f'{task} {target} {i}: no matching input in {calculation}')
        j, value, original = lookup[key]
        if abs(score-original) > TOL:
            raise ValueError(f'{task} {target} {i}: implementation changed on the same input')
        yield i, j, score, value


def pairs(data, by_source, summaries):
    """Count misses on common inputs, not differences between unrelated case series."""
    equation = defaultdict(Counter)
    for row in summaries:
        if row['task'] != DIABETES:
            equation[row['task']].update(n=row['n'], misses=row['over_tolerance'])
    for t in TASKS:
        if t == DIABETES:
            calculation, targets = BOOK, ('paper', 'graphical abstract', 'U-Prevent Diabetes')
        elif t.startswith('MESA-'):
            calculation, targets = 'MESA Table 2', ('MESA Figure 2',)
        elif t.startswith('Reynolds-'):
            calculation, targets = 'printed Model B equation', ('paper',)
        elif t in ('SCORE2', 'SCORE2-OP'):
            calculation, targets = 'printed equation at inferred inputs', ('ESC chart',)
        else:
            continue
        for target in targets:
            c = by_source[t, target]
            checked = sum(c[k] for k in CHECKED)
            links = {}
            if calculation in (BOOK, 'MESA Table 2'):
                # The two batches for each task use identical field definitions and entered units.
                misses = 0
                for i, j, actual, value in _linked(t, calculation, target, data):
                    links[str(i)] = str(j)
                    misses += int(abs(actual-value) > TOL)
                n = len(links)
            else:
                # reconcile.check uses the very same paper or ESC batch, including both sexes.
                n, misses = equation[t]['n'], equation[t]['misses']
            if n != checked:
                raise ValueError(f'{t} {target}: incomplete common-input comparison')
            yield dict(task=t, calculation=calculation, output=target, paired=n,
                       calculation_misses=misses, output_misses=c['disagree'], indeterminate=c['indeterminate'],
                       implementation_rejected=c['implementation rejected'], reference_rejected=c['reference rejected'],
                       both_rejected=c['both rejected'],
                       output_to_calculation=gates.encoded(links).decode().strip() if links else 'same case IDs')


def write(out, coverage, prior, audit, summaries, data):
    bundle.write_csv(out / 'reference-sensitivity.csv', views(coverage, prior.counts, audit.conflicts, summaries))
    bundle.write_csv(out / 'reference-pairs.csv', pairs(data, audit.by_source, summaries))


def examples(out, rows, data):
    """Keep the original units and case keys, but no raw chart grid or external calculator."""
    records = []
    for row in rows:
        if row['origin'] != 'known' or not row['same_version']:
            raise ValueError('reviewer examples must be known, version-matched comparisons')
        item = {k: row[k] for k in ('task', 'source', 'case', 'actual_pp', 'expected_pp', 'precision', 'outcome')}
        records.append(dict(item, inputs=decode(row['inputs']), units=decode(row['units'])))
    charts = []
    for r in read_csv(out / 'score2-chart-cases.csv'):
        task, case = r['task'], r['case']
        if (task, case) not in demo.CHARTS:
            continue
        age = next(p['age'] for i, p, _ in data[task, 'ESC chart'][0] if str(i) == case)
        values = {k: float(v) if k.endswith('_pp') else int(v)
                  for k, v in r.items() if k not in ('task', 'case')}
        charts.append(dict(task=task, case=case, cuts=cuts_for(task, age), **values))
    ids = {r['task'] for r in records} | {r['task'] for r in charts}
    package = dict(tolerance_pp=TOL, examples=records, charts=charts,
                   primary_doi={t: INVENTORY[t]['doi'] for t in ids}, guideline_doi='10.1093/eurheartj/ehab484')
    demo.describe(package)  # Reject a detached example before issuing the development receipt.
    bundle.write_json(out / 'reviewer-cases.json', package)
