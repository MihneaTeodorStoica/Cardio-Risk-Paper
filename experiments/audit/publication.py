# SPDX-License-Identifier: MIT
"""Article fragments from paired records, never from development observations."""

from collections import Counter, defaultdict
import os
from pathlib import Path
import shutil
from statistics import median, mean
import subprocess
import tempfile

from paper.bind_tables import bind_namespace
from . import sources
from .registry import FIELDS, INVENTORY, PROTOCOL, ROOT, SPECS, TASKS, read_csv, read_json, unique

PRIMARY = PROTOCOL['primary_band']


def _short(t):
    family = INVENTORY[t]['family']
    endpoint = {'Framingham': 'General CVD', 'Globorisk': 'CHD/MI/stroke', 'MESA': 'CHD', 'PCE': 'ASCVD',
                'QRISK3': 'CHD/stroke/TIA', 'Reynolds': 'Major CV events', 'SCORE2': 'CV death/MI/stroke',
                'SMART': 'Recurrent CV events', 'WHO': 'MI/stroke'}.get(family)
    if family == 'PREVENT':
        endpoint = t.split('-')[1]
    pop = {'Reynolds-Men': 'M, no DM', 'Reynolds-Women': 'F', 'SCORE2-Diabetes': 'T2D',
           'SMART': 'Arterial disease', 'SMART2': 'ASCVD'}.get(t, 'Primary')
    if FIELDS[t]:
        age = FIELDS[t]['age']
        pop += f" {age['low']}–{age['high']}"
    return f'{pop}; {endpoint}'


def _reason(t, status, exclusions):
    if t not in exclusions:
        return 'fewer than two eligible tasks'
    if t in PROTOCOL['reference']['panel_exclusions']:
        return exclusions[t]
    if not SPECS[t]['implementation']:
        return 'no port'
    if status == 'conflicted':
        return 'conflict'
    if status == 'unavailable':
        return 'no comparator'
    if 'unrounded' in exclusions[t]:
        return 'no unrounded check'
    if 'executable reference' in exclusions[t]:
        return 'reference use not cleared'
    return 'domain or rights not cleared'


def table1(coverage, eligible, fit_rows):
    broad = defaultdict(list)
    for r in fit_rows:
        if r['panel'] == 'broad' and r['arm'] == 'shared_update':
            broad[r['task']].append(r)
    expected = eligible['roster'] if len(eligible['roster']) >= 2 else []
    if set(expected) != broad.keys():
        raise ValueError('Table 1 does not cover the fitted roster')
    if not expected:
        lines = ['Table 1. Reference evidence for the 32 calculator variants.', '',
                 '| Task and source | Population; outcome | Strongest evidence | New panel | Combined status |',
                 '|:----------------|:--------------------|:-------------------|:----------|:----------------|']
        for t in TASKS:
            r = coverage[t]
            cells = [f"{t} [@{INVENTORY[t]['primary_key']}]", _short(t), r['strongest'], r['fresh_result'], r['status']]
            lines.append('| ' + ' | '.join(cells) + ' |')
        lines += ['', 'New panel refers only to the planned developer comparisons. Combined status also includes earlier evidence and controls. '
                  'A missing panel is not a mismatch. See reference-coverage.csv for reasons. Fewer than two variants qualified for fitting.',
                  '', 'Ages are study ranges (years). F, female; M, male; DM, diabetes mellitus; T2D, type 2 diabetes; CV, cardiovascular; '
                  'CVD, cardiovascular disease; CHD, coronary heart disease; ASCVD, atherosclerotic CVD; MI, myocardial infarction; '
                  'TIA, transient ischaemic attack; HF, heart failure.', '']
        return '\n'.join(lines)
    lines = ['Table 1. Reference evidence and update-matched shared network on broad synthetic profiles.', '',
        '| Task and source | Population; outcome | Reference | n | Bias | MAE | P99 | Max ± |',
        '|:----------------|:--------------------|:----------|--:|-----:|----:|----:|------:|']
    for t in TASKS:
        entry = coverage[t]
        key = INVENTORY[t]['primary_key']
        status = entry['status']
        evidence = status + (': '+entry['strongest'] if entry['strongest'] != 'none' else '')
        if int(entry['fresh_planned']):
            evidence += '; new: ' + entry['fresh_result']
        if t in broad:
            task = broad[t]
            if len({r['n'] for r in task}) != 1 or len({r['seed'] for r in task}) != len(task):
                raise ValueError('incompatible broad denominator or repeated fit')
            worst = min(task, key=lambda r: (-float(r['max_pp']), int(r['seed']), int(r['worst_row_id'])))
            signed = mean(float(r['mean_signed_error_pp']) for r in task)
            mae = mean(float(r['mae_pp']) for r in task)
            tail = median(float(r['p99_pp']) for r in task)
            cells = [task[0]['n'], f'{signed:+.3f}', f'{mae:.3f}', f'{tail:.3f}', f"{float(worst['signed_worst_pp']):+.3f}"]
        else:
            evidence += '; not fitted: ' + _reason(t, status, eligible['exclusions'])
            cells = ['–']*5
        lines.append('| ' + ' | '.join([f'{t} [@{key}]', _short(t), evidence, *cells]) + ' |')
    lines += ['', 'New: result on the planned panel alone. Status also includes earlier evidence and controls. Ages are study ranges (years), not complete eligibility rules. See the inventory for exclusions and endpoint definitions. '
        'Bias is mean signed error; positive means overestimation. All errors are prediction minus implementation in percentage points (pp). '
        'The number of profiles (n) excludes repeated fits. Bias and mean absolute error (MAE) are means across fits. P99 is the median '
        'fit-specific 99th percentile of absolute error. Max ± is the largest absolute error with its sign; ties use the lowest seed, then ID.',
        '', 'F, female; M, male; DM, diabetes mellitus; T2D, type 2 diabetes; CV, cardiovascular; CVD, cardiovascular disease; '
        'CHD, coronary heart disease; ASCVD, atherosclerotic CVD; MI, myocardial infarction; TIA, transient ischaemic attack; HF, heart failure. '
        'Globorisk includes fatal coronary disease or stroke and nonfatal MI or stroke.', '']
    return '\n'.join(lines)


def table2(rows):
    lines = ['Table 2. Direction of score-band changes for the update-matched shared model, by fit.', '',
             '| Task | Seed | Panel | Cut (%) | Original side | n | Up | Down |',
             '|:-----|-----:|:------|--------:|:--------------|--:|---:|-----:|']
    for r in rows:
        if r['arm'] != 'shared_update' or not (r['task'].startswith('PREVENT-ASCVD') or r['task'] == 'QRISK3'):
            continue
        cells = [r['task'], r['seed'], r['panel'], r['cut_percent'] or 'any', r['side'], r['n'], r['up'], r['down']]
        lines.append('| ' + ' | '.join(cells) + ' |')
    if len(lines) == 4:
        return ''
    lines += ['', 'Broad: one direction per profile across all applicable bands. Near: only the assigned cut and original side, '
              'within 0.25 pp. Equality is in the upper band. Zero denominator: not estimable. Fits reuse profiles. '
              'Independent and batch-matched counts and rounding diagnostics are in thresholds.csv.', '']
    return '\n'.join(lines)


def _reference_panels(coverage):
    """Show every selected panel, including those unable to earn a combined pass."""
    lines = []
    for task, r in coverage.items():
        if not int(r['fresh_planned']):
            continue
        maximum = r['fresh_max_abs_pp']
        misses = r['fresh_disagreement']
        if r['fresh_result'] in ('all matched', 'not all matched'):
            misses = f"{misses}/{r['fresh_planned']}"
        cells = [task, f"{r['fresh_attempted']}/{r['fresh_planned']}", r['fresh_comparable'],
                 r['fresh_matched'], misses, r['fresh_rejected'], r['fresh_indeterminate'],
                 '–' if maximum == '' else maximum, r['status']]
        lines.append('| ' + ' | '.join(map(str, cells)) + ' |')
    if not lines:
        return ''
    return '\n'.join([
        'New developer comparisons by variant. Only the last column includes earlier evidence and controls.', '',
        '| Variant | Tried / planned | Paired | Match | Miss | Refused | Unclear | Max (pp) | Combined |',
        '|:--------|---------------:|-------:|------:|-----:|--------:|--------:|---------:|:---------|',
        *lines, '', 'Paired counts determinate matches and mismatches. Refused counts inputs rejected on either or both sides. '
        'Unclear counts indeterminate answers. Max is the largest absolute difference on unrounded pairs in percentage points; '
        'a dash means none were available. We compare before rounding. Miss gives mismatches over planned pairs '
        'for a complete panel and only the observed count otherwise. '
        'See reference-coverage.csv for the underlying values and reasons.', ''])


def headline(coverage, eligible, rows, contrasts, postfit):
    selected = sum(int(r['fresh_planned']) > 0 for r in coverage.values())
    tested = sum(int(r['fresh_attempted']) > 0 for r in coverage.values())
    paired = sum(int(r['fresh_comparable']) > 0 for r in coverage.values())
    panels = Counter(r['fresh_result'] for r in coverage.values())
    complete = panels['all matched'] + panels['not all matched']
    totals = Counter(r['status'] for r in coverage.values())
    n = len(eligible['roster'])
    text = [f"Of {len(coverage)} variants, {selected} had planned reference panels and {len(coverage)-selected} did not."]
    if selected:
        text.append(f"{tested} were tested and {paired} yielded comparable pairs. "
                    f"All planned pairs matched in {panels['all matched']} of {selected} panels. "
                    f"Complete panels with mismatches: {panels['not all matched']}. "
                    f"Incomplete or pending panels: {selected-complete}.")
        if panels['all matched'] == selected:
            text.append('No mismatch was observed on the selected inputs at the specified tolerance. '
                        'This does not establish equivalence on other inputs or resolve earlier source conflicts.')
        if complete < selected:
            text.append('Incomplete or pending panels remain in the denominator, not as numerical failures.')
    text.append(f"Including earlier evidence and controls, {totals['pass']} of {len(coverage)} met the combined criterion. "
                f"{totals['conflicted']} had unresolved conflicts, {totals['partial']} had partial evidence and "
                f"{totals['unavailable']} lacked comparable evidence. Untested variants are not numerical failures.")
    blocked = [t for t, r in coverage.items() if r['fresh_result'] == 'all matched' and r['status'] != 'pass']
    if blocked:
        text.append('Earlier evidence or controls prevented a pass despite agreement on all new pairs: ' +
                    ', '.join(blocked) + '.')
    if n < 2:
        text.append(f'Only {n} qualified for learning. No models, threshold comparisons, timings or figures were produced.')
    else:
        text.append(f'The fixed learning cohort contained {n} tasks.')
        affected = sorted({r['task'] for r in postfit if int(r['implementation_disagreements']) or int(r['reference_rejected'])})
        if affected:
            text.append('Held-out developer checks found discrepancies or rejections for ' +
                        ', '.join(affected) + '. The fitted roster did not change.')
        if PRIMARY not in eligible['roster']:
            text.append('Base PREVENT-ASCVD was ineligible. No primary band estimate, named timing or distance figure is available.')
        else:
            broad = [r for r in rows if r['task'] == PRIMARY and r['arm'] == 'shared_update' and r['panel'] == 'broad']
            if not broad or len({r['n'] for r in broad}) != 1:
                raise ValueError('missing primary band estimate')
            changes = [int(r['disagree']) for r in broad]
            text.append(f"Per fit, {min(changes)}–{max(changes)} of {broad[0]['n']} broad base PREVENT-ASCVD profiles changed band.")
        c = next(r for r in contrasts if r['arm'] == 'shared_update' and r['weight'] == 'family' and r['seed'] == 'paired mean')
        text.append(f"The family-weighted shared minus independent MAE was {float(c['minus_independent_mae_pp']):+.3f} pp "
                    f"(conditional 95% interval {float(c['conditional_low']):+.3f} to {float(c['conditional_high']):+.3f}).")
    return ' '.join(text)+'\n'


LEGEND = '''![](tables/audit-v1/distance.svg)

Figure 1. Signed error by distance from the nearest base PREVENT-ASCVD cut, in percentage points. Left: broad profiles. Right: separately enriched profiles. Values below a cut are negative on the horizontal axis. Points show the median; bars show the 10th to 90th percentiles within 0.05 pp bins. Network predictions are averaged over fits for each profile. The implementation is the comparator, not an outcome. Top and bottom rows use different vertical scales. Empty bins have no mark. Symbols are offset horizontally for visibility.
'''


def fragments(source, target, eligible):
    coverage = unique((r['task'], r) for r in read_csv(source / 'reference-coverage.csv'))
    if tuple(coverage) != TASKS:
        raise ValueError('incomplete article inventory')
    learned = len(eligible['roster']) >= 2
    shutil.copyfile(source / 'reference-coverage.csv', target / 'reference-coverage.csv')
    panels = _reference_panels(coverage)
    if panels:
        (target / 'reference-panels.md').write_text(panels, encoding='utf-8')
    fidelity, thresholds, contrasts, postfit = [], [], [], []
    if learned:
        # Individual scores in the worst-case files must travel with their source notices.
        roster = eligible['roster']
        notices = []
        if 'QRISK3' in roster:
            notices.append('ClinRisk.md')
        if any(t.startswith('Framingham-CVD-') for t in roster):
            notices.append('Framingham.md')
        for name in notices:
            (target / name).write_bytes(sources.checked_notice(source / name))
        for name in ('fidelity', 'thresholds', 'contrasts', 'diagnostics', 'worst-cases', 'sizes', 'figure',
                     'decomposition', 'bounds', 'margin-summary', 'coverage', 'training', 'timing-summary',
                     'secondary-training', 'baseline-training', 'learning-curves', 'learning-efficiency',
                     'sample-grid', 'sample-means', 'sample-variation', 'sample-training',
                     'learning-effects', 'interference', 'error-tails', 'age-sweeps'):
            path = source / (name+'.csv')
            if path.exists():
                shutil.copyfile(path, target / ('timing.csv' if name == 'timing-summary' else path.name))
        fidelity = list(read_csv(target / 'fidelity.csv'))
        contrasts = list(read_csv(target / 'contrasts.csv'))
        if (target / 'thresholds.csv').exists():
            thresholds = list(read_csv(target / 'thresholds.csv'))
        if (target / 'decomposition.csv').exists():
            postfit = list(read_csv(target / 'decomposition.csv'))
        directions = table2(thresholds)
        if directions:
            (target / 'table2.md').write_text(directions, encoding='utf-8')
    (target / 'table1.md').write_text(table1(coverage, eligible, fidelity), encoding='utf-8')
    (target / 'headline.md').write_text(headline(coverage, eligible, thresholds, contrasts, postfit), encoding='utf-8')
    if learned and PRIMARY in eligible['roster']:
        python = os.environ.get('AUDIT_PAPER_PYTHON')
        if not python or not Path(python).is_file():
            raise ValueError('set AUDIT_PAPER_PYTHON to the locked paper interpreter for the figure')
        subprocess.run([python, '-m', 'paper.audit_figure', target], cwd=ROOT, check=True)
        (target / 'legend.md').write_text(LEGEND, encoding='utf-8')


def publish_folder(source, out, eligible):
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp)
        folder = root / 'paper/tables/audit-v1'
        folder.mkdir(parents=True)
        fragments(source, folder, eligible)
        bind_namespace(root, 'audit-v1')
        for path in folder.iterdir():
            path.replace(out / path.name)


def export_tables(src, out):
    # CLI verification precedes staging; keep direct callers from mistaking smoke for a study.
    if read_json(src / 'manifest.json')['phase'] != 'run':
        raise ValueError('only a verified study can supply article tables')
    publish_folder(src, out, read_json(src / 'references/eligible.json'))
