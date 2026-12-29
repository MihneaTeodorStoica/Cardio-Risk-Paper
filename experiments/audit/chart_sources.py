# SPDX-License-Identifier: MIT
"""Post hoc chart checks on published and archived inputs only. No sampler or web forms."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
import math
import os
from pathlib import Path
from statistics import median

from experiments.public_synthetic.run import THREAD_VARS

from . import adapters, bundle, chart_tables, controls, gates, known, reconcile, sources, workbook, worked
from .comparisons import TOL
from .registry import FIELDS, HERE, read_csv, read_json, unique

WHO = 'WHO-2019-lab'
DIABETES = 'SCORE2-Diabetes'
REGIONS = FIELDS[WHO]['region']['labels']
PINS = HERE / 'fixtures/chart-sources.json'
POINTS = 'diabetes-points.csv'
RECEIPT = 'chart-replay.json'
KEYS = ('reference/who2019/fixtures/charts.csv', 'reference/score2/fixtures/esc2021_charts.csv',
        'reference/score2/fixtures/uprevent_diabetes_patients.json',
        'reference/score2/fixtures/uprevent_diabetes_results.jsonl')
# Results accompanying Figure 2: smokers aged 60 without diabetes.
PROSE = {('andean_latin_america', 'male'): 11, ('central_asia', 'male'): 30,
         ('andean_latin_america', 'female'): 9, ('eastern_europe', 'female'): 23,
         ('north_africa_middle_east', 'female'): 23}


def _profiles():
    for region, sex, diabetes, smoker, age in product(REGIONS, ('male', 'female'), (0, 1), (0, 1), range(40, 71, 5)):
        yield dict(region=region, sex=sex, diabetes=diabetes, smoker=smoker, age=age, sbp=140, total_chol=5)


def _normalized(task, p):
    return adapters.normalize(task, adapters.entered(task, p, controls.units(task, mmol=True)))


def reserve(seen):
    # The other diagnostics reuse known inputs or have fractional ages,
    # which the prospective sampler cannot draw.
    for p in _profiles():
        seen.reserve(WHO, _normalized(WHO, p))


def _pins():
    return dict(pdfs=bundle.digest(PINS), workbook=sources.PINS['originals']['diabook']['sha256'],
                inputs={key: sources.PINS['fixtures'][key]['sha256'] for key in KEYS},
                original_answers=bundle.digest(known.FIXTURES / 'diabetes-workbook.csv'),
                cached_example=bundle.digest(known.FIXTURES / 'examples.json'),
                score2_prose=bundle.digest(known.FIXTURES / 'score2-examples.json'),
                score2_figure=bundle.digest(known.FIXTURES / 'figure3.json'), wheel=sources.PINS['wheel_sha256'])


def bind():
    """The regular development run checks the record; only direct replay reads PDFs and runs Calc."""
    receipt = read_json(known.FIXTURES / RECEIPT)
    if receipt['sources'] != _pins() or receipt['points_sha256'] != bundle.digest(known.FIXTURES / POINTS):
        raise ValueError('chart follow-up inputs or results changed; repeat the direct source replay')


def _labels(root):
    matched, subset = {}, {}
    rows = iter(read_csv(root / KEYS[0]))
    for model, name in (('lab', 'laboratory'), ('nonlab', 'non-laboratory')):
        path = root / f'cvd-risk-{name}-based-charts.pdf'
        printed = bytearray()
        for value in chart_tables.who_cells(path, REGIONS, model == 'lab'):
            r = next(rows, None)
            if r is None or r['version'] != model or int(r['risk_pct']) != value:
                raise ValueError(f'WHO website / Appendix 2 labels differ: {model} cell {len(printed)}')
            printed.append(value)
            if model == 'lab' and r['sbp_band'] == '140-159' and r['x_band'] == '5-5.9':
                key = r['region'], r['sex'], int(r['diabetes']), int(r['smoker']), int(r['age_band'][:2])
                if key in subset:
                    raise ValueError('duplicate WHO cell')
                subset[key] = value
        matched[model] = dict(labels=len(printed), sha256=sha256(printed).hexdigest())
    if next(rows, None) is not None:
        raise ValueError('unpaired WHO labels')
    return matched, subset


def _distance(values, plotted):
    gaps = [abs(x-y) for x, y in zip(values, plotted, strict=True)]
    return dict(n=len(gaps), median_abs_pp=round(median(gaps), 4), max_abs_pp=round(max(gaps), 4),
                within_half_pp=sum(x <= .5 for x in gaps), within_one_pp=sum(x <= 1 for x in gaps))


def _who(root):
    editions, labels = _labels(root)
    figure = list(chart_tables.who_figure(root / '8631949'))
    profiles = list(_profiles())
    cells = [labels.pop((p['region'], p['sex'], p['diabetes'], p['smoker'], p['age'])) for p in profiles]
    if labels:
        raise ValueError('unpaired WHO plot cells')
    distances = {'printed_cell': _distance(cells, figure)}
    examples = []
    for rule, shift in (('as_written', 0), ('age_midpoint', 2.5), ('all_midpoints', 2.5)):
        changes = dict(sbp=150, total_chol=5.5) if rule == 'all_midpoints' else {}
        inputs = [dict(p, age=p['age']+shift, **changes) for p in profiles]
        scores = adapters.probe(WHO, inputs, controls.units(WHO, mmol=True))
        distances[rule] = _distance(scores, figure)
        for p, score, label in zip(profiles, scores, cells, strict=True):
            if rule == 'all_midpoints' and math.floor(score+.5) != label:
                raise ValueError('WHO midpoint does not reproduce the printed cell')
            key = p['region'], p['sex']
            if rule == 'as_written' and key in PROSE and p['age'] == 60 and p['smoker'] and not p['diabetes']:
                examples.append(dict(region=p['region'], sex=p['sex'], reported=PROSE[key],
                                     literal_pp=round(score, 5), printed_cell=label))
    return dict(website_vs_appendix=editions, results=examples, figure_2=distances,
                interpretation='Distances to chart artwork, not errors against unrounded developer answers.')


def _score2(root):
    # The four prose examples have non-HDL 5.5 - 1.3 = 4.2 mmol/L.
    info = known.EXAMPLES['SCORE2']
    common = info['common']
    if not (50 <= common['age'] < 55 and 140 <= common['sbp'] < 160
            and 4 <= common['total_chol']-common['hdl_chol'] < 5):
        raise ValueError('SCORE2 example no longer in specified bands')
    grid = list(known._charts(root / KEYS[1], 'SCORE2'))
    article = reconcile.article_cells('SCORE2', grid)
    cells = unique(((p['sex'], p['region']), (i, article[i], value)) for i, p, value in grid
                   if p['age'] == 52.5 and p['sbp'] == 150 and p['smoker'] == common['smoker']
                   and p['total_chol']-p['hdl_chol'] == 4.5)
    inputs = [dict(common, sex=s, region=r) for s, r, _ in info['cases']]
    scores = adapters.probe('SCORE2', inputs, controls.units('SCORE2', mmol=True))
    rows = []
    for (sex, region, text), score in zip(info['cases'], scores, strict=True):
        i, original, guideline = cells[sex, region]
        rows.append(dict(sex=sex, region=region, case=i, reported=text, literal_pp=round(score, 5),
                         at_tenths=worked.interval(score, text, .1)[0], article_cell=original, guideline_cell=guideline))
    return rows


def _diabetes(root, book, out):
    charts = chart_tables.diabetes(root / 'appendix_1.pdf')
    batches = known.diabetes(root)
    displays = {f'{prefix}:{i}': value for prefix, batch in (('figure', batches[0]), ('form', batches[2]))
                for i, _, value in batch.cases if value is not None}
    cases = known.workbook_cases(batches)
    original = len(cases)
    excluded = []
    for i, p, value in batches[-1].cases:
        if value is not None:
            continue
        if _normalized(DIABETES, p) is None:
            excluded.append(str(i))
        else:
            cases.append((f'form:{i}', p, None))
    profiles = [p for _, p, _ in cases]
    scores = adapters.probe(DIABETES, profiles, controls.units(DIABETES, mmol=True))
    observed = list(workbook.diabetes_scores(book, root, profiles))
    rows = []
    results = {}
    for group, selection in (('original', slice(None, original)), ('form_refused', slice(original, None))):
        gaps, errors, pairs = [], [], []
        for (case, p, cached), local, value in zip(cases[selection], scores[selection], observed[selection], strict=True):
            if cached is not None and abs(value-cached) > TOL:
                raise ValueError(f'{case}: original Appendix 2 value changed')
            page, total, label = chart_tables.points(charts, p)
            gap = label-value
            errors.append(abs(local-value))
            gaps.append(gap)
            pairs.append([case, p, local, value, page, total, label])
            # Conservative allowance of half a whole point and half a tenth,
            # not an assumption about the rounding policy.
            rows.append(dict(group=group, case=case, in_wrapper=_normalized(DIABETES, p) is not None,
                             chart_page=page, total_points=total,
                             chart_minus_workbook_pp=round(gap, 6),
                             display_gap_over_four_rounded=(abs(label-displays[case]) > 4.55 if case in displays else ''),
                             above_four=abs(gap) > 4, above_four_allow_half=abs(gap) > 4.5,
                             port_matches_workbook=errors[-1] <= TOL))
        results[group] = dict(n=len(gaps), paired_sha256=gates.fingerprint(pairs),
                              max_abs_port_pp=max(errors), port_over_tolerance=sum(x > TOL for x in errors),
                              median_abs_chart_pp=round(median(map(abs, gaps)), 6),
                              min_chart_pp=round(min(gaps), 6), max_chart_pp=round(max(gaps), 6),
                              chart_over_four=sum(abs(x) > 4 for x in gaps),
                              chart_over_four_allow_half=sum(abs(x) > 4.5 for x in gaps))
    bundle.write_csv(out / POINTS, rows)
    return dict(groups=results, refused_outside_wrapper=excluded,
                interpretation='Appendix 1 minus Appendix 2 in pp. The form refusals remain refusals. No live query.')


def run(path, out):
    book = workbook.pinned(bundle.checked(path), 'diabook')
    pins = read_json(PINS)
    with sources.acquire(KEYS) as root:
        def fetch(name):
            pin = pins[name]
            sources._get(root, name, pins=pins, origin=pin['url'].removesuffix(name), revision=pin['revision'])

        with ThreadPoolExecutor(4) as pool:
            list(pool.map(fetch, pins))
        who, score2 = _who(root), _score2(root)
        diabetes = _diabetes(root, book, out)
        result = dict(phase='development only', sources=_pins(), points_sha256=bundle.digest(out / POINTS),
                      who=who, score2=score2, diabetes=diabetes)
    bundle.write_json(out / RECEIPT, result)
    (out / 'SCORE2-Diabetes.md').write_text(sources.notice('SCORE2-Diabetes.md') + '\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--score2-diabetes', type=Path, required=True, metavar='APPENDIX_2_XLSX')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    for name in THREAD_VARS:
        os.environ[name] = '1'
    sources.environment()
    with bundle.stage(args.output, args.score2_diabetes) as destination:
        run(args.score2_diabetes, destination)
